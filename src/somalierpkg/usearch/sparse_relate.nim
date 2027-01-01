## Q4 HNSW candidate generation and sparse relate output.
##
## This file is included by relate.nim so it can reuse the established private
## reporting and pedigree helpers without exporting or moving the exhaustive
## implementation. All USearch-specific code remains in this directory.

import arraymancer
import usearch_q4
import std/[atomics, bitops]

static:
  doAssert compileOption("threads"),
    "somalier_usearch requires Nim thread support"

const
  q4_projection_version = "splitmix64-rademacher-v1"
  q4_two_hop_anchor_rel = 0.20'f64
  q4_two_hop_anchor_robust_floor = 0.05'f64
  q4_robust_report_floor = 0.10'f64
  q4_robust_report_min_h0 = 20.0'f64

type
  q4_rescue_window = object
    start, stop: int
    first_word, last_word: int
    low_mask, high_mask: uint64

  q4_load_result = object
    final: relation_matrices
    charr_stats: seq[CharrStats]
    robust_model: RobustModel
    candidates: seq[uint64]
    direct_count: int
    rescued_count: int
    reciprocal_count: int
    one_sided_direct_count: int
    saturated_count: int

  q4_name_buf = object
    len: uint8
    data: array[255, char]

  q4_err_buf = object
    len: uint16
    data: array[512, char]

  q4_sample_load_job = object
    ordered_paths: ptr UncheckedArray[cstring]
    flips: ptr UncheckedArray[bool]
    x_flips: ptr UncheckedArray[bool]
    pop_afs: ptr UncheckedArray[float32]
    autosomal_arena: ptr UncheckedArray[uint64]
    x_arena: ptr UncheckedArray[uint64]
    samples: ptr UncheckedArray[q4_name_buf]
    stats: ptr UncheckedArray[Stat4]
    charr_stats: ptr UncheckedArray[CharrStats]
    gt_counts: array[5, ptr UncheckedArray[uint16]]
    errors: ptr UncheckedArray[q4_err_buf]
    next_sample: Atomic[int]
    sample_count: int
    n_autosomal: int
    n_x: int
    n_y: int
    autosomal_words: int
    x_words: int
    min_ab: float64
    min_depth: int
    charr_hom_rate: float64
    charr_hom_alpha: float64

  q4_query_job = object
    index: ptr Q4Index
    directed: ptr UncheckedArray[uint32]
    directed_cos: ptr UncheckedArray[float32]
    counts: ptr UncheckedArray[int]
    next_sample: Atomic[int]
    sample_count: int
    wanted: int

  q4_anchor = object
    id: uint32
    rel: float32

  q4_two_hop_score = object
    target: int
    shared: int
    weight: float64

proc q4_read_extracted(path: string, cnt: var counts) =
  var stream = newFileStream(path, fmRead)
  if stream == nil:
    raise newException(IOError, "could not open extracted file: " & path)
  defer: stream.close()
  var name_length: uint8
  var version: uint8
  discard stream.readData(version.addr, sizeof(version))
  if version != formatVersion:
    raise newException(ValueError, &"expected format version {formatVersion}, got {version} in {path}")
  discard stream.readData(name_length.addr, sizeof(name_length))
  cnt.sample_name.setLen(name_length.int)
  if name_length > 0:
    discard stream.readData(cnt.sample_name[0].addr, name_length.int)
  var autosomal_count, x_count, y_count: uint16
  discard stream.readData(autosomal_count.addr, sizeof(autosomal_count))
  discard stream.readData(x_count.addr, sizeof(x_count))
  discard stream.readData(y_count.addr, sizeof(y_count))
  cnt.sites.setLen(autosomal_count.int)
  cnt.x_sites.setLen(x_count.int)
  cnt.y_sites.setLen(y_count.int)
  for values in [addr cnt.sites, addr cnt.x_sites, addr cnt.y_sites]:
    if values[].len > 0:
      let wanted = values[].len * sizeof(allele_count)
      if stream.readData(values[][0].addr, wanted) != wanted:
        raise newException(IOError, "truncated extracted file: " & path)

proc next_split_mix64(state: var uint64): uint64 {.inline.} =
  state += 0x9e3779b97f4a7c15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

proc q4_alts(balance, min_ab: float64): int8 {.inline.} =
  if balance < 0: return -1
  if balance < hom_ref_cutoff: return 0
  if balance > hom_alt_cutoff: return 2
  if balance >= min_ab and balance <= 1.0 - min_ab: return 1
  -1

proc q4_autosomal_call(c: allele_count, min_ab: float64,
    min_depth: int): tuple[balance: float64, genotype: int8] {.inline.} =
  result.balance = c.ab(min_depth)
  result.genotype = result.balance.q4_alts(min_ab)

proc q4_x_call(c: allele_count, min_ab: float64,
    min_depth: int): int8 {.inline.} =
  let depth = c.nref + c.nalt
  let total = depth + c.nother
  if total > 0 and c.nother.float64 / total.float64 > 0.04: return -1
  if depth.int < min_depth: return -1
  let balance = if depth == 0: -1.0 else: c.nalt.float64 / depth.float64
  balance.q4_alts(min_ab)

proc set_arena_bit_ptr(arena: ptr UncheckedArray[uint64], sample, words,
    genotype, site: int) {.inline.} =
  let offset = sample * 3 * words + genotype * words + (site shr 6)
  arena[offset] = arena[offset] or (1'u64 shl (site and 63))

proc q4_load_one_sample(job: ptr q4_sample_load_job, sample: int,
    cnt: var counts) =
  let path = $job.ordered_paths[sample]
  q4_read_extracted(path, cnt)
  if cnt.sites.len != job.n_autosomal or cnt.x_sites.len != job.n_x or
      cnt.y_sites.len != job.n_y:
    raise newException(ValueError, &"[somalier] extracted input {path} has " &
      &"{cnt.sites.len}/{cnt.x_sites.len}/{cnt.y_sites.len} autosomal/X/Y sites; " &
      &"expected {job.n_autosomal}/{job.n_x}/{job.n_y} from --sites")
  let nlen = min(cnt.sample_name.len, 255)
  job.samples[sample].len = nlen.uint8
  if nlen > 0:
    copyMem(addr job.samples[sample].data[0], unsafeAddr cnt.sample_name[0], nlen)

  var stat: Stat4
  var gt_local: array[5, uint16]
  for site in 0 ..< cnt.sites.len:
    let c = cnt.sites[site]
    let called = q4_autosomal_call(c, job.min_ab, job.min_depth)
    if job.flips[site] and called.genotype >= 0:
      stat.hom_ref_adjustment += called.genotype.int32 - 1
    stat.dp.push(int(c.nref + c.nalt))
    if c.nref > 0 or c.nalt > 0 or c.nother > 0:
      stat.un.push(c.nother.float64 / (c.nref + c.nalt + c.nother).float64)
    if c.nref.float64 > job.min_depth.float64 / 2 or
        c.nalt.float64 > job.min_depth.float64 / 2:
      stat.ab.push(called.balance)
    if called.balance != -1: stat.gtdp.push(int(c.nref + c.nalt))
    if called.balance > 0.02 and called.balance < 0.98 and
        (called.balance < 0.1 or called.balance > 0.9):
      gt_local[4].inc
    if called.genotype < 0:
      gt_local[3].inc
    else:
      gt_local[called.genotype].inc
      job.autosomal_arena.set_arena_bit_ptr(sample, job.autosomal_words,
        called.genotype, site)
  for g in 0 .. 4:
    job.gt_counts[g][sample] = gt_local[g]

  for site in 0 ..< cnt.x_sites.len:
    let c = cnt.x_sites[site]
    let genotype = q4_x_call(c, job.min_ab, job.min_depth)
    if genotype < 0: continue
    stat.x_dp.push((c.nref + c.nalt).float)
    if job.x_flips[site]:
      stat.x_hom_ref_adjustment += genotype.int32 - 1
    case genotype
    of 0: stat.x_hom_ref.inc
    of 1: stat.x_het.inc
    of 2: stat.x_hom_alt.inc
    else: discard
    job.x_arena.set_arena_bit_ptr(sample, job.x_words, genotype, site)

  for c in cnt.y_sites:
    if q4_x_call(c, job.min_ab, job.min_depth) >= 0:
      stat.y_dp.push((c.nref + c.nalt).float)
  job.stats[sample] = stat
  if job.n_autosomal > 0:
    job.charr_stats[sample] = estimate_charr(cnt.sites,
      toOpenArray(job.pop_afs, 0, job.n_autosomal - 1),
      job.min_depth, job.charr_hom_rate, job.charr_hom_alpha)

when compileOption("threads"):
  proc q4_sample_load_worker(job: ptr q4_sample_load_job) {.thread.} =
    var cnt: counts
    while true:
      let sample = job.next_sample.fetchAdd(1)
      if sample >= job.sample_count: break
      try:
        q4_load_one_sample(job, sample, cnt)
      except CatchableError as e:
        let elen = min(e.msg.len, 512)
        job.errors[sample].len = elen.uint16
        if elen > 0:
          copyMem(addr job.errors[sample].data[0], unsafeAddr e.msg[0], elen)

  proc q4_query_worker(job: ptr q4_query_job) {.thread.} =
    while true:
      let sample = job.next_sample.fetchAdd(1)
      if sample >= job.sample_count: break
      let found = job.index[].searchById(sample.uint32, job.wanted)
      job.counts[sample] = found.len
      let row_offset = sample * job.wanted
      for i, neighbor in found:
        job.directed[row_offset + i] = neighbor.id
        job.directed_cos[row_offset + i] = 1.0'f32 - neighbor.distance

proc q4_build_std_lut(frequencies: openArray[float32]): seq[array[3, float32]] =
  ## Precompute standardized dosage values for genotypes 0, 1, 2 at each site.
  result = newSeq[array[3, float32]](frequencies.len)
  for site, p in frequencies:
    let inv_sd = 1.0'f32 / sqrt(max(2.0'f32 * p * (1.0'f32 - p), 2e-4'f32))
    let mean = 2.0'f32 * p
    result[site][0] = (0.0'f32 - mean) * inv_sd
    result[site][1] = (1.0'f32 - mean) * inv_sd
    result[site][2] = (2.0'f32 - mean) * inv_sd

proc q4_fill_standardized_row(arena: ptr UncheckedArray[uint64], stride, sample,
    site_count: int, std_lut: openArray[array[3, float32]],
    dst: ptr UncheckedArray[float32]): int {.inline.} =
  ## Fill one standardized genotype row directly from the bitset arena and
  ## return the called-site count.
  let base = sample * 3 * stride
  var called = 0
  for w in 0 ..< stride:
    let
      site_base = w shl 6
      rem = site_count - site_base
      valid_mask = if rem >= 64: high(uint64) else: (1'u64 shl rem) - 1'u64
      w0 = arena[base + w] and valid_mask
      w1 = arena[base + stride + w] and valid_mask
      w2 = arena[base + 2 * stride + w] and valid_mask
    var m0 = w0
    while m0 != 0'u64:
      let bit = countTrailingZeroBits(m0)
      let site = site_base + bit
      dst[site] = std_lut[site][0]
      called.inc
      m0 = m0 and (m0 - 1'u64)
    var m1 = w1
    while m1 != 0'u64:
      let bit = countTrailingZeroBits(m1)
      let site = site_base + bit
      dst[site] = std_lut[site][1]
      called.inc
      m1 = m1 and (m1 - 1'u64)
    var m2 = w2
    while m2 != 0'u64:
      let bit = countTrailingZeroBits(m2)
      let site = site_base + bit
      dst[site] = std_lut[site][2]
      called.inc
      m2 = m2 and (m2 - 1'u64)
  called

proc q4_joint_called_count(arena: ptr UncheckedArray[uint64], stride,
    first, second, site_count: int): int {.inline.} =
  let
    base_a = first * 3 * stride
    base_b = second * 3 * stride
  for w in 0 ..< stride:
    let
      site_base = w shl 6
      rem = site_count - site_base
      valid_mask = if rem >= 64: high(uint64) else: (1'u64 shl rem) - 1'u64
      a_known = arena[base_a + w] or arena[base_a + stride + w] or arena[base_a + 2 * stride + w]
      b_known = arena[base_b + w] or arena[base_b + stride + w] or arena[base_b + 2 * stride + w]
    result += countSetBits(a_known and b_known and valid_mask)

proc q4_het_count(gt: robust_genotype_view, site_count: int): int {.inline.} =
  for w in 0 ..< gt.het.len:
    let
      site_base = w shl 6
      rem = site_count - site_base
      valid_mask = if rem >= 64: high(uint64) else: (1'u64 shl rem) - 1'u64
    result += countSetBits(gt.het.words[w] and valid_mask)

proc q4_miss_scale(arena: ptr UncheckedArray[uint64], stride, low, high,
    site_count, na, nb: int): float32 {.inline.} =
  ## Undo cosine attenuation caused by uncalled sites zeroed in the standardized
  ## vector: E[cos] scales by n_joint / sqrt(n_a * n_b). Bounded to [1.0, 2.0]
  ## and disabled when overlap is below 500 sites to avoid amplifying noise.
  if arena == nil or (na >= site_count and nb >= site_count):
    return 1.0'f32
  let n_joint = q4_joint_called_count(arena, stride, low, high, site_count)
  if n_joint < 500:
    return 1.0'f32
  clamp(sqrt(na.float64 * nb.float64) / n_joint.float64, 1.0, 2.0).float32

proc q4_projection_matrix(site_count: int): Tensor[float32] =
  result = newTensorUninit[float32](site_count, projection_dimensions)
  let dst = result.toUnsafeView
  var state = projection_seed
  let total = site_count * projection_dimensions
  for idx in 0 ..< total:
    dst[idx] = if (next_split_mix64(state) and 1'u64) == 0: -1'f32 else: 1'f32

proc q4_standardized_batch(final: relation_matrices,
    std_lut: openArray[array[3, float32]], first, stop: int,
    n_called_out: var seq[int]): Tensor[float32] =
  let site_count = std_lut.len
  let batch_len = stop - first
  result = zeros[float32](batch_len, site_count)
  n_called_out.setLen(batch_len)
  if site_count == 0 or batch_len == 0: return
  let arena = cast[ptr UncheckedArray[uint64]](unsafeAddr final.autosomal_arena[0])
  let stride = final.autosomal_words
  let dst_base = result.toUnsafeView
  for local in 0 ..< batch_len:
    let row_ptr = cast[ptr UncheckedArray[float32]](addr dst_base[local * site_count])
    n_called_out[local] = q4_fill_standardized_row(arena, stride, first + local,
      site_count, std_lut, row_ptr)

proc q4_try_quantize_row(row: ptr UncheckedArray[float32],
    record: var Q4Record): bool {.inline.} =
  var norm2 = 0'f64
  for coordinate in 0 ..< projection_dimensions:
    let value = row[coordinate].float64
    norm2 += value * value
  if norm2 == 0:
    return false
  let normalization = sqrt(projection_dimensions.float64 / norm2)
  var values: array[projection_dimensions, int8]
  var any_nonzero = false
  for coordinate in 0 ..< projection_dimensions:
    let normalized = row[coordinate].float64 * normalization
    let clipped = clamp(normalized, -quantization_clip, quantization_clip)
    let qv = round(clipped * quantization_scale).int8
    values[coordinate] = qv
    if qv != 0'i8: any_nonzero = true
  if not any_nonzero:
    return false
  record = packQ4(values)
  true

proc q4_rescue_windows(sites: openArray[Site]): seq[q4_rescue_window] =
  var chrom_start = 0
  while chrom_start < sites.len:
    var chrom_stop = chrom_start + 1
    while chrom_stop < sites.len and
        sites[chrom_stop].chrom == sites[chrom_start].chrom:
      chrom_stop.inc
    for offset in [0, rescue_offset]:
      var start = chrom_start + offset
      while start + rescue_width <= chrom_stop:
        let stop = start + rescue_width
        var max_gap = 0
        for i in start + 1 ..< stop:
          max_gap = max(max_gap, sites[i].position - sites[i - 1].position)
        let span = sites[stop - 1].position - sites[start].position
        if span <= rescue_max_span and max_gap <= rescue_max_gap:
          let
            first_word = start shr 6
            last_word = (stop - 1) shr 6
            low_bits = start and 63
            high_bits = ((stop - 1) and 63) + 1
            low_mask = if low_bits == 0: high(uint64) else: not ((1'u64 shl low_bits) - 1)
            high_mask = if high_bits == 64: high(uint64) else: (1'u64 shl high_bits) - 1
          result.add(q4_rescue_window(
            start: start, stop: stop,
            first_word: first_word, last_word: last_word,
            low_mask: low_mask, high_mask: high_mask))
        start += rescue_width
    chrom_start = chrom_stop

proc q4_passes_rescue(arena: ptr UncheckedArray[uint64], stride, first,
    second: int, windows: openArray[q4_rescue_window]): bool =
  # Windows are scored 64 sites at a time with popcounts over the genotype
  # arena's three bitsets using precomputed word bounds and masks, avoiding any
  # arena copy.
  let
    aRef = first * 3 * stride
    bRef = second * 3 * stride
  for window in windows:
    let
      firstWord = window.first_word
      lastWord = window.last_word
      lowMask = window.low_mask
      highMask = window.high_mask
    var joint, first_hom, second_hom, matching_hom, opposite: int
    var over_ibs0 = false
    for w in firstWord .. lastWord:
      let mask = (if w == firstWord: lowMask else: high(uint64)) and
                 (if w == lastWord: highMask else: high(uint64))
      let
        a0 = arena[aRef + w] and mask
        a1 = arena[aRef + stride + w] and mask
        a2 = arena[aRef + 2 * stride + w] and mask
        b0 = arena[bRef + w] and mask
        b1 = arena[bRef + stride + w] and mask
        b2 = arena[bRef + 2 * stride + w] and mask
      opposite += countSetBits((a0 and b2) or (a2 and b0))
      if opposite > rescue_max_ibs0:
        over_ibs0 = true
        break
      let
        calledA = a0 or a1 or a2
        calledB = b0 or b1 or b2
      joint += countSetBits(calledA and calledB)
      first_hom += countSetBits((a0 or a2) and calledB)
      second_hom += countSetBits((b0 or b2) and calledA)
      matching_hom += countSetBits((a0 and b0) or (a2 and b2))
    if not over_ibs0 and joint >= rescue_min_joint and
        first_hom >= rescue_min_hom and second_hom >= rescue_min_hom and
        matching_hom >= rescue_min_match:
      return true

proc q4_contains(neighbors: openArray[uint32], start, count: int,
    id: uint32): bool {.inline.} =
  for i in start ..< start + count:
    if neighbors[i] == id: return true

proc pack_pair(first, second: int): uint64 {.inline.} =
  (first.uint64 shl 32) or second.uint32.uint64

proc unpack_pair(value: uint64): tuple[first, second: int] {.inline.} =
  ((value shr 32).int, (value and 0xffff_ffff'u64).int)

proc q4_load_and_index(paths: seq[string], sites_path: string,
    min_ab: float64, min_depth, batch_size, threads: int,
    charr_hom_rate, charr_hom_alpha: float64,
    candidate_output_path = ""): q4_load_result =
  let load_started = epochTime()
  let panel = readSitesWithAF(sites_path)
  let all_sites = readSites(sites_path)
  var flips, x_flips: seq[bool]
  var expected_y_sites = 0
  for site in all_sites:
    case site.chrom
    of "X", "chrX", "NC_000023.10", "NC_000023.11": x_flips.add(site.flip)
    of "Y", "chrY", "NC_000024.9", "NC_000024.10": expected_y_sites.inc
    else: flips.add(site.flip)

  var ordered_paths = paths.sorted
  let sample_count = ordered_paths.len
  result.final.samples = newSeq[string](sample_count)
  result.final.stats = newSeq[Stat4](sample_count)
  result.charr_stats = newSeq[CharrStats](sample_count)
  for genotype in 0 ..< result.final.gt_counts.len:
    result.final.gt_counts[genotype] = newSeq[uint16](sample_count)

  result.final.autosomal_words = (panel.sites.len + 63) div 64
  result.final.x_words = (x_flips.len + 63) div 64
  result.final.autosomal_arena = newSeq[uint64](sample_count * 3 *
    result.final.autosomal_words)
  result.final.x_arena = newSeq[uint64](sample_count * 3 *
    result.final.x_words)

  let load_workers = min(threads, max(1, sample_count))
  var path_cstrs = newSeq[cstring](sample_count)
  for i in 0 ..< sample_count:
    path_cstrs[i] = ordered_paths[i].cstring
  var name_bufs = newSeq[q4_name_buf](sample_count)
  var load_errors = newSeq[q4_err_buf](sample_count)
  var load_job = q4_sample_load_job(
    ordered_paths: if sample_count > 0: cast[ptr UncheckedArray[cstring]](addr path_cstrs[0]) else: nil,
    flips: if flips.len > 0: cast[ptr UncheckedArray[bool]](addr flips[0]) else: nil,
    x_flips: if x_flips.len > 0: cast[ptr UncheckedArray[bool]](addr x_flips[0]) else: nil,
    pop_afs: if panel.pop_afs.len > 0: cast[ptr UncheckedArray[float32]](unsafeAddr panel.pop_afs[0]) else: nil,
    autosomal_arena: if result.final.autosomal_arena.len > 0: cast[ptr UncheckedArray[uint64]](addr result.final.autosomal_arena[0]) else: nil,
    x_arena: if result.final.x_arena.len > 0: cast[ptr UncheckedArray[uint64]](addr result.final.x_arena[0]) else: nil,
    samples: if sample_count > 0: cast[ptr UncheckedArray[q4_name_buf]](addr name_bufs[0]) else: nil,
    stats: if sample_count > 0: cast[ptr UncheckedArray[Stat4]](addr result.final.stats[0]) else: nil,
    charr_stats: if sample_count > 0: cast[ptr UncheckedArray[CharrStats]](addr result.charr_stats[0]) else: nil,
    errors: if sample_count > 0: cast[ptr UncheckedArray[q4_err_buf]](addr load_errors[0]) else: nil,
    sample_count: sample_count,
    n_autosomal: panel.sites.len,
    n_x: x_flips.len,
    n_y: expected_y_sites,
    autosomal_words: result.final.autosomal_words,
    x_words: result.final.x_words,
    min_ab: min_ab,
    min_depth: min_depth,
    charr_hom_rate: charr_hom_rate,
    charr_hom_alpha: charr_hom_alpha)
  for g in 0 .. 4:
    if sample_count > 0:
      load_job.gt_counts[g] = cast[ptr UncheckedArray[uint16]](addr result.final.gt_counts[g][0])
  load_job.next_sample.store(0)

  when compileOption("threads"):
    if load_workers > 1:
      var workers = newSeq[Thread[ptr q4_sample_load_job]](load_workers)
      for worker in workers.mitems:
        createThread(worker, q4_sample_load_worker, addr load_job)
      joinThreads(workers)
    else:
      var cnt: counts
      for sample in 0 ..< sample_count:
        q4_load_one_sample(addr load_job, sample, cnt)
  else:
    var cnt: counts
    for sample in 0 ..< sample_count:
      q4_load_one_sample(addr load_job, sample, cnt)

  for sample in 0 ..< sample_count:
    if load_errors[sample].len > 0'u16:
      var msg = newString(load_errors[sample].len.int)
      copyMem(addr msg[0], addr load_errors[sample].data[0], msg.len)
      raise newException(ValueError, msg)
    let nlen = name_bufs[sample].len.int
    var sname = newString(nlen)
    if nlen > 0:
      copyMem(addr sname[0], addr name_bufs[sample].data[0], nlen)
    result.final.samples[sample] = sname

  var seen = initHashSet[string](sample_count)
  for sample_name in result.final.samples:
    if sample_name in seen:
      raise newException(ValueError, "duplicate sample name: " & sample_name)
    seen.incl(sample_name)
  stderr.write_line &"[somalier] Q4 read and called {sample_count} samples in {epochTime() - load_started:.2f}s ({load_workers} thread(s))"

  let projection_started = epochTime()
  var autosomal_views = newSeq[robust_genotype_view](sample_count)
  for i in 0 ..< sample_count:
    autosomal_views[i] = result.final.make_robust_view(i)
  result.robust_model = fit_robust_model(autosomal_views, result.final.samples,
    panel.pop_afs, adaptive_af, ancestry_pcs)
  let n_ancestry_pcs = result.robust_model.n_pcs
  if result.robust_model.used_adaptive_af or n_ancestry_pcs > 0:
    stderr.write_line &"[somalier] Q4 adaptive_af={result.robust_model.used_adaptive_af} unrelated_subset={result.robust_model.unrelated_count} ancestry_pcs={n_ancestry_pcs}"

  let std_lut = q4_build_std_lut(result.robust_model.site_p)
  var projection = q4_projection_matrix(panel.sites.len)

  let requested_query_threads = min(threads, max(1, sample_count))
  var index = createQ4Index(sample_count, connectivity = hnsw_connectivity,
    expansionAdd = hnsw_ef_construction, expansionSearch = hnsw_ef_search,
    searchThreads = requested_query_threads)
  # USearch fails rather than waits when all search slots are occupied. Read
  # back the effective capacity so a wrapper/backend adjustment cannot cause
  # Somalier to launch more concurrent searches than the index can serve.
  let search_slots = index.searchThreads
  if search_slots < 1:
    raise newException(ValueError, "USearch index has no query slots")
  let query_workers = min(requested_query_threads, search_slots)

  var inbred_scale = newSeq[float32](sample_count)
  for i in 0 ..< sample_count: inbred_scale[i] = 1.0'f32
  var sample_n_called = newSeq[int](sample_count)
  var index_to_sample = newSeqOfCap[int](sample_count)
  var batch_n_called: seq[int]
  let arena_ptr_proj = if result.final.autosomal_arena.len > 0:
      cast[ptr UncheckedArray[uint64]](unsafeAddr result.final.autosomal_arena[0])
    else:
      nil
  let stride_proj = result.final.autosomal_words
  let site_count_proj = result.robust_model.site_count
  var first = 0
  while first < sample_count:
    let stop = min(sample_count, first + batch_size)
    let batch_len = stop - first
    var values = q4_standardized_batch(result.final, std_lut, first, stop,
      batch_n_called)
    if n_ancestry_pcs > 0 and arena_ptr_proj != nil:
      # Subtract the shared ridge-LS ancestry component on called sites only.
      let val_ptr = values.toUnsafeView
      for local in 0 ..< batch_len:
        let sample_idx = first + local
        let u_off = sample_idx * n_ancestry_pcs
        let val_row = local * site_count_proj
        let base = sample_idx * 3 * stride_proj
        for w in 0 ..< stride_proj:
          let
            called = arena_ptr_proj[base + w] or arena_ptr_proj[base + stride_proj + w] or
              arena_ptr_proj[base + 2 * stride_proj + w]
            site_base = w shl 6
            rem = site_count_proj - site_base
            valid_mask = if rem >= 64: high(uint64) else: (1'u64 shl rem) - 1'u64
          var m = called and valid_mask
          while m != 0'u64:
            let bit = countTrailingZeroBits(m)
            let s = site_base + bit
            let v_off = s * n_ancestry_pcs
            var adj = 0.0'f64
            for r in 0 ..< n_ancestry_pcs:
              adj += result.robust_model.u_scores[u_off + r].float64 *
                result.robust_model.site_v[v_off + r].float64
            val_ptr[val_row + s] = (val_ptr[val_row + s].float64 - adj).float32
            m = m and (m - 1'u64)
    var projected = values * projection
    values = Tensor[float32]()

    for local in 0 ..< batch_len:
      let sample_idx = first + local
      let called = batch_n_called[local]
      sample_n_called[sample_idx] = called
      if inbreeding_adjust and called > 0:
        # Estimate 1 + F_i from calibrated / PC-adjusted expected heterozygosity
        # (2 - N_het / H0_self), capturing both inbreeding and symmetric het
        # dropout without inflation from residual ancestry mean shift.
        let view = autosomal_views[sample_idx]
        let h0_self = result.robust_model.joint_expected_het(view, view,
          called, sample_idx, sample_idx)
        if h0_self > 1e-6:
          let n_het = q4_het_count(view, site_count_proj)
          let one_plus_f = 2.0 - n_het.float64 / h0_self
          inbred_scale[sample_idx] = sqrt(clamp(one_plus_f, 1.0, 2.0)).float32

    let proj_ptr = projected.toUnsafeView
    for sample in first ..< stop:
      let local = sample - first
      let row_ptr = cast[ptr UncheckedArray[float32]](addr proj_ptr[local * projection_dimensions])
      var record: Q4Record
      if batch_n_called[local] == 0 or not q4_try_quantize_row(row_ptr, record):
        stderr.write_line &"[somalier] WARNING: sample '{result.final.samples[sample]}' has no usable Q4 projection (called={batch_n_called[local]}); excluding from HNSW index and keeping in outputs"
        continue
      doAssert index.add(record) == index_to_sample.len.uint32,
        "Q4 index ID does not match sample '" & result.final.samples[sample] & "'"
      index_to_sample.add(sample)
    projected = Tensor[float32]()
    first = stop
  projection = Tensor[float32]()
  let indexed_count = index_to_sample.len
  stderr.write_line &"[somalier] Q4 projected and indexed {indexed_count}/{sample_count} samples in {epochTime() - projection_started:.2f}s (batch={batch_size})"

  var candidate_output: File
  if candidate_output_path.len > 0:
    if not open(candidate_output, candidate_output_path, fmWrite):
      raise newException(IOError, "could not open Q4 candidate output: " &
        candidate_output_path)
    candidate_output.write_line "sample_a\tsample_b\tq4_cosine\tadmission"

  if indexed_count < 2:
    if candidate_output_path.len > 0:
      candidate_output.close()
      stderr.write_line "[somalier] wrote Q4 candidate manifest to: " &
        candidate_output_path
    return
  let query_started = epochTime()
  let wanted = min(neighbor_count, indexed_count - 1)
  var directed = newSeq[uint32](indexed_count * wanted)
  var directed_cos = newSeq[float32](indexed_count * wanted)
  var counts = newSeq[int](indexed_count)
  when compileOption("threads"):
    var job = q4_query_job(
      index: addr index,
      directed: cast[ptr UncheckedArray[uint32]](addr directed[0]),
      directed_cos: cast[ptr UncheckedArray[float32]](addr directed_cos[0]),
      counts: cast[ptr UncheckedArray[int]](addr counts[0]),
      sample_count: indexed_count,
      wanted: wanted)
    job.next_sample.store(0)
    var workers = newSeq[Thread[ptr q4_query_job]](min(query_workers, indexed_count))
    for worker in workers.mitems:
      createThread(worker, q4_query_worker, addr job)
    joinThreads(workers)
  else:
    for idx in 0 ..< indexed_count:
      let found = index.searchById(idx.uint32, wanted)
      counts[idx] = found.len
      let row_offset = idx * wanted
      for i, neighbor in found:
        directed[row_offset + i] = neighbor.id
        directed_cos[row_offset + i] = 1.0'f32 - neighbor.distance

  let windows = q4_rescue_windows(panel.sites)
  let arena_ptr = if result.final.autosomal_arena.len > 0:
      cast[ptr UncheckedArray[uint64]](unsafeAddr result.final.autosomal_arena[0])
    else:
      nil
  let arena_stride = result.final.autosomal_words
  for idx_first in 0 ..< indexed_count:
    let first = index_to_sample[idx_first]
    let row_offset = idx_first * wanted
    # A full top-K list whose neighbors all clear the one-sided floor may have
    # dropped equally strong neighbors (e.g. many copies of one control sample).
    # Check every returned neighbor because per-sample inbreeding scaling does
    # not preserve HNSW's raw-cosine ordering.
    if wanted < indexed_count - 1 and counts[idx_first] == wanted:
      var all_clear = true
      for i in 0 ..< wanted:
        let nid = index_to_sample[directed[row_offset + i].int]
        var eff_sat = directed_cos[row_offset + i] * inbred_scale[first] * inbred_scale[nid]
        if eff_sat > 0.0'f32 and eff_sat < one_sided_cosine_floor and
            eff_sat >= 0.5'f32 * one_sided_cosine_floor:
          eff_sat *= q4_miss_scale(arena_ptr, arena_stride, first, nid,
            site_count_proj, sample_n_called[first], sample_n_called[nid])
        if eff_sat < one_sided_cosine_floor:
          all_clear = false
          break
      if all_clear:
        result.saturated_count.inc
    for i in 0 ..< counts[idx_first]:
      let idx_second = directed[row_offset + i].int
      let reciprocal = q4_contains(directed, idx_second * wanted,
        counts[idx_second], idx_first.uint32)
      # Each edge is visited once: a mutual edge from its lower index, a
      # one-sided edge from the only sample that retrieved it.
      if reciprocal and idx_second < idx_first: continue
      let second = index_to_sample[idx_second]
      let low = min(first, second)
      let high = max(first, second)
      if reciprocal: result.reciprocal_count.inc
      let cosine = directed_cos[row_offset + i]
      var eff_cosine = cosine * inbred_scale[low] * inbred_scale[high]
      if eff_cosine >= 0.5'f32 * rescue_cosine_floor:
        eff_cosine *= q4_miss_scale(arena_ptr, arena_stride, low, high,
          site_count_proj, sample_n_called[low], sample_n_called[high])
      let one_sided = require_reciprocal and not reciprocal
      if eff_cosine >= direct_cosine_floor and
          (not one_sided or eff_cosine >= one_sided_cosine_floor):
        # Reciprocity is a specificity control for weak pairs only. A strong
        # pair must not be lost because the other sample's top-K list is
        # crowded by ties or a large cluster, so direct pairs are admitted
        # from either direction.
        result.direct_count.inc
        result.candidates.add(pack_pair(low, high))
        if one_sided: result.one_sided_direct_count.inc
        let reason = if one_sided: "direct_one_sided" else: "direct"
        if candidate_output_path.len > 0:
          candidate_output.write_line &"{result.final.samples[low]}\t{result.final.samples[high]}\t{cosine:.7f}\t{reason}"
      elif require_reciprocal and not reciprocal:
        continue
      elif eff_cosine >= rescue_cosine_floor and arena_ptr != nil and
          q4_passes_rescue(arena_ptr, arena_stride, low, high, windows):
        result.rescued_count.inc
        result.candidates.add(pack_pair(low, high))
        if candidate_output_path.len > 0:
          candidate_output.write_line &"{result.final.samples[low]}\t{result.final.samples[high]}\t{cosine:.7f}\trescue"
  if candidate_output_path.len > 0: candidate_output.close()
  if candidate_output_path.len > 0:
    stderr.write_line "[somalier] wrote Q4 candidate manifest to: " &
      candidate_output_path
  result.candidates.sort
  stderr.write_line &"[somalier] Q4 queried with {query_workers} thread(s) and filtered candidates in {epochTime() - query_started:.2f}s"
  if result.saturated_count > 0:
    stderr.write_line &"[somalier] WARNING: {result.saturated_count} sample(s) had all {wanted} Q4 neighbors at cosine >= {one_sided_cosine_floor:.3f}; " &
      "some strong pairs involving them may be missing (raise somalier_q4_top_k)"

proc add_forced_pairs(candidates: var seq[uint64], groups: openArray[pair],
    sample_names: openArray[string]) =
  var by_name = initTable[string, int]()
  for i, name in sample_names: by_name[name] = i
  for group in groups:
    if group.a notin by_name or group.b notin by_name: continue
    let first = min(by_name[group.a], by_name[group.b])
    let second = max(by_name[group.a], by_name[group.b])
    if first != second: candidates.add(pack_pair(first, second))
  candidates.sort
  if candidates.len > 1:
    var write_at = 1
    for read_at in 1 ..< candidates.len:
      if candidates[read_at] != candidates[write_at - 1]:
        candidates[write_at] = candidates[read_at]
        write_at.inc
    candidates.setLen(write_at)

proc q4_add_anchor(anchors: var seq[seq[q4_anchor]], src, dst: int,
    rel_val: float32) {.inline.} =
  var list = addr anchors[src]
  if list[].len < two_hop_anchors:
    list[].add(q4_anchor(id: dst.uint32, rel: rel_val))
    return
  var min_idx = 0
  for i in 1 ..< list[].len:
    if list[][i].rel < list[][min_idx].rel:
      min_idx = i
  if rel_val > list[][min_idx].rel:
    list[][min_idx] = q4_anchor(id: dst.uint32, rel: rel_val)

proc q4_generate_two_hop_candidates(sample_count: int,
    anchors: seq[seq[q4_anchor]], scored_pairs: openArray[uint64]): seq[uint64] =
  ## Bounded relatives-of-relatives rescue: inspect two-hop paths through each
  ## sample's top `two_hop_anchors` strong exact relatives (rel > 0.20) and
  ## propose at most `two_hop_targets` unseen targets per sample.
  ## `scored_pairs` must be sorted ascending.
  if two_hop_anchors <= 0 or two_hop_targets <= 0: return @[]
  var scores_tbl = initTable[int, tuple[shared: int, weight: float64]]()
  var ranked: seq[q4_two_hop_score]
  for a in 0 ..< sample_count:
    if anchors[a].len == 0: continue
    scores_tbl.clear()
    for ab in anchors[a]:
      let b = ab.id.int
      let w_ab = ab.rel.float64
      for bc in anchors[b]:
        let c = bc.id.int
        if c == a: continue
        let key = pack_pair(min(a, c), max(a, c))
        if scored_pairs.binarySearch(key) >= 0: continue
        var entry = scores_tbl.getOrDefault(c, (0, 0.0))
        entry.shared.inc
        entry.weight += w_ab * bc.rel.float64
        scores_tbl[c] = entry
    if scores_tbl.len == 0: continue
    ranked.setLen(0)
    for target, entry in scores_tbl:
      ranked.add(q4_two_hop_score(target: target, shared: entry.shared,
        weight: entry.weight))
    ranked.sort(proc(x, y: q4_two_hop_score): int =
      result = cmp(y.shared, x.shared)
      if result == 0: result = cmp(y.weight, x.weight)
      if result == 0: result = cmp(x.target, y.target))
    let limit = min(two_hop_targets, ranked.len)
    for i in 0 ..< limit:
      let c = ranked[i].target
      result.add(pack_pair(min(a, c), max(a, c)))
  result.sort
  if result.len > 1:
    var write_at = 1
    for read_at in 1 ..< result.len:
      if result[read_at] != result[write_at - 1]:
        result[write_at] = result[read_at]
        write_at.inc
    result.setLen(write_at)

proc run_q4_relate(paths: seq[string], sites_path, groups_path,
    ped_path, output_prefix: string, sample_prefix: seq[string],
    min_depth: int, min_ab, charr_hom_rate, charr_hom_alpha: float64,
    infer: bool) =
  stderr.write_line "[somalier] Q4 candidate mode is experimental"
  stderr.write_line "[somalier] Q4 compile_config " & q4_config_summary
  stderr.write_line "[somalier] Q4 projection=" & q4_projection_version &
    " metric=" & metricImplementation()
  stderr.write_line "[somalier] Q4 validates panel site counts; the current .somalier format does not store a panel checksum"
  stderr.write_line &"[somalier] Q4 caller min_depth={min_depth} min_ab={min_ab} " &
    &"hom_ref_ab<{hom_ref_cutoff} hom_alt_ab>{hom_alt_cutoff}"
  if min_depth != 7 or abs(min_ab - 0.3) > 1e-9 or
      abs(hom_ref_cutoff - 0.01) > 1e-12 or
      abs(hom_alt_cutoff - 0.99) > 1e-12:
    stderr.write_line "[somalier] WARNING: Q4 retrieval was validated with --min-depth 7, --min-ab 0.3, hom-ref AB < 0.01, and hom-alt AB > 0.99"

  var t0 = cpuTime()
  var loaded = q4_load_and_index(paths, sites_path, min_ab, min_depth,
    projection_batch_size, query_threads, charr_hom_rate, charr_hom_alpha,
    candidate_output_path)
  stderr.write_line &"[somalier] Q4 loaded, projected, and indexed {loaded.final.samples.len} samples in {cpuTime() - t0:.2f}s"

  var samples: seq[Sample]
  var groups: seq[pair]
  if ped_path != "": samples = parse_ped(ped_path)
  groups.add_ped_samples(samples, loaded.final.samples)
  groups.add_prefixed_samples(loaded.final.samples, sample_prefix)
  groups.add(readGroups(groups_path, groups))
  groups.sort(cmp_pair)
  loaded.candidates.add_forced_pairs(groups, loaded.final.samples)

  var fh_tsv, fh_samples: File
  if not open(fh_tsv, output_prefix & "pairs.tsv", fmWrite):
    quit "couldn't open output file"
  if not open(fh_samples, output_prefix & "samples.tsv", fmWrite):
    quit "couldn't open output file"
  fh_tsv.write_line '#', header.replace("$", "")

  let write_html = html_max_samples > 0 and
    loaded.final.samples.len <= html_max_samples
  var fh_html: File
  var tmpls: seq[string]
  var rels: seq[relations]
  if write_html:
    if not open(fh_html, output_prefix & "html", fmWrite):
      quit "couldn't open html output file"
    tmpls = tmpl_html.split("<INPUT_JSON>")
    fh_html.write(tmpls[0].replace("<SAMPLE_JSON>", toj(loaded.final.samples,
      loaded.final.stats, loaded.final.gt_counts, loaded.charr_stats,
      samples.to_sex_lookup)))
  else:
    stderr.write_line &"[somalier] skipping HTML for {loaded.final.samples.len} samples (compiled Q4 HTML limit={html_max_samples})"

  let check_hom_alts = getEnv("SOMALIER_CHECK_HOM_ALTS") != ""
  var grouped: seq[pair]
  var parent_child_pair = newTable[string, seq[string]]()
  var sib_pairs = newTable[string, seq[string]]()
  var rel_gt_0p2 = newTable[string, seq[string]]()
  var written_pairs = 0

  let use_two_hop = two_hop_anchors > 0 and two_hop_targets > 0
  var anchors = if use_two_hop: newSeq[seq[q4_anchor]](loaded.final.samples.len) else: @[]

  template process_candidate(packed: uint64, collect_anchors: bool) =
    let ids = unpack_pair(packed)
    var rel = loaded.final.relatedness(ids.first, ids.second)
    rel.sample_a = loaded.final.samples[ids.first]
    rel.sample_b = loaded.final.samples[ids.second]
    let rr = rel.rel
    var computed_robust = false
    var robust_h0 = 0.0
    if collect_anchors:
      if rr > q4_two_hop_anchor_rel and rel.n >= 100'u16 and
          loaded.final.gt_counts.high_quality(ids.first, check_hom_alts) and
          loaded.final.gt_counts.high_quality(ids.second, check_hom_alts):
        # Gate two-hop anchors with robust_relatedness > 0.05 when available so
        # contaminated hubs (high KING from excess hets, robust centered near 0)
        # cannot pollute anchor lists while tolerating moderate H0 underestimate
        # on true second-degree pairs.
        let rob = loaded.robust_model.robust_relatedness_and_h0(
          loaded.final.make_robust_view(ids.first),
          loaded.final.make_robust_view(ids.second),
          rel.n, rel.ibs0, rel.ibs2, rel.shared_hets, ids.first, ids.second)
        rel.robust_rel = rob.rel
        robust_h0 = rob.h0
        computed_robust = true
        if rel.robust_rel.classify == fcNan or
            rel.robust_rel > q4_two_hop_anchor_robust_floor:
          let anchor_w = if rel.robust_rel.classify == fcNan: rr.float32
                         else: rel.robust_rel.float32
          anchors.q4_add_anchor(ids.first, ids.second, anchor_w)
          anchors.q4_add_anchor(ids.second, ids.first, anchor_w)
    if rr > 0.125:
      grouped.add((rel.sample_a, rel.sample_b, rr))
    var group_index = groups.binarySearch((rel.sample_a, rel.sample_b, -1.0),
      cmp_pair)
    if group_index == -1:
      group_index = groups.binarySearch((rel.sample_b, rel.sample_a, -1.0),
        cmp_pair)
    let expected = if group_index == -1: -1.0 else: groups[group_index].rel
    let ibs_ratio = if rel.ibs2 == 0'u16: 0.0 else: rel.ibs0.float / rel.ibs2.float
    if rr > 0.4 and rr < 0.6 and ibs_ratio < 0.005:
      parent_child_pair.mgetOrPut(rel.sample_a, @[]).add(rel.sample_b)
      parent_child_pair.mgetOrPut(rel.sample_b, @[]).add(rel.sample_a)
    elif rr > 0.38 and rr < 0.62 and ibs_ratio > 0.015 and ibs_ratio < 0.052:
      sib_pairs.mgetOrPut(rel.sample_a, @[]).add(rel.sample_b)
      sib_pairs.mgetOrPut(rel.sample_b, @[]).add(rel.sample_a)
    elif rr > 0.96 and ibs_ratio < 0.005:
      if expected > 0.4 and infer:
        sib_pairs.mgetOrPut(rel.sample_a, @[]).add(rel.sample_b)
        sib_pairs.mgetOrPut(rel.sample_b, @[]).add(rel.sample_a)
    elif rr > 0.2 and loaded.final.gt_counts.high_quality(ids.first,
        check_hom_alts) and loaded.final.gt_counts.high_quality(ids.second,
        check_hom_alts):
      rel_gt_0p2.mgetOrPut(rel.sample_a, @[]).add(rel.sample_b)
      rel_gt_0p2.mgetOrPut(rel.sample_b, @[]).add(rel.sample_a)

    var interesting = expected != -1 or rr > 0.05
    if not interesting:
      if not computed_robust:
        let rob = loaded.robust_model.robust_relatedness_and_h0(
          loaded.final.make_robust_view(ids.first),
          loaded.final.make_robust_view(ids.second),
          rel.n, rel.ibs0, rel.ibs2, rel.shared_hets, ids.first, ids.second)
        rel.robust_rel = rob.rel
        robust_h0 = rob.h0
        computed_robust = true
      if robust_h0 >= q4_robust_report_min_h0 and
          rel.robust_rel.classify != fcNan and
          rel.robust_rel > q4_robust_report_floor:
        interesting = true
    if interesting:
      if not computed_robust:
        rel.robust_rel = loaded.robust_model.robust_relatedness(
          loaded.final.make_robust_view(ids.first),
          loaded.final.make_robust_view(ids.second),
          rel.n, rel.ibs0, rel.ibs2, rel.shared_hets, ids.first, ids.second)
      fh_tsv.write_line rel.tsv(expected)
      written_pairs.inc
      if write_html: rels.add(rel, max(0, expected))

  for packed in loaded.candidates:
    process_candidate(packed, use_two_hop)

  var two_hop_count = 0
  if use_two_hop:
    let two_hop_candidates = q4_generate_two_hop_candidates(
      loaded.final.samples.len, anchors, loaded.candidates)
    two_hop_count = two_hop_candidates.len
    if candidate_output_path.len > 0 and two_hop_count > 0:
      var manifest: File
      if not open(manifest, candidate_output_path, fmAppend):
        raise newException(IOError, "could not append Q4 two-hop candidates to: " &
          candidate_output_path)
      defer: manifest.close()
      for packed in two_hop_candidates:
        let ids = unpack_pair(packed)
        manifest.write_line &"{loaded.final.samples[ids.first]}\t{loaded.final.samples[ids.second]}\tNaN\ttwo_hop"
    for packed in two_hop_candidates:
      process_candidate(packed, false)

  if write_html:
    fh_html.write(%* rels)
    fh_html.write(tmpls[1])
    fh_html.close()
    stderr.write_line "[somalier] wrote Q4 candidate HTML to: " & output_prefix & "html"

  var looker = loaded.final.look(samples, loaded.final.stats,
    parent_child_pair, sib_pairs, rel_gt_0p2)
  fh_samples.write_ped(loaded.final, loaded.final.stats,
    loaded.final.gt_counts, loaded.charr_stats, looker, infer)
  fh_tsv.close()
  grouped.write(output_prefix)
  stderr.write_line &"[somalier] Q4 candidates reciprocal={loaded.reciprocal_count} direct={loaded.direct_count} one_sided_direct={loaded.one_sided_direct_count} saturated_samples={loaded.saturated_count} rescued={loaded.rescued_count} two_hop={two_hop_count} scored={loaded.candidates.len + two_hop_count} written={written_pairs} possible={loaded.final.samples.len.int64 * (loaded.final.samples.len - 1).int64 div 2}"
  stderr.write_line "[somalier] wrote groups to: " & output_prefix & "groups.tsv"
  stderr.write_line "[somalier] wrote samples to: " & output_prefix & "samples.tsv"
  stderr.write_line "[somalier] wrote pair-wise relatedness metrics to: " &
    output_prefix & "pairs.tsv"