## Inbreeding- and symmetric-dropout-robust relatedness estimation.
##
## Computes:
##   r_robust = 2 - (n + ibs0 - ibs2 + shared_hets) / H0
## where H0 = sum_{s in joint} [p_is*(1-p_js) + p_js*(1-p_is)] with p_is
## clamped to [0, 1] (reducing to sum_{s in joint} 2*p_s*(1-p_s) when
## n_pcs == 0). Individual inbreeding F_i, F_j and allele-symmetric
## heterozygous dropout cancel in expectation; reference-biased dropout and
## mismatched population AFs do not cancel.
##
## Kept dependency-free (only stdlib + ./bitset) so exhaustive and sparse
## relate share the exact same model and this module can be cherry-picked
## independently of the large-cohort USearch code.

import algorithm
import bitops
import math
import ./bitset

const
  robust_unrelated_max_subsample* = 512
  robust_unrelated_min_for_adaptive* = 100
  robust_unrelated_min_for_calibrate* = 10
  robust_calibrate_max_samples* = 60
  robust_unrelated_king_cutoff* = 0.08'f64
  robust_af_prior_samples* = 10.0'f32
  robust_pc_eigen_ratio* = 4.0'f64
  robust_pc_ridge* = 1e-3'f64

type
  robust_bitset_view* = object
    words*: ptr UncheckedArray[uint64]
    len*: int

  robust_genotype_view* = object
    hom_ref*: robust_bitset_view
    het*: robust_bitset_view
    hom_alt*: robust_bitset_view

  RobustModel* = object
    site_count*: int
    base_pq*: float64
    total_2pq*: float64
    site_p*: seq[float32]    # per-site cohort/panel AF p_s
    site_2pq*: seq[float64]  # per-site 2*p_s*(1-p_s) in float64 to match total_2pq precision
    n_pcs*: int
    site_v*: seq[float32]    # flat [S * n_pcs]: orthonormal PC loadings v_sk
    site_w*: seq[float32]    # flat [S * n_pcs]: 0.5 * sqrt(2*p_s*(1-p_s)) * v_sk
    u_scores*: seq[float32]  # flat [N * n_pcs]: per-sample LS PC scores
    sample_p*: seq[float32]  # optional cached clamped p_is [N * S] when N*S <= 100M
    unrelated_count*: int
    used_adaptive_af*: bool
    h0_scale*: float64

proc to_robust_bitset_view*(value: bitset): robust_bitset_view {.inline.} =
  result.len = value.len
  if value.len > 0:
    result.words = cast[ptr UncheckedArray[uint64]](unsafeAddr value[0])

proc to_robust_view*(value: genotypes): robust_genotype_view {.inline.} =
  result.hom_ref = value.hom_ref.to_robust_bitset_view
  result.het = value.het.to_robust_bitset_view
  result.hom_alt = value.hom_alt.to_robust_bitset_view

proc to_robust_view*(arena: openArray[uint64], sample,
    words: int): robust_genotype_view {.inline.} =
  if words == 0 or arena.len == 0: return
  let base = sample * 3 * words
  result.hom_ref = robust_bitset_view(
    words: cast[ptr UncheckedArray[uint64]](unsafeAddr arena[base]),
    len: words)
  result.het = robust_bitset_view(
    words: cast[ptr UncheckedArray[uint64]](unsafeAddr arena[base + words]),
    len: words)
  result.hom_alt = robust_bitset_view(
    words: cast[ptr UncheckedArray[uint64]](unsafeAddr arena[base + 2 * words]),
    len: words)

proc init_robust_model*(afs: openArray[float32]): RobustModel =
  result.site_count = afs.len
  result.site_p = newSeq[float32](afs.len)
  result.site_2pq = newSeq[float64](afs.len)
  var pq = 0.0
  var total = 0.0
  for i, p in afs:
    let pf = p.float64
    let pqi = pf * (1.0 - pf)
    let two_pq = 2.0 * pqi
    pq += pqi
    total += two_pq
    result.site_p[i] = p
    result.site_2pq[i] = two_pq
  result.base_pq = pq
  result.total_2pq = total
  result.h0_scale = 1.0

proc word_valid_mask(w, site_count: int): uint64 {.inline.} =
  ## Bits of 64-bit word `w` that hold real sites (clears padding in the last word).
  let rem = site_count - (w shl 6)
  if rem >= 64: high(uint64) else: (1'u64 shl rem) - 1'u64

proc count_called_sites*(gt: robust_genotype_view, site_count: int): int {.inline.} =
  for w in 0 ..< gt.hom_ref.len:
    let
      valid_mask = word_valid_mask(w, site_count)
      known = (gt.hom_ref.words[w] or gt.het.words[w] or gt.hom_alt.words[w]) and valid_mask
    result += countSetBits(known)

proc autosomal_king_pair*(a, b: robust_genotype_view,
    site_count: int): tuple[rel: float64, joint: int, het_ab: int] {.inline.} =
  var shared_hets, ibs0, het_ab, joint_cnt: int
  for w in 0 ..< a.hom_ref.len:
    let
      valid_mask = word_valid_mask(w, site_count)
      a0 = a.hom_ref.words[w] and valid_mask
      a1 = a.het.words[w] and valid_mask
      a2 = a.hom_alt.words[w] and valid_mask
      b0 = b.hom_ref.words[w] and valid_mask
      b1 = b.het.words[w] and valid_mask
      b2 = b.hom_alt.words[w] and valid_mask
      joint = (a0 or a1 or a2) and (b0 or b1 or b2)
    joint_cnt += countSetBits(joint)
    shared_hets += countSetBits(a1 and b1)
    ibs0 += countSetBits((a0 and b2) or (a2 and b0))
    het_ab += countSetBits(a1 and joint) + countSetBits(b1 and joint)
  let r = if het_ab == 0: 0.0 else: 2.0 * (shared_hets.float64 - 2.0 * ibs0.float64) / het_ab.float64
  (r, joint_cnt, het_ab)

proc select_unrelated_subset*(views: openArray[robust_genotype_view],
    sample_names: openArray[string], site_count: int): seq[int] =
  ## Deterministic mutually-unrelated subset (KING-robust < 0.08) from up to
  ## `robust_unrelated_max_subsample` samples chosen by sample name, then added
  ## greedily from fewest to most KING conflicts.
  ## Excludes blank / low-call-rate samples relative to the cohort's typical
  ## called-site count (so exome/RNA-seq cohorts covering < 50% of the sites VCF
  ## still qualify) and non-comparable pairs.
  let n = views.len
  if n == 0 or site_count == 0: return @[]
  var order = newSeq[(string, int)](n)
  for i in 0 ..< n: order[i] = (sample_names[i], i)
  order.sort

  let sub_n = min(n, robust_unrelated_max_subsample)
  let min_called = min(100, max(1, site_count div 2))
  var sampled = newSeqOfCap[(int, int)](sub_n)
  var valid_counts = newSeqOfCap[int](sub_n)
  if sub_n == n:
    for pair in order:
      let idx = pair[1]
      let c = count_called_sites(views[idx], site_count)
      sampled.add((idx, c))
      if c >= min_called: valid_counts.add(c)
  else:
    for i in 0 ..< sub_n:
      let idx = order[(i * (n - 1)) div (sub_n - 1)][1]
      let c = count_called_sites(views[idx], site_count)
      sampled.add((idx, c))
      if c >= min_called: valid_counts.add(c)

  if valid_counts.len == 0: return @[]
  valid_counts.sort
  let ref_called = valid_counts[(valid_counts.len * 3) div 4]
  let min_sample_called = max(min_called, ref_called div 2)
  let min_joint = min(100, max(1, min_sample_called div 2))

  var sub = newSeqOfCap[int](sampled.len)
  for pair in sampled:
    if pair[1] >= min_sample_called:
      sub.add(pair[0])

  # Visit samples with the fewest conflicts first (ties stay in sample-name
  # order). Contamination inflates KING against most of the cohort, so in plain
  # name order one early contaminated sample would evict nearly every clean one.
  let m = sub.len
  var conflicts = newSeq[bool](m * m)
  var order_by_conflicts = newSeq[(int, int)](m) # (conflict count, index in sub)
  for i in 0 ..< m: order_by_conflicts[i] = (0, i)
  for i in 0 ..< m:
    for j in i + 1 ..< m:
      let kp = autosomal_king_pair(views[sub[i]], views[sub[j]], site_count)
      if kp.joint < min_joint or kp.het_ab == 0 or
          kp.rel >= robust_unrelated_king_cutoff:
        conflicts[i * m + j] = true
        conflicts[j * m + i] = true
        order_by_conflicts[i][0].inc
        order_by_conflicts[j][0].inc
  order_by_conflicts.sort

  var kept = newSeqOfCap[int](m)
  for entry in order_by_conflicts:
    let candidate = entry[1]
    var related = false
    for k in kept:
      if conflicts[candidate * m + k]:
        related = true
        break
    if not related:
      kept.add(candidate)

  result = newSeqOfCap[int](kept.len)
  for k in kept: result.add(sub[k])

proc next_splitmix64_local(state: var uint64): uint64 {.inline.} =
  state += 0x9e3779b97f4a7c15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

proc orthonormalize_cols(mat: var seq[float64], rows, cols: int) =
  ## Modified Gram-Schmidt orthonormalization of a row-major [rows x cols] matrix.
  for c in 0 ..< cols:
    for prev in 0 ..< c:
      var dot = 0.0
      for r in 0 ..< rows:
        dot += mat[r * cols + prev] * mat[r * cols + c]
      for r in 0 ..< rows:
        mat[r * cols + c] -= dot * mat[r * cols + prev]
    var norm2 = 0.0
    for r in 0 ..< rows:
      let v = mat[r * cols + c]
      norm2 += v * v
    if norm2 > 1e-18:
      let inv_norm = 1.0 / sqrt(norm2)
      for r in 0 ..< rows:
        mat[r * cols + c] *= inv_norm
    else:
      for r in 0 ..< rows:
        mat[r * cols + c] = 0.0

proc jacobi_symeig(a_in: seq[float64], n: int): tuple[vals: seq[float64], vecs: seq[float64]] =
  ## Cyclic Jacobi eigensolver for a small symmetric [n x n] matrix (n <= 20).
  var a = a_in
  var v = newSeq[float64](n * n)
  for i in 0 ..< n: v[i * n + i] = 1.0
  for sweep in 0 ..< 50:
    var max_off = 0.0
    for p in 0 ..< n:
      for q in p + 1 ..< n:
        let apq = a[p * n + q]
        if abs(apq) > max_off: max_off = abs(apq)
        if abs(apq) < 1e-13: continue
        let app = a[p * n + p]
        let aqq = a[q * n + q]
        let tau = (aqq - app) / (2.0 * apq)
        let t = if tau >= 0.0: 1.0 / (tau + sqrt(1.0 + tau * tau))
                else: -1.0 / (-tau + sqrt(1.0 + tau * tau))
        let c = 1.0 / sqrt(1.0 + t * t)
        let s = t * c
        a[p * n + p] = app - t * apq
        a[q * n + q] = aqq + t * apq
        a[p * n + q] = 0.0
        a[q * n + p] = 0.0
        for r in 0 ..< n:
          if r == p or r == q: continue
          let arp = a[r * n + p]
          let arq = a[r * n + q]
          let nrp = c * arp - s * arq
          let nrq = s * arp + c * arq
          a[r * n + p] = nrp
          a[p * n + r] = nrp
          a[r * n + q] = nrq
          a[q * n + r] = nrq
        for r in 0 ..< n:
          let vrp = v[r * n + p]
          let vrq = v[r * n + q]
          v[r * n + p] = c * vrp - s * vrq
          v[r * n + q] = s * vrp + c * vrq
    if max_off < 1e-12: break
  result.vals = newSeq[float64](n)
  for i in 0 ..< n: result.vals[i] = a[i * n + i]
  result.vecs = v

proc solve_spd*(a: openArray[float64], b: openArray[float64],
    k: int, x: var seq[float64]) =
  ## Solve the k x k symmetric positive-definite system A x = b via Cholesky.
  var L = newSeq[float64](k * k)
  for i in 0 ..< k:
    for j in 0 .. i:
      var s = a[i * k + j]
      for m in 0 ..< j:
        s -= L[i * k + m] * L[j * k + m]
      if i == j:
        L[i * k + j] = sqrt(max(s, 1e-12))
      else:
        L[i * k + j] = s / L[j * k + j]
  var y = newSeq[float64](k)
  for i in 0 ..< k:
    var s = b[i]
    for m in 0 ..< i:
      s -= L[i * k + m] * y[m]
    y[i] = s / L[i * k + i]
  x.setLen(k)
  for i in countdown(k - 1, 0):
    var s = y[i]
    for m in i + 1 ..< k:
      s -= L[m * k + i] * x[m]
    x[i] = s / L[i * k + i]

proc compute_sample_pc_score*(m: RobustModel, gt: robust_genotype_view,
    std_lut: openArray[array[3, float32]], u_out: var seq[float64]) =
  ## Estimate one sample's ancestry PC score vector via ridge-regularized least
  ## squares over its called sites so missingness does not attenuate scores.
  let
    k = m.n_pcs
    site_count = m.site_count
  u_out.setLen(k)
  if k == 0 or site_count == 0: return
  var rhs = newSeq[float64](k)
  var n_called = 0
  for w in 0 ..< gt.hom_ref.len:
    let
      site_base = w shl 6
      valid_mask = word_valid_mask(w, site_count)
    var m0 = gt.hom_ref.words[w] and valid_mask
    while m0 != 0'u64:
      let bit = countTrailingZeroBits(m0)
      let s = site_base + bit
      let x = std_lut[s][0].float64
      let v_off = s * k
      for r in 0 ..< k: rhs[r] += x * m.site_v[v_off + r].float64
      n_called.inc
      m0 = m0 and (m0 - 1'u64)
    var m1 = gt.het.words[w] and valid_mask
    while m1 != 0'u64:
      let bit = countTrailingZeroBits(m1)
      let s = site_base + bit
      let x = std_lut[s][1].float64
      let v_off = s * k
      for r in 0 ..< k: rhs[r] += x * m.site_v[v_off + r].float64
      n_called.inc
      m1 = m1 and (m1 - 1'u64)
    var m2 = gt.hom_alt.words[w] and valid_mask
    while m2 != 0'u64:
      let bit = countTrailingZeroBits(m2)
      let s = site_base + bit
      let x = std_lut[s][2].float64
      let v_off = s * k
      for r in 0 ..< k: rhs[r] += x * m.site_v[v_off + r].float64
      n_called.inc
      m2 = m2 and (m2 - 1'u64)
  if n_called == 0:
    for r in 0 ..< k: u_out[r] = 0.0
    return
  if n_called >= site_count:
    for r in 0 ..< k: u_out[r] = rhs[r]
    return

  var gram = newSeq[float64](k * k)
  if n_called * 2 < site_count:
    for w in 0 ..< gt.hom_ref.len:
      let
        site_base = w shl 6
        valid_mask = word_valid_mask(w, site_count)
      var cm = (gt.hom_ref.words[w] or gt.het.words[w] or gt.hom_alt.words[w]) and valid_mask
      while cm != 0'u64:
        let bit = countTrailingZeroBits(cm)
        let v_off = (site_base + bit) * k
        for r in 0 ..< k:
          let vr = m.site_v[v_off + r].float64
          for c in r ..< k:
            gram[r * k + c] += vr * m.site_v[v_off + c].float64
        cm = cm and (cm - 1'u64)
  else:
    for r in 0 ..< k: gram[r * k + r] = 1.0
    for w in 0 ..< gt.hom_ref.len:
      let
        site_base = w shl 6
        valid_mask = word_valid_mask(w, site_count)
      var mm = (not (gt.hom_ref.words[w] or gt.het.words[w] or gt.hom_alt.words[w])) and valid_mask
      while mm != 0'u64:
        let bit = countTrailingZeroBits(mm)
        let v_off = (site_base + bit) * k
        for r in 0 ..< k:
          let vr = m.site_v[v_off + r].float64
          for c in r ..< k:
            gram[r * k + c] -= vr * m.site_v[v_off + c].float64
        mm = mm and (mm - 1'u64)
  for r in 0 ..< k:
    gram[r * k + r] = max(0.0, gram[r * k + r]) + robust_pc_ridge
    for c in 0 ..< r:
      gram[r * k + c] = gram[c * k + r]
  solve_spd(gram, rhs, k, u_out)

proc calibrate_h0_scale(m: var RobustModel, views: openArray[robust_genotype_view],
    unrelated: openArray[int])

proc fit_robust_model*(views: openArray[robust_genotype_view],
    sample_names: openArray[string], panel_afs: openArray[float32],
    use_adaptive_af: bool = true, max_pcs: int = 8): RobustModel =
  ## Fit the shared cohort-adaptive AF + ancestry PC model used identically by
  ## both exhaustive and Q4 relate. Dependency-free pure Nim.
  let
    n_samples = views.len
    site_count = panel_afs.len
  if site_count == 0:
    return RobustModel()

  let unrelated = if use_adaptive_af or max_pcs > 0:
      select_unrelated_subset(views, sample_names, site_count)
    else:
      @[]

  var eff_afs = newSeq[float32](site_count)
  let do_adaptive = use_adaptive_af and
    unrelated.len >= robust_unrelated_min_for_adaptive
  if not do_adaptive:
    for s in 0 ..< site_count: eff_afs[s] = panel_afs[s]
  else:
    var n_called = newSeq[uint32](site_count)
    var sum_dosage = newSeq[uint32](site_count)
    for sample in unrelated:
      let gt = views[sample]
      for w in 0 ..< gt.hom_ref.len:
        let
          site_base = w shl 6
          valid_mask = word_valid_mask(w, site_count)
          w0 = gt.hom_ref.words[w] and valid_mask
          w1 = gt.het.words[w] and valid_mask
          w2 = gt.hom_alt.words[w] and valid_mask
        var m = w0 or w1 or w2
        while m != 0'u64:
          let bit = countTrailingZeroBits(m)
          let s = site_base + bit
          let b = 1'u64 shl bit
          n_called[s].inc
          if (w1 and b) != 0'u64: sum_dosage[s] += 1'u32
          elif (w2 and b) != 0'u64: sum_dosage[s] += 2'u32
          m = m and (m - 1'u64)
    for s in 0 ..< site_count:
      let p = (sum_dosage[s].float32 + 2.0'f32 * robust_af_prior_samples * panel_afs[s]) /
        max(1.0'f32, 2.0'f32 * (n_called[s].float32 + robust_af_prior_samples))
      eff_afs[s] = clamp(p, 0.0'f32, 1.0'f32)

  result = init_robust_model(eff_afs)
  result.unrelated_count = unrelated.len
  result.used_adaptive_af = do_adaptive

  if max_pcs <= 0 or unrelated.len < robust_unrelated_min_for_adaptive:
    if use_adaptive_af:
      result.calibrate_h0_scale(views, unrelated)
    return

  # Build standardized dosage matrix Xu [n_u x S] on the unrelated subset and
  # find top ancestry PCs via deterministic randomized subspace iteration.
  let n_u = unrelated.len
  var std_lut = newSeq[array[3, float32]](site_count)
  for s, p in eff_afs:
    let inv_sd = 1.0'f32 / sqrt(max(2.0'f32 * p * (1.0'f32 - p), 2e-4'f32))
    let mean = 2.0'f32 * p
    std_lut[s][0] = (0.0'f32 - mean) * inv_sd
    std_lut[s][1] = (1.0'f32 - mean) * inv_sd
    std_lut[s][2] = (2.0'f32 - mean) * inv_sd

  var xu = newSeq[float32](n_u * site_count)
  var total_trace = 0.0
  for i, sample in unrelated:
    let gt = views[sample]
    let row_off = i * site_count
    for w in 0 ..< gt.hom_ref.len:
      let
        site_base = w shl 6
        valid_mask = word_valid_mask(w, site_count)
      var m0 = gt.hom_ref.words[w] and valid_mask
      while m0 != 0'u64:
        let bit = countTrailingZeroBits(m0)
        let s = site_base + bit
        let v = std_lut[s][0]
        xu[row_off + s] = v
        total_trace += v.float64 * v.float64
        m0 = m0 and (m0 - 1'u64)
      var m1 = gt.het.words[w] and valid_mask
      while m1 != 0'u64:
        let bit = countTrailingZeroBits(m1)
        let s = site_base + bit
        let v = std_lut[s][1]
        xu[row_off + s] = v
        total_trace += v.float64 * v.float64
        m1 = m1 and (m1 - 1'u64)
      var m2 = gt.hom_alt.words[w] and valid_mask
      while m2 != 0'u64:
        let bit = countTrailingZeroBits(m2)
        let s = site_base + bit
        let v = std_lut[s][2]
        xu[row_off + s] = v
        total_trace += v.float64 * v.float64
        m2 = m2 and (m2 - 1'u64)

  let k_max = min(max_pcs, max(1, n_u div 20))
  let q_dim = min(n_u, k_max + 6)
  var q = newSeq[float64](n_u * q_dim)
  var rng_state = 1729'u64
  for idx in 0 ..< q.len:
    q[idx] = if (next_splitmix64_local(rng_state) and 1'u64) == 0: -1.0 else: 1.0
  orthonormalize_cols(q, n_u, q_dim)

  var z = newSeq[float64](site_count * q_dim)
  for iter in 0 ..< 10:
    for idx in 0 ..< z.len: z[idx] = 0.0
    for i in 0 ..< n_u:
      let x_off = i * site_count
      let q_off = i * q_dim
      for s in 0 ..< site_count:
        let xval = xu[x_off + s].float64
        if xval != 0.0:
          let z_off = s * q_dim
          for c in 0 ..< q_dim:
            z[z_off + c] += xval * q[q_off + c]
    for idx in 0 ..< q.len: q[idx] = 0.0
    for i in 0 ..< n_u:
      let x_off = i * site_count
      let q_off = i * q_dim
      for s in 0 ..< site_count:
        let xval = xu[x_off + s].float64
        if xval != 0.0:
          let z_off = s * q_dim
          for c in 0 ..< q_dim:
            q[q_off + c] += xval * z[z_off + c]
    orthonormalize_cols(q, n_u, q_dim)

  # Final Z = Xu^T * Q and Rayleigh matrix B = Z^T * Z (q_dim x q_dim)
  for idx in 0 ..< z.len: z[idx] = 0.0
  for i in 0 ..< n_u:
    let x_off = i * site_count
    let q_off = i * q_dim
    for s in 0 ..< site_count:
      let xval = xu[x_off + s].float64
      if xval != 0.0:
        let z_off = s * q_dim
        for c in 0 ..< q_dim:
          z[z_off + c] += xval * q[q_off + c]

  var b_mat = newSeq[float64](q_dim * q_dim)
  for s in 0 ..< site_count:
    let z_off = s * q_dim
    for r in 0 ..< q_dim:
      let zr = z[z_off + r]
      for c in r ..< q_dim:
        b_mat[r * q_dim + c] += zr * z[z_off + c]
  for r in 0 ..< q_dim:
    for c in 0 ..< r:
      b_mat[r * q_dim + c] = b_mat[c * q_dim + r]

  let (eigvals, eigvecs) = jacobi_symeig(b_mat, q_dim)
  var eig_order = newSeq[int](q_dim)
  for i in 0 ..< q_dim: eig_order[i] = i
  eig_order.sort(proc(a, b: int): int = cmp(eigvals[b], eigvals[a]))

  var top_sum = 0.0
  for i in 0 ..< q_dim: top_sum += max(0.0, eigvals[i])
  let bulk_mean = max(1e-9, (total_trace - top_sum) / max(1, n_u - q_dim).float64)

  var keep = newSeqOfCap[int](k_max)
  for i in 0 ..< k_max:
    let idx = eig_order[i]
    if eigvals[idx] > robust_pc_eigen_ratio * bulk_mean:
      keep.add(idx)
    else:
      break
  if keep.len == 0:
    if use_adaptive_af:
      result.calibrate_h0_scale(views, unrelated)
    return

  let n_keep = keep.len
  result.n_pcs = n_keep
  result.site_v = newSeq[float32](site_count * n_keep)
  result.site_w = newSeq[float32](site_count * n_keep)
  var col_v = newSeq[float64](site_count)
  for j, eig_idx in keep:
    var norm2 = 0.0
    var max_abs = 0.0
    var max_sign = 1.0
    for s in 0 ..< site_count:
      let z_off = s * q_dim
      var val = 0.0
      for r in 0 ..< q_dim:
        val += z[z_off + r] * eigvecs[r * q_dim + eig_idx]
      col_v[s] = val
      norm2 += val * val
      if abs(val) > max_abs:
        max_abs = abs(val)
        max_sign = if val < 0.0: -1.0 else: 1.0
    let inv_norm = if norm2 > 1e-12: max_sign / sqrt(norm2) else: 0.0
    for s in 0 ..< site_count:
      let v_norm = col_v[s] * inv_norm
      let p = eff_afs[s].float64
      let sd_half = 0.5 * sqrt(max(2.0 * p * (1.0 - p), 1e-6))
      result.site_v[s * n_keep + j] = v_norm.float32
      result.site_w[s * n_keep + j] = (sd_half * v_norm).float32

  # Compute ridge-regularized least-squares PC scores for every sample.
  result.u_scores = newSeq[float32](n_samples * n_keep)
  var u_buf: seq[float64]
  for i in 0 ..< n_samples:
    result.compute_sample_pc_score(views[i], std_lut, u_buf)
    let u_off = i * n_keep
    for r in 0 ..< n_keep:
      result.u_scores[u_off + r] = u_buf[r].float32

  # Cache clamped per-sample allele frequencies when memory fits within ~400 MB
  # (all exhaustive cohorts up to ~5,800 samples at 17k sites) to avoid
  # recomputing PC dot products and clamping for every written pair.
  if n_samples.int64 * site_count.int64 <= 100_000_000'i64:
    result.sample_p = newSeq[float32](n_samples * site_count)
    for i in 0 ..< n_samples:
      let u_off = i * n_keep
      let p_row = i * site_count
      for s in 0 ..< site_count:
        let w_off = s * n_keep
        var d = 0.0'f64
        for r in 0 ..< n_keep:
          d += result.u_scores[u_off + r].float64 * result.site_w[w_off + r].float64
        result.sample_p[p_row + s] =
          clamp(result.site_p[s].float64 + d, 0.0, 1.0).float32

proc pc_site_het(m: RobustModel, site, first, second: int): float64 {.inline.} =
  ## Exact PC-adjusted expected heterozygosity contribution at one site,
  ## clamping individual expected allele frequencies to [0, 1] so heterozygosity
  ## is always nonnegative.
  let
    k = m.n_pcs
    p0 = m.site_p[site].float64
    w_off = site * k
    ua_off = first * k
    ub_off = second * k
  var da = 0.0
  var db = 0.0
  for r in 0 ..< k:
    let w = m.site_w[w_off + r].float64
    da += m.u_scores[ua_off + r].float64 * w
    db += m.u_scores[ub_off + r].float64 * w
  let pa = clamp(p0 + da, 0.0, 1.0)
  let pb = clamp(p0 + db, 0.0, 1.0)
  pa * (1.0 - pb) + pb * (1.0 - pa)

proc joint_expected_het*(m: RobustModel, first_gt, second_gt: robust_genotype_view,
    n_joint, first, second: int): float64 {.inline.} =
  ## Exact expected heterozygosity H0 over jointly called autosomal sites,
  ## using per-site clamped PC-adjusted allele frequencies when n_pcs > 0.
  let site_count = m.site_2pq.len
  if site_count == 0 or n_joint <= 0:
    return 0.0
  let n_words = first_gt.hom_ref.len
  if m.n_pcs == 0:
    if n_joint >= site_count:
      return m.total_2pq
    if n_joint * 2 < site_count:
      var sum_called = 0.0
      for w in 0 ..< n_words:
        let
          first_known = first_gt.hom_ref.words[w] or first_gt.het.words[w] or first_gt.hom_alt.words[w]
          second_known = second_gt.hom_ref.words[w] or second_gt.het.words[w] or second_gt.hom_alt.words[w]
          site_base = w shl 6
          valid_mask = word_valid_mask(w, site_count)
        var joint = first_known and second_known and valid_mask
        while joint != 0'u64:
          let bit = countTrailingZeroBits(joint)
          sum_called += m.site_2pq[site_base + bit]
          joint = joint and (joint - 1'u64)
      return sum_called
    else:
      var sum_missing = 0.0
      for w in 0 ..< n_words:
        let
          first_known = first_gt.hom_ref.words[w] or first_gt.het.words[w] or first_gt.hom_alt.words[w]
          second_known = second_gt.hom_ref.words[w] or second_gt.het.words[w] or second_gt.hom_alt.words[w]
          site_base = w shl 6
          valid_mask = word_valid_mask(w, site_count)
        var missing = (not (first_known and second_known)) and valid_mask
        while missing != 0'u64:
          let bit = countTrailingZeroBits(missing)
          sum_missing += m.site_2pq[site_base + bit]
          missing = missing and (missing - 1'u64)
      return max(0.0, m.total_2pq - sum_missing)

  # When n_pcs > 0, sum clamped per-site heterozygosity over jointly called
  # sites so out-of-range linear PC extrapolations are never negative.
  var sum_called = 0.0
  if m.sample_p.len >= (max(first, second) + 1) * site_count:
    let
      pa_ptr = cast[ptr UncheckedArray[float32]](unsafeAddr m.sample_p[first * site_count])
      pb_ptr = cast[ptr UncheckedArray[float32]](unsafeAddr m.sample_p[second * site_count])
    if n_joint >= site_count:
      var sum_f32 = 0.0'f32
      for s in 0 ..< site_count:
        let pa = pa_ptr[s]
        let pb = pb_ptr[s]
        sum_f32 += pa + pb - 2.0'f32 * pa * pb
      return sum_f32.float64
    for w in 0 ..< n_words:
      let
        first_known = first_gt.hom_ref.words[w] or first_gt.het.words[w] or first_gt.hom_alt.words[w]
        second_known = second_gt.hom_ref.words[w] or second_gt.het.words[w] or second_gt.hom_alt.words[w]
        site_base = w shl 6
        valid_mask = word_valid_mask(w, site_count)
      var joint = first_known and second_known and valid_mask
      if joint == valid_mask:
        let site_end = min(site_base + 64, site_count)
        var block_sum = 0.0'f32
        for s in site_base ..< site_end:
          let pa = pa_ptr[s]
          let pb = pb_ptr[s]
          block_sum += pa + pb - 2.0'f32 * pa * pb
        sum_called += block_sum.float64
      else:
        while joint != 0'u64:
          let bit = countTrailingZeroBits(joint)
          let s = site_base + bit
          let pa = pa_ptr[s].float64
          let pb = pb_ptr[s].float64
          sum_called += pa + pb - 2.0 * pa * pb
          joint = joint and (joint - 1'u64)
    return sum_called

  for w in 0 ..< n_words:
    let
      first_known = first_gt.hom_ref.words[w] or first_gt.het.words[w] or first_gt.hom_alt.words[w]
      second_known = second_gt.hom_ref.words[w] or second_gt.het.words[w] or second_gt.hom_alt.words[w]
      site_base = w shl 6
      valid_mask = word_valid_mask(w, site_count)
    var joint = first_known and second_known and valid_mask
    while joint != 0'u64:
      let bit = countTrailingZeroBits(joint)
      sum_called += m.pc_site_het(site_base + bit, first, second)
      joint = joint and (joint - 1'u64)
  sum_called

proc calibrate_h0_scale(m: var RobustModel, views: openArray[robust_genotype_view],
    unrelated: openArray[int]) =
  ## Calibrate H0 scale on homogeneous cohorts (n_pcs == 0) using the median
  ## pairwise ratio (n + ibs0 - ibs2 + shared_hets) / (2 * H0) over the
  ## mutually unrelated subset. In expectation this ratio equals H_true / H0
  ## regardless of individual inbreeding F or symmetric allelic dropout, and
  ## avoids finite-sample plug-in variance bias on small cohorts.
  let site_count = m.site_count
  if m.n_pcs != 0 or site_count == 0 or m.base_pq <= 0.0 or
      unrelated.len < robust_unrelated_min_for_calibrate:
    return
  let cal_n = min(unrelated.len, robust_calibrate_max_samples)
  var chosen = newSeq[int](cal_n)
  if cal_n == unrelated.len:
    for i in 0 ..< cal_n: chosen[i] = unrelated[i]
  else:
    for i in 0 ..< cal_n:
      chosen[i] = unrelated[(i * (unrelated.len - 1)) div (cal_n - 1)]

  let min_joint = min(100, max(1, site_count div 2))
  let cap = (cal_n * (cal_n - 1)) div 2
  var ratios = newSeqOfCap[float64](cap)
  var h0_vals = newSeqOfCap[float64](cap)
  # Deterministically partition sites into two independent random halves via
  # splitmix64 bitmasks. Unlike index-parity or sample-count heuristics, a
  # random per-site bit partition is invariant to any pattern of missing,
  # singleton, monomorphic, or block-structured sites.
  let n_words = views[chosen[0]].hom_ref.len
  var half_a_mask = newSeq[uint64](n_words)
  var half_b_mask = newSeq[uint64](n_words)
  var total_2pq_e = 0.0
  var total_2pq_o = 0.0
  var mask_state = 0x243f6a8885a308d3'u64
  for w in 0 ..< n_words:
    let
      site_base = w shl 6
      valid_mask = word_valid_mask(w, site_count)
      ma = next_splitmix64_local(mask_state) and valid_mask
      mb = (not ma) and valid_mask
    half_a_mask[w] = ma
    half_b_mask[w] = mb
    var bits = ma
    while bits != 0'u64:
      let bit = countTrailingZeroBits(bits)
      total_2pq_e += m.site_2pq[site_base + bit]
      bits = bits and (bits - 1'u64)
    bits = mb
    while bits != 0'u64:
      let bit = countTrailingZeroBits(bits)
      total_2pq_o += m.site_2pq[site_base + bit]
      bits = bits and (bits - 1'u64)
  var split_pairs = newSeqOfCap[tuple[ia, ib: int, re, ro: float64]](cap)
  var row_sum_e = newSeq[float64](cal_n)
  var row_sum_o = newSeq[float64](cal_n)
  var row_cnt = newSeq[int](cal_n)
  for ia in 0 ..< cal_n:
    let a = chosen[ia]
    let va = views[a]
    for ib in ia + 1 ..< cal_n:
      let b = chosen[ib]
      let vb = views[b]
      var n_e = 0
      var n_o = 0
      var ibs0_e = 0
      var ibs0_o = 0
      var ibs2_e = 0
      var ibs2_o = 0
      var sh_e = 0
      var sh_o = 0
      for w in 0 ..< n_words:
        let
          valid_mask = word_valid_mask(w, site_count)
          a0 = va.hom_ref.words[w] and valid_mask
          a1 = va.het.words[w] and valid_mask
          a2 = va.hom_alt.words[w] and valid_mask
          b0 = vb.hom_ref.words[w] and valid_mask
          b1 = vb.het.words[w] and valid_mask
          b2 = vb.hom_alt.words[w] and valid_mask
          joint = (a0 or a1 or a2) and (b0 or b1 or b2)
          sh_w = a1 and b1
          ibs0_w = (a0 and b2) or (a2 and b0)
          ibs2_w = (a0 and b0) or sh_w or (a2 and b2)
          ma = half_a_mask[w]
          mb = half_b_mask[w]
        n_e += countSetBits(joint and ma)
        n_o += countSetBits(joint and mb)
        sh_e += countSetBits(sh_w and ma)
        sh_o += countSetBits(sh_w and mb)
        ibs0_e += countSetBits(ibs0_w and ma)
        ibs0_o += countSetBits(ibs0_w and mb)
        ibs2_e += countSetBits(ibs2_w and ma)
        ibs2_o += countSetBits(ibs2_w and mb)
      let n_joint = n_e + n_o
      if n_joint < min_joint: continue
      var h0_e = total_2pq_e
      var h0_o = total_2pq_o
      if n_joint < site_count:
        if n_joint * 2 < site_count:
          h0_e = 0.0
          h0_o = 0.0
          for w in 0 ..< n_words:
            let
              site_base = w shl 6
              ak = va.hom_ref.words[w] or va.het.words[w] or va.hom_alt.words[w]
              bk = vb.hom_ref.words[w] or vb.het.words[w] or vb.hom_alt.words[w]
              jk = ak and bk
            var jma = jk and half_a_mask[w]
            while jma != 0'u64:
              let bit = countTrailingZeroBits(jma)
              h0_e += m.site_2pq[site_base + bit]
              jma = jma and (jma - 1'u64)
            var jmb = jk and half_b_mask[w]
            while jmb != 0'u64:
              let bit = countTrailingZeroBits(jmb)
              h0_o += m.site_2pq[site_base + bit]
              jmb = jmb and (jmb - 1'u64)
        else:
          var miss_e = 0.0
          var miss_o = 0.0
          for w in 0 ..< n_words:
            let
              site_base = w shl 6
              ak = va.hom_ref.words[w] or va.het.words[w] or va.hom_alt.words[w]
              bk = vb.hom_ref.words[w] or vb.het.words[w] or vb.hom_alt.words[w]
              missing = not (ak and bk)
            var mma = missing and half_a_mask[w]
            while mma != 0'u64:
              let bit = countTrailingZeroBits(mma)
              miss_e += m.site_2pq[site_base + bit]
              mma = mma and (mma - 1'u64)
            var mmb = missing and half_b_mask[w]
            while mmb != 0'u64:
              let bit = countTrailingZeroBits(mmb)
              miss_o += m.site_2pq[site_base + bit]
              mmb = mmb and (mmb - 1'u64)
          h0_e = max(0.0, total_2pq_e - miss_e)
          h0_o = max(0.0, total_2pq_o - miss_o)
      if h0_e < 10.0 or h0_o < 10.0: continue
      let h0 = h0_e + h0_o
      let num_e = (n_e + ibs0_e - ibs2_e + sh_e).float64
      let num_o = (n_o + ibs0_o - ibs2_o + sh_o).float64
      ratios.add((num_e + num_o) / (2.0 * h0))
      h0_vals.add(h0)
      let re = num_e / (2.0 * h0_e)
      let ro = num_o / (2.0 * h0_o)
      split_pairs.add((ia, ib, re, ro))
      row_sum_e[ia] += re; row_sum_e[ib] += re
      row_sum_o[ia] += ro; row_sum_o[ib] += ro
      row_cnt[ia].inc; row_cnt[ib].inc

  if ratios.len < 45:
    return
  ratios.sort
  h0_vals.sort
  let
    nr = ratios.len
    mid = nr div 2
    med = if (nr and 1) == 1: ratios[mid]
          else: 0.5 * (ratios[mid - 1] + ratios[mid])
  if med <= 1e-6:
    return
  # Split-half reproducibility check: double-center split-half pairwise ratios
  # (removing sample-level additive noise) and estimate both split-half
  # correlation dc_r and noise-cancelled reproducible structural SD
  # sigma_struct = sqrt(cov(de, do)). Reject whenever reproducible structure
  # is both statistically significant (dc_r > r_limit) and practically large
  # enough to bias relatedness (sigma_struct / med > 0.020), so subtle within-
  # ancestry diversity on large panels (e.g. CEPH ~0.005) still calibrates.
  var row_mean_e = newSeq[float64](cal_n)
  var row_mean_o = newSeq[float64](cal_n)
  var sum_e = 0.0
  var sum_o = 0.0
  var active = 0
  for i in 0 ..< cal_n:
    if row_cnt[i] > 0:
      row_mean_e[i] = row_sum_e[i] / row_cnt[i].float64
      row_mean_o[i] = row_sum_o[i] / row_cnt[i].float64
      sum_e += row_mean_e[i]
      sum_o += row_mean_o[i]
      active.inc
  if active < 4:
    return
  let mean_e = sum_e / active.float64
  let mean_o = sum_o / active.float64
  var sxx = 0.0
  var syy = 0.0
  var sxy = 0.0
  for sp in split_pairs:
    let de = sp.re - row_mean_e[sp.ia] - row_mean_e[sp.ib] + mean_e
    let do_v = sp.ro - row_mean_o[sp.ia] - row_mean_o[sp.ib] + mean_o
    sxx += de * de
    syy += do_v * do_v
    sxy += de * do_v
  if sxx <= 1e-18 or syy <= 1e-18:
    return
  if sxy > 0.0:
    let dc_r = sxy / sqrt(sxx * syy)
    let sigma_struct = sqrt(sxy / split_pairs.len.float64)
    let dof = max(1, split_pairs.len - active)
    let r_limit = max(0.25, 3.5 / sqrt(dof.float64))
    if dc_r > r_limit and sigma_struct / med > 0.020:
      return

  # Also guard overall dispersion against expected binomial sampling SE ~ 1/sqrt(H_eff).
  let
    p05 = ratios[((nr - 1) * 5) div 100]
    p25 = ratios[(nr - 1) div 4]
    p75 = ratios[((nr - 1) * 3) div 4]
    p95 = ratios[((nr - 1) * 95) div 100]
    p25_h0 = h0_vals[(nr - 1) div 4]
    h_eff = max(1.0, med * p25_h0)
    se_null = 1.0 / sqrt(h_eff)
    iqr_limit = max(0.05, 1.8 * se_null)
    spread_limit = max(0.10, 4.0 * se_null)
  if (p75 - p25) / med > iqr_limit or (p95 - p05) / med > spread_limit:
    return
  let alpha = clamp(med, 0.5, 1.5)
  var total = 0.0
  for s in 0 ..< m.site_2pq.len:
    m.site_2pq[s] *= alpha
    total += m.site_2pq[s]
  m.total_2pq = total
  m.base_pq = 0.5 * total
  m.h0_scale = alpha

proc robust_relatedness_and_h0*(m: RobustModel, first_gt, second_gt: robust_genotype_view,
    n, ibs0, ibs2, shared_hets: uint16, first, second: int): tuple[rel: float64, h0: float64] {.inline.} =
  if m.site_count == 0 or m.base_pq <= 0.0 or n == 0'u16:
    return (NaN, 0.0)
  let h0 = m.joint_expected_het(first_gt, second_gt, n.int, first, second)
  if h0 <= 1e-6:
    return (NaN, h0)
  # Use n + ibs0 - ibs2 + shared_hets (algebraically equal to
  # het_ab - shared_hets + 2*ibs0) in widened int arithmetic to avoid the
  # historical uint16 clamp on het_ab.
  let numerator = n.int + ibs0.int - ibs2.int + shared_hets.int
  (2.0 - numerator.float64 / h0, h0)

proc robust_relatedness*(m: RobustModel, first_gt, second_gt: robust_genotype_view,
    n, ibs0, ibs2, shared_hets: uint16, first, second: int): float64 {.inline.} =
  m.robust_relatedness_and_h0(first_gt, second_gt, n, ibs0, ibs2, shared_hets,
    first, second).rel
