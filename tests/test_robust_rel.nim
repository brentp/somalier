import math
import unittest

import somalierpkg/bitset
import somalierpkg/robust_rel

proc make_genotypes(calls: openArray[int8]): genotypes =
  result.hom_ref = create_bitset(calls.len)
  result.het = create_bitset(calls.len)
  result.hom_alt = create_bitset(calls.len)
  for site, genotype in calls:
    case genotype
    of 0: result.hom_ref.set(site)
    of 1: result.het.set(site)
    of 2: result.hom_alt.set(site)
    else: discard

proc ibs_and_robust(m: RobustModel, a, b: genotypes, i = 0, j = 1): tuple[king, robust: float64] =
  let ir = a.IBS(b)
  let king = 2.0 * (ir.shared_hets.float64 - 2.0 * ir.IBS0.float64) /
    max(1, min(uint16.high.int32, ir.het_ab)).float64
  let rob = m.robust_relatedness(a.to_robust_view, b.to_robust_view,
    ir.N.uint16, ir.IBS0.uint16, ir.IBS2.uint16, ir.shared_hets.uint16, i, j)
  (king, rob)

suite "robust relatedness":
  test "cancels inbreeding and symmetric het dropout":
    let
      clean = make_genotypes([0'i8, 1, 1, 2])
      degraded = make_genotypes([0'i8, 1, 0, 2])
      model = init_robust_model([0.5'f32, 0.5'f32, 0.5'f32, 0.5'f32])
      res = ibs_and_robust(model, clean, degraded)
    check abs(res.king - (2.0 / 3.0)) < 1e-6
    check abs(res.robust - 1.0) < 1e-6

    let
      inb_a = make_genotypes([0'i8, 0, 2, 2])
      inb_b = make_genotypes([0'i8, 2, 0, 2])
      u_res = ibs_and_robust(model, inb_a, inb_b)
    check abs(u_res.robust - 0.0) < 1e-6

    var sym_a, sym_b: seq[int8]
    let counts_a = [0'i8, 0, 0, 1, 1, 2, 2, 2]
    for ga in counts_a:
      for gb in counts_a:
        sym_a.add(ga)
        sym_b.add(gb)
    var afs64 = newSeq[float32](64)
    for af in afs64.mitems: af = 0.5'f32
    let
      sa = make_genotypes(sym_a)
      sb = make_genotypes(sym_b)
      sym_res = ibs_and_robust(init_robust_model(afs64), sa, sb)
    check sym_res.king < -0.5
    check abs(sym_res.robust - 0.0) < 1e-6

  test "computes H0 over jointly called sites only":
    var ca, cb: seq[int8]
    var afs: seq[float32]
    let g_probs = [(0'i8, 81), (1'i8, 18), (2'i8, 1)]
    for (ga, na) in g_probs:
      for (gb, nb) in g_probs:
        for _ in 0 ..< na * nb:
          ca.add(ga)
          cb.add(gb)
          afs.add(0.1'f32)
    for _ in 0 ..< 10_000:
      ca.add(-1'i8)
      cb.add(-1'i8)
      afs.add(0.5'f32)
    let
      sa = make_genotypes(ca)
      sb = make_genotypes(cb)
      res = ibs_and_robust(init_robust_model(afs), sa, sb)
    check abs(res.king) < 1e-6
    check abs(res.robust) < 1e-6

  test "avoids uint16 het_ab clamp":
    const n_sites = 40_000
    var calls = newSeq[int8](n_sites)
    var afs = newSeq[float32](n_sites)
    for i in 0 ..< n_sites:
      calls[i] = 1'i8
      afs[i] = 0.5'f32
    let
      val = make_genotypes(calls)
      ir = val.IBS(val)
      res = ibs_and_robust(init_robust_model(afs), val, val)
    check min(uint16.high.int32, ir.het_ab).uint16 == uint16.high
    check abs(res.robust - 0.0) < 1e-6

  test "documents reference-biased dropout and AF mismatch bias":
    var rb_a, rb_b: seq[int8]
    let vals = [0'i8, 0, 0, 2]
    for ga in vals:
      for gb in vals:
        rb_a.add(ga)
        rb_b.add(gb)
    var afs16 = newSeq[float32](16)
    for af in afs16.mitems: af = 0.5'f32
    let
      sa = make_genotypes(rb_a)
      sb = make_genotypes(rb_b)
      rb_res = ibs_and_robust(init_robust_model(afs16), sa, sb)
    check abs(rb_res.robust - 0.5) < 1e-6

    var ma, mb: seq[int8]
    var afs_wrong: seq[float32]
    let p20 = [(0'i8, 64), (1'i8, 32), (2'i8, 4)]
    for (ga, na) in p20:
      for (gb, nb) in p20:
        for _ in 0 ..< na * nb:
          ma.add(ga)
          mb.add(gb)
          afs_wrong.add(0.5'f32)
    let
      sma = make_genotypes(ma)
      smb = make_genotypes(mb)
      m_res = ibs_and_robust(init_robust_model(afs_wrong), sma, smb)
    check abs(m_res.king) < 1e-6
    check abs(m_res.robust - 0.72) < 1e-5

  test "PC-adjusted H0 accounts for jointly called sites and clamps to [0, 1]":
    var ca, cb: seq[int8]
    var afs = newSeq[float32](20_000)
    var site_w = newSeq[float32](20_000)
    let p10 = [(0'i8, 81), (1'i8, 18), (2'i8, 1)]
    for (ga, na) in p10:
      for (gb, nb) in p10:
        for _ in 0 ..< na * nb:
          ca.add(ga)
          cb.add(gb)
    for s in 0 ..< 10_000:
      afs[s] = 0.5'f32
      site_w[s] = 0.4'f32
    for s in 10_000 ..< 20_000:
      ca.add(-1'i8)
      cb.add(-1'i8)
      afs[s] = 0.5'f32
      site_w[s] = 0.0'f32
    var model = init_robust_model(afs)
    model.n_pcs = 1
    model.site_w = site_w
    model.u_scores = @[-1.0'f32, -1.0'f32]
    let
      sa = make_genotypes(ca)
      sb = make_genotypes(cb)
      res = ibs_and_robust(model, sa, sb)
    check abs(res.king) < 1e-6
    check abs(res.robust) < 1e-5

    var clamp_model = init_robust_model([0.5'f32, 0.5'f32, 0.5'f32, 0.5'f32])
    clamp_model.n_pcs = 1
    clamp_model.site_w = @[0.4'f32, 0.4'f32, 0.0'f32, 0.0'f32]
    clamp_model.u_scores = @[-5.0'f32, -5.0'f32]
    let
      ca4 = make_genotypes([0'i8, 0, 0, 2])
      cb4 = make_genotypes([0'i8, 0, 2, 0])
      h0 = clamp_model.joint_expected_het(ca4.to_robust_view, cb4.to_robust_view, 4, 0, 1)
    check abs(h0 - 1.0) < 1e-6

  test "select_unrelated_subset excludes blank and low-call-rate samples":
    var blank_calls = newSeq[int8](200)
    var valid_calls_a = newSeq[int8](200)
    var valid_calls_b = newSeq[int8](200)
    for i in 0 ..< 200:
      blank_calls[i] = -1'i8
      valid_calls_a[i] = (i mod 3).int8
      valid_calls_b[i] = ((i + 1) mod 3).int8
    let
      s_blank = make_genotypes(blank_calls)
      s_a = make_genotypes(valid_calls_a)
      s_b = make_genotypes(valid_calls_b)
      views = @[s_blank.to_robust_view, s_a.to_robust_view, s_b.to_robust_view]
      names = @["BLANK", "SAMP_A", "SAMP_B"]
      unrel = select_unrelated_subset(views, names, 200)
    check 0 notin unrel
    check 1 in unrel
    check 2 in unrel

  test "monomorphic jointly called sites return NaN even with adaptive AF or missing polymorphic sites":
    var ca = newSeq[int8](2000)
    var cb = newSeq[int8](2000)
    var afs = newSeq[float32](2000)
    for s in 0 ..< 1000:
      ca[s] = 0'i8
      cb[s] = 0'i8
      afs[s] = 0.0'f32
    for s in 1000 ..< 2000:
      ca[s] = -1'i8
      cb[s] = -1'i8
      afs[s] = 0.2'f32
    let
      sa = make_genotypes(ca)
      sb = make_genotypes(cb)
      res = ibs_and_robust(init_robust_model(afs), sa, sb)
    check res.robust.classify == fcNan

    var cohort = newSeq[genotypes](120)
    var views = newSeq[robust_genotype_view](120)
    var names = newSeq[string](120)
    var panel_afs = newSeq[float32](2510)
    for s in 0 ..< 10: panel_afs[s] = 0.0'f32
    for s in 10 ..< 2510: panel_afs[s] = 0.5'f32
    var state = 99'u64
    for i in 0 ..< 120:
      var g = newSeq[int8](2510)
      for s in 0 ..< 10: g[s] = 0'i8
      for s in 10 ..< 2510:
        state = state * 6364136223846793005'u64 + 1442695040888963407'u64
        let a = int((state shr 33) and 1'u64)
        let b = int((state shr 34) and 1'u64)
        g[s] = (a + b).int8
      cohort[i] = make_genotypes(g)
      views[i] = cohort[i].to_robust_view
      names[i] = "S" & $i
    let fit = fit_robust_model(views, names, panel_afs, use_adaptive_af = true, max_pcs = 0)
    check fit.used_adaptive_af
    for s in 0 ..< 10:
      check fit.site_p[s] == 0.0'f32
      check fit.site_2pq[s] == 0.0

  test "select_unrelated_subset handles partial-panel cohorts (exome/RNA-seq < 50% coverage)":
    # 120 samples calling only 35% of a 8000-site panel, plus 1 blank and 1 degraded (400 sites) sample.
    let n_sites = 8000
    let n_called = 2800
    var cohort = newSeq[genotypes](122)
    var views = newSeq[robust_genotype_view](122)
    var names = newSeq[string](122)
    var panel_afs = newSeq[float32](n_sites)
    for s in 0 ..< n_sites: panel_afs[s] = 0.5'f32

    var state = 314159'u64
    for i in 0 ..< 120:
      var g = newSeq[int8](n_sites)
      for s in 0 ..< n_sites: g[s] = -1'i8
      for s in 0 ..< n_called:
        state = state * 6364136223846793005'u64 + 1442695040888963407'u64
        let a = int((state shr 33) and 1'u64)
        let b = int((state shr 34) and 1'u64)
        g[s] = (a + b).int8
      cohort[i] = make_genotypes(g)
      views[i] = cohort[i].to_robust_view
      names[i] = "EXOME_" & $i

    var blank = newSeq[int8](n_sites)
    var low_cov = newSeq[int8](n_sites)
    for s in 0 ..< n_sites:
      blank[s] = -1'i8
      low_cov[s] = -1'i8
    for s in 0 ..< 400:
      state = state * 6364136223846793005'u64 + 1442695040888963407'u64
      low_cov[s] = int8(int((state shr 33) and 1'u64) + int((state shr 34) and 1'u64))
    cohort[120] = make_genotypes(blank)
    views[120] = cohort[120].to_robust_view
    names[120] = "BLANK"
    cohort[121] = make_genotypes(low_cov)
    views[121] = cohort[121].to_robust_view
    names[121] = "LOWCOV"

    let unrel = select_unrelated_subset(views, names, n_sites)
    check unrel.len >= 100
    check 120 notin unrel
    check 121 notin unrel
    let fit = fit_robust_model(views, names, panel_afs, use_adaptive_af = true, max_pcs = 0)
    check fit.used_adaptive_af

  test "pairwise H0 calibration removes panel-AF mismatch bias on small inbred cohorts":
    # 30 unrelated inbred samples (F=0.25) + 1 child of sample 0 and sample 1.
    # Panel says AF=0.50 (2pq=0.50), true cohort AF=0.20 (2pq=0.32, ratio=0.64).
    let n_sites = 4000
    let p_true = 0.20
    let f_inbred = 0.25
    let p_hom_alt = p_true * p_true + f_inbred * p_true * (1.0 - p_true)
    let p_het = 2.0 * p_true * (1.0 - p_true) * (1.0 - f_inbred)
    var panel_afs = newSeq[float32](n_sites)
    for s in 0 ..< n_sites: panel_afs[s] = 0.5'f32

    var state = 271828'u64
    proc next_u01(st: var uint64): float64 =
      st = st * 6364136223846793005'u64 + 1442695040888963407'u64
      float64(st shr 11) * (1.0 / float64(1'u64 shl 53))

    var raw_g = newSeq[seq[int8]](31)
    for i in 0 ..< 30:
      raw_g[i] = newSeq[int8](n_sites)
      for s in 0 ..< n_sites:
        let u = next_u01(state)
        if u < p_hom_alt: raw_g[i][s] = 2'i8
        elif u < p_hom_alt + p_het: raw_g[i][s] = 1'i8
        else: raw_g[i][s] = 0'i8
    # Sample 30 is child of sample 0 and sample 1
    raw_g[30] = newSeq[int8](n_sites)
    for s in 0 ..< n_sites:
      let g0 = raw_g[0][s]
      let g1 = raw_g[1][s]
      let a0 = if g0 == 0: 0 elif g0 == 2: 1 else: (if next_u01(state) < 0.5: 1 else: 0)
      let a1 = if g1 == 0: 0 elif g1 == 2: 1 else: (if next_u01(state) < 0.5: 1 else: 0)
      raw_g[30][s] = (a0 + a1).int8

    var cohort = newSeq[genotypes](31)
    var views = newSeq[robust_genotype_view](31)
    var names = newSeq[string](31)
    for i in 0 ..< 31:
      cohort[i] = make_genotypes(raw_g[i])
      views[i] = cohort[i].to_robust_view
      names[i] = "INBRED_" & $i

    let fit = fit_robust_model(views, names, panel_afs, use_adaptive_af = true, max_pcs = 8)
    check not fit.used_adaptive_af
    check fit.n_pcs == 0
    check abs(fit.h0_scale - 0.64) < 0.04

    let unrel_res = ibs_and_robust(fit, cohort[2], cohort[3], 2, 3)
    let po_res = ibs_and_robust(fit, cohort[0], cohort[30], 0, 30)
    # Theoretical kinship for an inbred parent (F_p) and child is 2*phi = 0.5*(1 + F_p) = 0.625.
    check abs(unrel_res.robust) < 0.06
    check abs(po_res.robust - 0.5 * (1.0 + f_inbred)) < 0.06

  test "pairwise H0 calibration skips structured multi-ancestry cohorts below PCA threshold":
    # Two populations with AFs 0.3 and 0.7 (5+5 = 10 unrelated samples, 5,000 sites).
    # Cross-population pairs dominate the median; calibration must be skipped so
    # within-population unrelated pairs are not inflated toward first-degree values.
    let n_sites = 5000
    var panel_afs = newSeq[float32](n_sites)
    for s in 0 ..< n_sites: panel_afs[s] = 0.5'f32

    var state = 987654'u64
    proc next_u01(st: var uint64): float64 =
      st = st * 6364136223846793005'u64 + 1442695040888963407'u64
      float64(st shr 11) * (1.0 / float64(1'u64 shl 53))

    var cohort = newSeq[genotypes](10)
    var views = newSeq[robust_genotype_view](10)
    var names = newSeq[string](10)
    for i in 0 ..< 10:
      let p = if i < 5: 0.3 else: 0.7
      var g = newSeq[int8](n_sites)
      for s in 0 ..< n_sites:
        let a = if next_u01(state) < p: 1 else: 0
        let b = if next_u01(state) < p: 1 else: 0
        g[s] = (a + b).int8
      cohort[i] = make_genotypes(g)
      views[i] = cohort[i].to_robust_view
      names[i] = "POP_" & $i

    let fit = fit_robust_model(views, names, panel_afs, use_adaptive_af = true, max_pcs = 8)
    check fit.n_pcs == 0
    check fit.h0_scale == 1.0
    # Uncalibrated within-pop pair (2pq_true=0.42 vs panel 0.50 -> ~0.32, NOT 0.56;
    # and if panel matches pop AF=0.3/0.7 -> ~0.00). Also test panel AF=0.3/0.7 match:
    let within_panel50 = ibs_and_robust(fit, cohort[0], cohort[1], 0, 1)
    check within_panel50.robust < 0.38

    # Also test exact reviewer scenario: panel AF matches within-pop heterozygosity
    # (0.3 -> 2pq=0.42) so uncalibrated within-pop robust ~ 0.00 while cross-pop ratio > 1.
    var matched_afs = newSeq[float32](n_sites)
    for s in 0 ..< n_sites: matched_afs[s] = 0.3'f32
    let fit2 = fit_robust_model(views, names, matched_afs, use_adaptive_af = true, max_pcs = 8)
    check fit2.h0_scale == 1.0
    let within_matched = ibs_and_robust(fit2, cohort[0], cohort[1], 0, 1)
    check abs(within_matched.robust) < 0.06

  test "pairwise H0 calibration still runs on low-site-count homogeneous inbred cohorts":
    # Reproduces 30 unrelated individuals with F=0.25, panel AF=0.5 across 10 seeds
    # at 500 sites (true AF=0.3 -> ratio 0.84) and 1,000 sites (true AF=0.2 -> ratio 0.64).
    proc next_u01(st: var uint64): float64 =
      st = st * 6364136223846793005'u64 + 1442695040888963407'u64
      float64(st shr 11) * (1.0 / float64(1'u64 shl 53))

    for cfg in [(500, 0.30, 0.84), (1000, 0.20, 0.64)]:
      let (n_sites, p_true, expected_scale) = cfg
      let f_inbred = 0.25
      let p_hom_alt = p_true * p_true + f_inbred * p_true * (1.0 - p_true)
      let p_het = 2.0 * p_true * (1.0 - p_true) * (1.0 - f_inbred)
      var panel_afs = newSeq[float32](n_sites)
      for s in 0 ..< n_sites: panel_afs[s] = 0.5'f32
      for seed in 0 ..< 10:
        var state = uint64(10007 * (seed + 1) + n_sites)
        var cohort = newSeq[genotypes](30)
        var views = newSeq[robust_genotype_view](30)
        var names = newSeq[string](30)
        for i in 0 ..< 30:
          var g = newSeq[int8](n_sites)
          for s in 0 ..< n_sites:
            let u = next_u01(state)
            if u < p_hom_alt: g[s] = 2'i8
            elif u < p_hom_alt + p_het: g[s] = 1'i8
            else: g[s] = 0'i8
          cohort[i] = make_genotypes(g)
          views[i] = cohort[i].to_robust_view
          names[i] = "LOWSITE_" & $i
        let fit = fit_robust_model(views, names, panel_afs, use_adaptive_af = true, max_pcs = 8)
        check abs(fit.h0_scale - expected_scale) < 0.08

  test "split-half guard rejects moderately structured low-site cohorts":
    # Reproduces 30 unrelated individuals split 15/15 between two populations
    # with panel AF matching within-pop heterozygosity across 10 seeds:
    # 500 sites (0.375/0.625) and 1,000 sites (0.40/0.60).
    proc next_u01(st: var uint64): float64 =
      st = st * 6364136223846793005'u64 + 1442695040888963407'u64
      float64(st shr 11) * (1.0 / float64(1'u64 shl 53))

    for cfg in [(500, 0.375, 0.625), (1000, 0.40, 0.60)]:
      let (n_sites, p_a, p_b) = cfg
      var panel_afs = newSeq[float32](n_sites)
      for s in 0 ..< n_sites: panel_afs[s] = p_a.float32
      for seed in 0 ..< 10:
        var state = uint64(31337 * (seed + 1) + n_sites)
        var cohort = newSeq[genotypes](30)
        var views = newSeq[robust_genotype_view](30)
        var names = newSeq[string](30)
        for i in 0 ..< 30:
          let p = if i < 15: p_a else: p_b
          var g = newSeq[int8](n_sites)
          for s in 0 ..< n_sites:
            let a = if next_u01(state) < p: 1 else: 0
            let b = if next_u01(state) < p: 1 else: 0
            g[s] = (a + b).int8
          cohort[i] = make_genotypes(g)
          views[i] = cohort[i].to_robust_view
          names[i] = "MODSTRUCT_" & $i
        let fit = fit_robust_model(views, names, panel_afs, use_adaptive_af = true, max_pcs = 8)
        check fit.h0_scale == 1.0

  test "split-half guard is invariant to interleaved missing and singleton-called sites":
    # Interleave a missing site or a singleton-called site after every called
    # site in the 1,000-site, 30-sample 0.40/0.60 structured cohort across 20 seeds.
    proc next_u01(st: var uint64): float64 =
      st = st * 6364136223846793005'u64 + 1442695040888963407'u64
      float64(st shr 11) * (1.0 / float64(1'u64 shl 53))

    let n_called = 1000
    let n_total = n_called * 2
    var panel_afs = newSeq[float32](n_total)
    for s in 0 ..< n_total: panel_afs[s] = 0.40'f32
    for add_singletons in [false, true]:
      for seed in 0 ..< 20:
        var state = uint64(54321 * (seed + 1) + (if add_singletons: 99 else: 0))
        var cohort = newSeq[genotypes](30)
        var views = newSeq[robust_genotype_view](30)
        var names = newSeq[string](30)
        for i in 0 ..< 30:
          let p = if i < 15: 0.40 else: 0.60
          var g = newSeq[int8](n_total)
          for s in 0 ..< n_total: g[s] = -1'i8
          for k in 0 ..< n_called:
            let a = if next_u01(state) < p: 1 else: 0
            let b = if next_u01(state) < p: 1 else: 0
            g[2 * k] = (a + b).int8
            if add_singletons and (k mod 30 == i):
              g[2 * k + 1] = 0'i8
          cohort[i] = make_genotypes(g)
          views[i] = cohort[i].to_robust_view
          names[i] = "INTER_" & $i
        let fit = fit_robust_model(views, names, panel_afs, use_adaptive_af = true, max_pcs = 8)
        check fit.h0_scale == 1.0

  test "calibration uses the exact same pair set as the split-half guard":
    # 12 fully covered samples from pop A (AF=0.3) and 18 partially covered samples
    # (100/200 sites) from pop B (AF=0.7) on a 200-site panel (panel AF=0.3).
    # Low-H0 cross-population pairs must not enter ratios without entering split_pairs.
    proc next_u01(st: var uint64): float64 =
      st = st * 6364136223846793005'u64 + 1442695040888963407'u64
      float64(st shr 11) * (1.0 / float64(1'u64 shl 53))

    let n_sites = 200
    var panel_afs = newSeq[float32](n_sites)
    for s in 0 ..< n_sites: panel_afs[s] = 0.30'f32
    for seed in 0 ..< 10:
      var state = uint64(80801 * (seed + 1))
      var cohort = newSeq[genotypes](30)
      var views = newSeq[robust_genotype_view](30)
      var names = newSeq[string](30)
      for i in 0 ..< 30:
        let is_pop_a = i < 12
        let p = if is_pop_a: 0.30 else: 0.70
        let called_end = if is_pop_a: n_sites else: 100
        var g = newSeq[int8](n_sites)
        for s in 0 ..< n_sites: g[s] = -1'i8
        for s in 0 ..< called_end:
          let a = if next_u01(state) < p: 1 else: 0
          let b = if next_u01(state) < p: 1 else: 0
          g[s] = (a + b).int8
        cohort[i] = make_genotypes(g)
        views[i] = cohort[i].to_robust_view
        names[i] = "MIX_" & $i
      let fit = fit_robust_model(views, names, panel_afs, use_adaptive_af = true, max_pcs = 8)
      check abs(fit.h0_scale - 1.0) < 0.08

  test "one contaminated sample does not evict clean samples from the unrelated subset":
    # Low-level contamination turns homozygous sites where the contaminant differs
    # into no-calls. That inflates KING against every clean sample, so the
    # result must not depend on where the contaminated sample sorts by name.
    proc next_u01(st: var uint64): float64 =
      st = st * 6364136223846793005'u64 + 1442695040888963407'u64
      float64(st shr 11) * (1.0 / float64(1'u64 shl 53))

    # Enough sites that no clean pair crosses the KING cutoff by chance.
    let n_sites = 10_000
    let p_true = 0.30
    var panel_afs = newSeq[float32](n_sites)
    for s in 0 ..< n_sites: panel_afs[s] = 0.5'f32
    for bad_name in ["A_CONTAM", "Z_CONTAM"]:
      var state = 424242'u64
      var raw_g = newSeq[seq[int8]](32) # 30 clean, 1 contaminated, 1 contaminant
      for i in 0 ..< 32:
        raw_g[i] = newSeq[int8](n_sites)
        for s in 0 ..< n_sites:
          let a = if next_u01(state) < p_true: 1 else: 0
          let b = if next_u01(state) < p_true: 1 else: 0
          raw_g[i][s] = (a + b).int8
      for s in 0 ..< n_sites:
        if raw_g[30][s] != 1 and raw_g[31][s] != raw_g[30][s]:
          raw_g[30][s] = -1'i8

      var cohort = newSeq[genotypes](31)
      var views = newSeq[robust_genotype_view](31)
      var names = newSeq[string](31)
      for i in 0 ..< 31:
        cohort[i] = make_genotypes(raw_g[i])
        views[i] = cohort[i].to_robust_view
        names[i] = if i == 30: bad_name else: "M_" & $i
      check ibs_and_robust(init_robust_model(panel_afs), cohort[0], cohort[30]).king > 0.08

      let unrel = select_unrelated_subset(views, names, n_sites)
      check unrel.len == 30
      check 30 notin unrel
      let fit = fit_robust_model(views, names, panel_afs)
      check abs(fit.h0_scale - 0.84) < 0.04
      check abs(ibs_and_robust(fit, cohort[0], cohort[1]).robust) < 0.08
