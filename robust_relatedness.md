# Robust Relatedness (`robust_relatedness`)

Starting in v0.3.8, `somalier relate` reports an additional `robust_relatedness` column in `pairs.tsv` and exposes **Robust relatedness** as an X/Y axis option in the interactive HTML relatedness plot. It estimates $2\phi$ (0 for unrelated, 0.25 for 2nd-degree, 0.5 for 1st-degree, 1.0 for identical/duplicate) while avoiding the main failure modes of KING-robust relatedness.

## Why KING `relatedness` can be biased

Somalier's standard KING-robust estimator normalizes by observed heterozygosity:

```text
KING = (shared_hets - 2 * IBS0) / (0.5 * (hets_a + hets_b))
```

Because observed heterozygosity sits in the denominator:
- **Inbreeding ($F > 0$) or symmetric allelic dropout** reduces observed hets and inflates relatedness.
- **Sample contamination** converts homozygotes into false heterozygotes, erasing `IBS0` and creating large clusters of false `KING > 0.2` pairs.
- **Population structure** causes excess `IBS0` between ancestries, pushing cross-ancestry unrelated pairs strongly negative.

## Estimator

Over the $n$ jointly called autosomal sites for a pair $(a, b)$, `robust_relatedness` computes:

```text
robust_relatedness = 2 - (n + IBS0 - IBS2 + shared_hets) / H0
```

At a single site with dosages $g_a, g_b \in \{0, 1, 2\}$, the per-site numerator contribution is:
- `0` for matching homozygotes `(0,0)` or `(2,2)`,
- `1` for any heterozygote pair `(0,1)`, `(1,0)`, `(1,2)`, `(2,1)`, or `(1,1)`,
- `2` for opposite homozygotes `(0,2)` or `(2,0)` (`IBS0`).

Equivalently, the per-site term equals $\frac{1}{2}[g_a(2 - g_b) + (2 - g_a)g_b]$, which is **linear** in each sample's dosage. Because individual inbreeding ($F > 0$) and allele-symmetric heterozygous dropout both preserve $\mathbb{E}[g] = 2p$, their bias cancels in expectation for unrelated pairs ($\mathbb{E}[\text{numerator}] = 2 H_0 \Rightarrow 0$), while identical pairs have `IBS0 = 0`, `IBS2 = n`, and `numerator = shared_hets ≈ H0` ($\Rightarrow 1$).

## How `H0` is estimated

`H0` is always summed strictly over the pair's **jointly called** autosomal sites so missingness correlated with allele frequency does not bias the score:

1. **Unrelated training subset**: `somalier` deterministically selects up to 512 mutually unrelated samples (`KING < 0.08`) in sample-name order, excluding blank/failed samples using a cohort-relative call-count floor (half the 75th-percentile called-site count among non-blank samples, so exome/RNA-seq/targeted cohorts covering `< 50%` of the sites VCF still qualify).
2. **Cohort-adaptive allele frequencies & ancestry PCs ($\ge 100$ unrelated samples)**:
   - Per-site allele frequencies are estimated from the unrelated subset with empirical-Bayes shrinkage toward the `--sites` panel AF (`prior = 10` samples), preserving exact monomorphic sites (`0` or `1`).
   - Randomized subspace iteration extracts up to 8 significant ancestry PCs ($\lambda > 4 \times \text{bulk mean}$). Each sample's PC scores are solved by ridge-regularized least squares over its **called sites only** so missing genotypes do not attenuate PC scores.
   - Clamped individual allele frequencies $p_{a,s}, p_{b,s} \in [0, 1]$ give per-site expected heterozygosity $H_{0,s}(a,b) = p_{a,s}(1 - p_{b,s}) + p_{b,s}(1 - p_{a,s})$, centering both same-ancestry and cross-ancestry unrelated pairs near `0`.
3. **Pairwise `H0` scale calibration (homogeneous cohorts with `n_pcs == 0` and $\ge 10$ unrelated samples)**:
   - When PCA does not retain any ancestry PCs (e.g. a single-ancestry cohort or `< 100` unrelated founders such as multi-generation pedigrees), `H0` is calibrated by the median pairwise ratio `(n + IBS0 - IBS2 + shared_hets) / (2 * H0)` across up to 60 unrelated samples (clamped to `[0.5, 1.5]`), guarded by both a double-centered random split-half correlation/amplitude check (requiring `H0 >= 10` per half across at least 45 pairs) and sampling-variance-scaled dispersion bounds so low-site-count homogeneous cohorts still calibrate while structured multi-ancestry cohorts below the 100-sample PCA threshold are rejected.
   - This removes global-panel AF mismatch (Wahlund effect) without finite-sample plug-in variance bias while preserving invariance to inbreeding and symmetric dropout.

## Usage, assumptions, and `NaN` cases

- Pass `--sites` with `INFO/AF`:
  ```sh
  somalier relate --sites sites.hg38.vcf.gz extracted/*.somalier
  ```
- In exhaustive mode, `robust_relatedness` is **reporting-only**: it does not alter pair selection, `groups.tsv` family joining, or pedigree inference. In sparse Q4/HNSW mode (when built with `-d:somalier_usearch`), it additionally guards two-hop anchor selection against contaminated hubs (`robust_relatedness > 0.05` when finite) and keeps retrieved candidates with `robust_relatedness > 0.10` and sufficient joint expected heterozygosity (`H0 >= 20`) in `pairs.tsv` and HTML (without changing `groups.tsv` or pedigree inference).
- **Reference-biased dropout** (where heterozygotes preferentially drop to `0/0` in both samples) shifts $\mathbb{E}[g]$ away from $2p$ and does not cancel.
- Returns **`NaN`** (and `null` in HTML JSON) when `--sites` is omitted, when `-u/--unknown` is enabled, or when a pair has no jointly called polymorphic sites ($H_0 \le 10^{-6}$).
