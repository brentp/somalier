#!/usr/bin/env bash

set -euo pipefail

workdir=$(mktemp -d "${TMPDIR:-/tmp}/somalier-usearch-test.XXXXXX")
trap 'rm -rf "$workdir"' EXIT

baseline=./src/somalier
usearch_binary="$workdir/somalier-usearch"
candidate_manifest="$workdir/q4-candidates.tsv"

if [[ ! -x "$baseline" ]]; then
  echo "baseline binary is missing; run tests/functional-tests.sh first" >&2
  exit 1
fi

nim c \
  -d:debug \
  -d:useSysAssert \
  -d:useGcAssert \
  -d:somalier_usearch \
  -d:somalier_q4_candidate_mode=q4-hnsw \
  -d:somalier_q4_threads=2 \
  "-d:somalier_q4_candidate_output=$candidate_manifest" \
  --lineDir:on \
  --debuginfo \
  --boundChecks:on \
  -x:on \
  "--nimcache:$workdir/nimcache" \
  "--out:$usearch_binary" \
  src/somalier

"$usearch_binary" extract \
  --sample-prefix Q4-A- \
  --sites tests/test_sites.vcf \
  --fasta tests/test.fa \
  --out-dir "$workdir/a" \
  tests/gt_only.vcf.gz

"$usearch_binary" extract \
  --sample-prefix Q4-B- \
  --sites tests/test_sites.vcf \
  --fasta tests/test.fa \
  --out-dir "$workdir/b" \
  tests/gt_only.vcf.gz

mapfile -t extracted < <(find "$workdir/a" "$workdir/b" -name '*.somalier' -type f | sort)
if [[ ${#extracted[@]} -ne 2 ]]; then
  echo "expected two extracted samples, found ${#extracted[@]}" >&2
  exit 1
fi

"$baseline" relate \
  --sites tests/test_sites.vcf \
  --output-prefix "$workdir/exhaustive" \
  "${extracted[@]}"

if ! "$usearch_binary" relate \
  --sites tests/test_sites.vcf \
  --output-prefix "$workdir/q4" \
  "${extracted[@]}" \
  2>"$workdir/q4.stderr"; then
  cat "$workdir/q4.stderr" >&2
  exit 1
fi
cat "$workdir/q4.stderr" >&2

grep -Fq "Q4 candidate mode is experimental" "$workdir/q4.stderr"
grep -Fq "mode=q4-hnsw" "$workdir/q4.stderr"
grep -Fq "Q4 queried with 2 thread(s)" "$workdir/q4.stderr"
grep -Fq "Q4 candidates reciprocal=" "$workdir/q4.stderr"

test "$(wc -l < "$candidate_manifest")" -eq 2
grep -Eq $'Q4-A-test_sample\tQ4-B-test_sample\t.*\tdirect$' "$candidate_manifest"

test "$(wc -l < "$workdir/q4.samples.tsv")" -eq 3
test "$(wc -l < "$workdir/q4.pairs.tsv")" -eq 2
diff -u "$workdir/exhaustive.pairs.tsv" "$workdir/q4.pairs.tsv"

# End-to-end regression test: two-population cohort with 1 ancestry PC,
# 50% random missingness, and a blank sample must:
#   1. exclude the blank sample from HNSW with a warning instead of crashing,
#   2. not attenuate PC scores or inflate robust_relatedness, and
#   3. produce identical robust_relatedness in exhaustive and Q4 modes.
python3 - "$baseline" "$usearch_binary" "$workdir/pc_miss" <<'PY'
import os, random, struct, subprocess, sys

exh_binary, q4_binary, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(outdir, exist_ok=True)
rng = random.Random(123)
n_info, n_uninf = 1500, 1500
n_sites = n_info + n_uninf

vcf_path = os.path.join(outdir, "sites.vcf")
with open(vcf_path, "w") as f:
    f.write("##fileformat=VCFv4.2\n")
    f.write("##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n")
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for s in range(n_sites):
        f.write(f"chr1\t{1000 + s * 100}\t.\tA\tG\t.\tPASS\tAF=0.5\n")

def write_som(path, name, g):
    nb = name.encode("ascii")
    with open(path, "wb") as f:
        f.write(struct.pack("<BB", 2, len(nb)))
        f.write(nb)
        f.write(struct.pack("<HHH", len(g), 0, 0))
        for val in g:
            if val == 0:
                f.write(struct.pack("<III", 30, 0, 0))
            elif val == 1:
                f.write(struct.pack("<III", 15, 15, 0))
            elif val == 2:
                f.write(struct.pack("<III", 0, 30, 0))
            else:
                f.write(struct.pack("<III", 0, 0, 0))

def draw_g(p_info):
    out = []
    for s in range(n_sites):
        p = p_info if s < n_info else 0.5
        out.append((1 if rng.random() < p else 0) + (1 if rng.random() < p else 0))
    return out

paths = []
for i in range(65):
    sp = os.path.join(outdir, f"A{i:03d}.somalier")
    write_som(sp, f"A{i:03d}", draw_g(0.1))
    paths.append(sp)
for i in range(65):
    sp = os.path.join(outdir, f"B{i:03d}.somalier")
    write_som(sp, f"B{i:03d}", draw_g(0.9))
    paths.append(sp)

for nm in ("RAND1", "RAND2"):
    g = [v if rng.random() < 0.5 else -1 for v in draw_g(0.1)]
    sp = os.path.join(outdir, f"{nm}.somalier")
    write_som(sp, nm, g)
    paths.append(sp)

# Blank sample with zero callable autosomal sites must warn and remain in outputs.
blank_sp = os.path.join(outdir, "BLANK.somalier")
write_som(blank_sp, "BLANK", [-1] * n_sites)
paths.append(blank_sp)

grp_path = os.path.join(outdir, "groups.txt")
with open(grp_path, "w") as f:
    f.write("RAND1,RAND2\t0.0\n")

lst_path = os.path.join(outdir, "samples.list")
with open(lst_path, "w") as f:
    for p in paths:
        f.write(p + "\n")

res_q4 = subprocess.run(
    [q4_binary, "relate", "--sites", vcf_path, "-g", grp_path,
     "-o", os.path.join(outdir, "q4"), lst_path],
    capture_output=True, text=True, check=True)
assert "ancestry_pcs=1" in res_q4.stderr, res_q4.stderr
assert "sample 'BLANK' has no usable Q4 projection" in res_q4.stderr, res_q4.stderr

with open(os.path.join(outdir, "q4.samples.tsv")) as f:
    sample_ids = [line.split("\t")[1] for line in f if not line.startswith("#")]
assert "BLANK" in sample_ids, "BLANK missing from q4.samples.tsv"

res_exh = subprocess.run(
    [exh_binary, "relate", "--sites", vcf_path, "-g", grp_path,
     "-o", os.path.join(outdir, "exh"), lst_path],
    capture_output=True, text=True, check=True)

def find_pair_rob(tsv_path):
    with open(tsv_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.strip().split("\t")
            if {t[0], t[1]} == {"RAND1", "RAND2"}:
                return float(t[17])
    raise AssertionError("RAND1/RAND2 pair not found in " + tsv_path)

rob_q4 = find_pair_rob(os.path.join(outdir, "q4.pairs.tsv"))
rob_exh = find_pair_rob(os.path.join(outdir, "exh.pairs.tsv"))
assert abs(rob_q4) < 0.15, f"expected |robust_relatedness| < 0.15, got {rob_q4}"
assert abs(rob_q4 - rob_exh) < 1e-6, f"mode mismatch: q4={rob_q4} exh={rob_exh}"
PY

echo "USearch functional tests passed"
