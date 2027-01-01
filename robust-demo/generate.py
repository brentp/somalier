"""Synthetic Somalier v2 sketches with Mendelian autosomes and non-PAR X/Y."""
from contextlib import ExitStack
from pathlib import Path
import struct

import numpy as np

ROOT = Path(__file__).resolve().parent
N, NX, NY = 500, 64, 16
X, Y = slice(N, N+NX), slice(N+NX, None)
M = N + NX + NY
# Somalier sorts chromosome names lexicographically before writing each block.
chroms = sorted(map(str, range(1, 23))) + ["X", "Y"]
lengths = [23] * 16 + [22] * 6 + [NX, NY]
chrom = np.repeat(chroms, lengths)
rng = np.random.default_rng(42)


def panel():
    pooled = rng.uniform(.3, .7, M)
    shift = np.clip(rng.normal(0, .075, M), -.22, .22)
    with (ROOT / "sites.vcf").open("w") as vcf:
        print("##fileformat=VCFv4.2", file=vcf)
        for c in chroms:
            print(f"##contig=<ID={c}>", file=vcf)
        print('##INFO=<ID=AF,Number=A,Type=Float,Description="Synthetic pooled ALT frequency">', file=vcf)
        print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", file=vcf)
        for c, size, start in zip(chroms, lengths, np.cumsum([0] + lengths)):
            step = 5_000_000 if c not in ("X", "Y") else 2_000_000
            for j in range(size):
                print(c, 5_000_000 + j*step, ".", "A", "G", ".", "PASS",
                      f"AF={pooled[start+j]:.6f}", sep="\t", file=vcf)
    return [("A", pooled + shift), ("B", pooled - shift)]


def founder(p, sex):
    h = rng.binomial(1, p, size=(2, M))
    if sex == 1:
        h[1, X] = h[0, X]
        h[1, Y] = h[0, Y]
    else:
        h[:, Y] = 0
    return h


def gamete(h):
    # Independent assortment at chromosome boundaries with occasional crossovers.
    boundary = np.r_[True, chrom[1:] != chrom[:-1]]
    switches = rng.random(M) < np.where(boundary, .5, np.where(chrom == "X", .02, .06))
    return h[np.cumsum(switches) % 2, np.arange(M)]


def offspring(dad, mom, sex):
    h = np.stack([gamete(dad), gamete(mom)])
    if sex == 1:
        h[:, X] = h[1, X]
        h[:, Y] = dad[0, Y]
    else:
        h[0, X] = dad[0, X]
        h[:, Y] = 0
    return h


def tracts(size):
    # Partition autosomes into contiguous blocks, never spanning chromosomes.
    blocks = []
    start = 0
    for length in lengths[:-2]:
        for j in range(0, length, size):
            blocks.append(slice(start+j, start+min(j+size, length)))
        start += length
    rng.shuffle(blocks)
    return blocks


def sketch(name, sex, h, condition, p, alpha=None):
    depth = rng.uniform(28, 42)
    mean = np.full(M, depth)
    mean[X] *= .5 if sex == 1 else 1
    mean[Y] *= .5 if sex == 1 else 0
    freq = h.mean(axis=0)
    info = "."
    if condition == "dropout":
        # Low-input amplification can lose either template or both.
        loss = rng.uniform(.05, .12)
        keep = rng.random(h.shape) >= loss
        if sex == 1:
            keep[1, N:] = keep[0, N:]
        copies = keep.sum(axis=0)
        freq = (h * keep).sum(axis=0) / np.maximum(1, copies)
        mean[copies == 0] = 0
        mean *= rng.gamma(3, 1/3, M)
        info = f"template_loss={loss:.4f}"
    elif condition == "tumor":
        # Clonal copy-neutral LOH with residual matched normal cells.
        purity = rng.uniform(.80, .95)
        affected = 0
        for block in tracts(10)[:rng.integers(9, 17)]:
            retained = h[rng.integers(2), block]
            freq[block] = purity * retained + (1-purity) * freq[block]
            affected += block.stop - block.start
        info = f"LOH={affected/N:.4f},purity={purity:.4f}"
    elif condition == "mixed":
        donor = founder(p, sex)
        freq = (1-alpha)*freq + alpha*donor.mean(axis=0)
        info = f"donor_fraction={alpha:.4f}"
    elif condition == "inbred":
        affected = 0
        for block in tracts(4)[:rng.integers(6, 12)]:
            freq[block] = h[0, block]
            affected += block.stop - block.start
        info = f"autozygous={affected/N:.4f}"

    dp = rng.poisson(mean)
    alt = rng.binomial(dp, freq)
    counts = np.column_stack([dp-alt, alt, np.zeros_like(dp)]).astype(np.uint32)
    with (ROOT / "samples" / f"{name}.somalier").open("wb") as f:
        f.write(struct.pack("BB", 2, len(name)))
        f.write(name.encode("ascii"))
        f.write(struct.pack("=HHH", N, NX, NY))
        f.write(counts.tobytes())
    return info


def generate():
    (ROOT / "samples").mkdir(exist_ok=True)
    with ExitStack() as files:
        ped = files.enter_context((ROOT / "families.ped").open("w"))
        groups = files.enter_context((ROOT / "replicates.txt").open("w"))
        meta = files.enter_context((ROOT / "conditions.tsv").open("w"))
        print("sample", "condition", "parameters", sep="\t", file=meta)

        for pop, p in panel():
            for i in range(1, 41):
                family = f"{pop}{i:02d}"
                dad, mom = founder(p, 1), founder(p, 2)
                child, sibling = offspring(dad, mom, 1), offspring(dad, mom, 2)
                assay = "repeat" if i <= 10 else "dropout" if i <= 25 else "tumor"
                for role, h, sex in [("father", dad, 1), ("mother", mom, 2),
                                     ("child", child, 1), ("sibling", sibling, 2),
                                     (assay, child, 1)]:
                    name = f"{family}_{role}"
                    cond = assay if role == assay else "clean"
                    info = sketch(name, sex, h, cond, p)
                    parents = (f"{family}_father", f"{family}_mother") if role in ("child", "sibling") else ("0", "0")
                    print(family, name, *parents, sex, -9, sep="\t", file=ped)
                    print(name, cond, info, sep="\t", file=meta)
                print(f"{family}_child,{family}_{assay}", file=groups)

            for i in range(1, 26):
                for j, cond in enumerate(("inbred", "mixed")):
                    if i > 5:
                        cond = "clean"
                        name = f"{pop}_control_{2*(i-6)+j+1:02d}"
                    else:
                        name = f"{pop}_{cond}_{i:02d}"
                    sex = 1 + (i + j + (pop == "B")) % 2
                    info = sketch(name, sex, founder(p, sex), cond, p, alpha=i/100 if cond == "mixed" else None)
                    print(name, name, 0, 0, sex, -9, sep="\t", file=ped)
                    print(name, cond, info, sep="\t", file=meta)


if __name__ == "__main__":
    generate()
