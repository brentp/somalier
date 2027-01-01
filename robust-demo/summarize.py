"""Validate the pedigree, X/Y evidence and exhaustive scores. Set the report axes."""
from collections import Counter, defaultdict
import csv
from math import isfinite
from pathlib import Path
from statistics import mean

root = Path(__file__).resolve().parent


def rows(name):
    with (root / name).open() as f:
        yield from csv.DictReader(f, delimiter="\t")


ped = {s: (father, mother, sex) for _, s, father, mother, sex, _
       in (line.split() for line in (root / "families.ped").read_text().splitlines())}
rep = {b: a for a, b in (line.split(",") for line in (root / "replicates.txt").read_text().splitlines())}
condition = {r["sample"]: r["condition"] for r in rows("conditions.tsv")}
assert len(ped) == 500 and len(rep) == 80
assert set(ped) == set(condition) == {p.stem for p in (root / "samples").glob("*.somalier")}
assert all(ped[a][2] == ped[b][2] for a, b in rep.items())

# Check the raw evidence even when Somalier skips pedigree inference for low QC.
sex_calls = {}
for r in rows("demo.samples.tsv"):
    sample = r["sample_id"]
    x = float(r["X_depth_mean"]) / float(r["depth_mean"])
    y = float(r["Y_depth_mean"]) / float(r["depth_mean"])
    assert int(r["X_n"]) > 10 and int(r["X_hom_alt"]) > 0
    ratio = int(r["X_het"]) / int(r["X_hom_alt"])
    if ratio < .05 and .3 < x < .75 and .3 < y < .75:
        sex_calls[sample] = "1"
    elif ratio > .4 and .8 < x < 1.2 and int(r["Y_n"]) == 0:
        sex_calls[sample] = "2"
    else:
        raise ValueError(f"Ambiguous X/Y evidence for {sample}")
    assert sex_calls[sample] == ped[sample][2] == r["sex"], sample
assert set(sex_calls) == set(ped)
print("Sex confirmed from X/Y", Counter(sex_calls.values()))


def relationship(a, b):
    a, b = rep.get(a, a), rep.get(b, b)
    if a == b:
        return "same donor", 1, 1
    if a in ped[b][:2] or b in ped[a][:2]:
        return "parent-child", .5, .5
    if ped[a][0] != "0" and ped[a][:2] == ped[b][:2]:
        return "siblings", .5, .49
    return "unrelated", 0, -1


related = {}
seen = set()
groups = defaultdict(list)
for row in rows("demo.pairs.tsv"):
    a, b = sorted([row["#sample_a"], row["sample_b"]])
    assert a != b and (a, b) not in seen
    seen.add((a, b))
    relation, expected, label = relationship(a, b)
    assert round(float(row["expected_relatedness"]), 2) == label, (a, b)
    scores = float(row["relatedness"]), float(row["robust_relatedness"])
    assert all(map(isfinite, scores))
    if expected > 0:
        related[a, b] = scores
    pops = "same" if a[0] == b[0] else "different"
    pair = "/".join(sorted([condition[a], condition[b]]))
    groups[relation, expected, pops, pair].append(scores)
    groups[relation, expected, "all", "all"].append(scores)
assert len(seen) == 124750, "Rerun relate with SOMALIER_REPORT_ALL_PAIRS=1"

with (root / "summary.tsv").open("w") as f:
    print("relationship", "truth", "populations", "conditions", "pairs",
          "mean_standard", "mean_robust", "MAE_standard", "MAE_robust",
          "standard_gt_0.2", "robust_gt_0.2", "standard_lt_0.4", "robust_lt_0.4",
          sep="\t", file=f)
    for key, scores in sorted(groups.items()):
        cols = list(zip(*scores))
        print(*key, len(scores), *(f"{mean(c):.4f}" for c in cols),
              *(f"{mean(abs(x-key[1]) for x in c):.4f}" for c in cols),
              *(sum(x > .2 for x in c) for c in cols),
              *(sum(x < .4 for x in c) for c in cols), sep="\t", file=f)

# Compare the same relative against both libraries of each child.
with (root / "paired.tsv").open("w") as f:
    print("child", "second_library", "condition", "relative", "relationship",
          "standard_original", "standard_second", "robust_original", "robust_second",
          sep="\t", file=f)
    for second, child in rep.items():
        for relative in ped:
            relation, expected, _ = relationship(child, relative)
            if expected != .5:
                continue
            old = related[tuple(sorted((child, relative)))]
            new = related[tuple(sorted((second, relative)))]
            print(child, second, condition[second], relative, relation,
                  old[0], new[0], old[1], new[1], sep="\t", file=f)

# Leave Somalier's default sex QC axes in the right-hand plot.
report = root / "demo.html"
html = report.read_text()
for axis, metric in [("x", "relatedness"), ("y", "robust_relatedness")]:
    start = html.index(f'id="plota{axis}_select"')
    end = html.index("</select>", start)
    option = f'<option value="{metric}"'
    choices = html[start:end].replace(" selected", "").replace(option, option+" selected")
    assert choices.count(" selected") == 1
    html = html[:start] + choices + html[end:]
report.write_text(html)
