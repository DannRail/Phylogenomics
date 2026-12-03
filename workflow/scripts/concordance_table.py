"""Turn IQ-TREE's concord.cf.stat into results/concordance/concordance.tsv (D17).

One row per internal branch of the reference tree, named by its clade: the side
without the outgroup (or, unrooted, the smaller side). Adds the weak/moderate/strong
classes for gCF and sCF (< 33, 33-50, > 50 %; Minh et al. 2020) and chi-square tests
of gDF1 vs gDF2 and sDF1 vs sDF2. Under incomplete lineage sorting the two
alternative topologies are about equally frequent (p > 0.05); p < 0.05 points to
something else, e.g. gene-tree error or introgression (thesis ch4).
"""

import math

outgroup = snakemake.params.outgroup


def parse_clades(newick):
    """{internal node label: set of leaf names below it} for a Newick string."""
    text = newick.strip().rstrip(";")
    stack, leaves, clades, i = [], set(), {}, 0
    while i < len(text):
        c = text[i]
        if c == "(":
            stack.append(set())
            i += 1
        elif c == ",":
            i += 1
        elif c == ")":
            clade = stack.pop()
            if stack:
                stack[-1] |= clade
            i += 1
            j = i
            while j < len(text) and text[j] not in ":,()":
                j += 1
            label = text[i:j].strip()
            if label:
                clades[label] = clade
            i = j
            while i < len(text) and text[i] not in ",()":  # branch length
                i += 1
        else:
            j = i
            while j < len(text) and text[j] not in ":,()":
                j += 1
            name = text[i:j].strip()
            leaves.add(name)
            stack[-1].add(name)
            i = j
            while i < len(text) and text[i] not in ",()":
                i += 1
    return leaves, clades


def side(clade, leaves):
    other = leaves - clade
    if outgroup:
        return other if outgroup in clade else clade
    if len(clade) != len(other):
        return min(clade, other, key=len)
    return clade if min(leaves) not in clade else other


def cls(value):
    return "weak" if value < 33 else "moderate" if value <= 50 else "strong"


def chi2_p(a, b):
    """Two-category chi-square test of a == b, 1 df: p = erfc(sqrt(x / 2))."""
    if a + b == 0:
        return "NA"
    x = (a - b) ** 2 / (a + b)
    return f"{math.erfc(math.sqrt(x / 2)):.3g}"


with open(snakemake.input.branch) as fh:
    leaves, clades = parse_clades(fh.read())

with open(snakemake.input.stat) as fh:
    lines = [line.rstrip("\n").split("\t") for line in fh if line.strip() and not line.startswith("#")]
header, rows = lines[0], lines[1:]

cols = ["branch", "clade", "support", "length", "gCF", "gDF1", "gDF2", "gDFP", "gN",
        "sCF", "sDF1", "sDF2", "sN", "gCF_class", "sCF_class", "gDF_chi2_p", "sDF_chi2_p"]
with open(snakemake.output[0], "w") as out, open(snakemake.log[0], "w") as log:
    out.write("\t".join(cols) + "\n")
    for row in rows:
        r = dict(zip(header, row))
        if r["gCF"] == "NA":  # root branch of a rooted reference tree: no quartets
            continue
        clade = ",".join(sorted(side(clades[r["ID"]], leaves)))
        g, s = float(r["gCF"]), float(r["sCF"])
        values = [r["ID"], clade, r.get("Label", ""), r["Length"], r["gCF"], r["gDF1"],
                  r["gDF2"], r["gDFP"], r["gN"], r["sCF"], r["sDF1"], r["sDF2"], r["sN"],
                  cls(g), cls(s),
                  chi2_p(float(r["gDF1_N"]), float(r["gDF2_N"])),
                  chi2_p(float(r["sDF1_N"]), float(r["sDF2_N"]))]
        out.write("\t".join(values) + "\n")
    log.write(f"{len(rows)} rows in cf.stat (NA root branch skipped), {len(leaves)} taxa\n")
