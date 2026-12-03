"""Write results/summary.tsv: one `key<TAB>value` row per run statistic."""

import csv
from pathlib import Path

matrix, name = {}, None
with open(snakemake.input.matrix) as fh:
    for line in fh:
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            matrix[name] = []
        elif line:
            matrix[name].append(line)
matrix = {k: "".join(v) for k, v in matrix.items()}
sites = len(next(iter(matrix.values())))
missing = sum(s.count("-") + s.count("?") for s in matrix.values())

gene_count = Path(snakemake.input.orthofinder) / "Results_run/Orthogroups/Orthogroups.GeneCount.tsv"
with open(gene_count) as fh:
    n_og = sum(1 for _ in fh) - 1
n_sco = sum(1 for line in open(snakemake.input.parts) if line.strip())
n_dropped = sum(1 for line in open(snakemake.input.dropped) if line.strip())

rows = [
    ("isolates", ",".join(sorted(matrix))),
    ("n_isolates", len(matrix)),
    ("n_orthogroups", n_og),
    ("min_occupancy", snakemake.config["sco"]["min_occupancy"]),
    ("n_sco_selected", n_sco + n_dropped),
    ("n_sco_dropped_gblocks", n_dropped),
    ("n_sco", n_sco),
    ("supermatrix_sites", sites),
    ("missing_share", f"{missing / (len(matrix) * sites):.4f}"),
]
for tree in snakemake.input.trees:
    rows.append((f"tree_{Path(tree).stem}", tree))
if snakemake.input.get("concordance"):
    n_gene_trees = sum(1 for line in open(snakemake.input.gene_trees) if line.strip())
    rows.append(("n_gene_trees", n_gene_trees))
    rows.append(("concordance", snakemake.input.concordance))
if snakemake.input.get("mrbayes_mcmc"):
    # Last diagnostics row of the .mcmc file; AvgStdDev(s) = ASDSF (< 0.01 = converged).
    with open(snakemake.input.mrbayes_mcmc) as fh:
        data = [r for r in csv.reader(fh, delimiter="\t") if r and not r[0].startswith("[")]
    header, last = data[0], data[-1]
    if "AvgStdDev(s)" in header:
        rows.append(("mrbayes_asdsf", last[header.index("AvgStdDev(s)")]))

with open(snakemake.output[0], "w") as out:
    for key, value in rows:
        out.write(f"{key}\t{value}\n")
