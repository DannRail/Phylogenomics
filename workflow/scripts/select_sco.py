"""Select single-copy orthogroups from OrthoFinder's GeneCount table (D5; closes C1, C2).

Keep an OG when no sample has more than one copy and at least
ceil(min_occupancy * n_samples) samples have exactly one. Copy its sequences to
results/sco/{og}.faa and check, from the headers, that each sample appears at most once.
"""

import csv
import math
import os
import re
from pathlib import Path

of_dir = Path(snakemake.input[0]) / "Results_run"
out_dir = Path(snakemake.output[0])
samples = list(snakemake.params.samples)
min_occ = float(snakemake.config["sco"]["min_occupancy"])
need = math.ceil(min_occ * len(samples) - 1e-9)


def fail(msg):
    raise ValueError(f"select_sco: {msg}")


with open(of_dir / "Orthogroups" / "Orthogroups.GeneCount.tsv") as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
if not rows:
    fail("Orthogroups.GeneCount.tsv is empty")
cols = set(rows[0]) - {"Orthogroup", "Total"}
if cols != set(samples):
    fail(f"GeneCount samples {sorted(cols)} != sheet samples {sorted(samples)}")

selected = []
for row in rows:
    counts = [int(row[s]) for s in samples]
    if max(counts) <= 1 and sum(counts) >= need:
        selected.append(row["Orthogroup"])
if not selected:
    fail(f"0 SCOs with min_occupancy={min_occ} ({need}/{len(samples)} samples)")

suffix = re.compile(r"_\d{5}$")
os.makedirs(out_dir, exist_ok=True)
for og in selected:
    with open(of_dir / "Orthogroup_Sequences" / f"{og}.fa") as fh:
        text = fh.read()
    seen = [suffix.sub("", h[1:].split()[0]) for h in text.splitlines() if h.startswith(">")]
    unknown = set(seen) - set(samples)
    if unknown:
        fail(f"{og}: headers from unknown samples {sorted(unknown)}")
    dups = sorted({s for s in seen if seen.count(s) > 1})
    if dups:
        fail(f"{og}: more than one sequence from {dups}")
    if len(seen) < need:
        fail(f"{og}: {len(seen)} sequences, need {need}")
    (out_dir / f"{og}.faa").write_text(text)

with open(snakemake.log[0], "w") as log:
    log.write(
        f"{len(rows)} orthogroups, {len(selected)} SCOs "
        f"(min_occupancy={min_occ}: <=1 copy per sample, >= {need}/{len(samples)} samples)\n"
    )
