"""Rename a proteome to {sample}_{00001} headers and keep one isoform per gene (D6, C5, M4).

Input order decides numbering. Every input header is written to the map, dropped
isoforms map to the kept copy of their gene.
"""

import re


def fail(msg):
    raise ValueError(f"clean_proteome {snakemake.wildcards.sample}: {msg}")


def read_fasta(path):
    records, old, parts = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if old is not None:
                    records.append((old, "".join(parts)))
                old = (line[1:].split() or [""])[0]
                parts = []
            elif line:
                if old is None:
                    fail("sequence before the first header")
                parts.append(line)
    if old is not None:
        records.append((old, "".join(parts)))
    return records


records = read_fasta(snakemake.input.proteome)
sample = snakemake.wildcards.sample
regex = re.compile(snakemake.config["isoform_regex"])

if not records:
    fail("0 proteins")
if len(records) > 99999:
    fail(f"{len(records)} proteins, the locus tag allows 99999")
ids = [old for old, _ in records]
if "" in ids or len(set(ids)) != len(ids):
    fail("empty or duplicate input header")

genes, best = [], {}  # gene of each record; gene -> index of its longest copy
for i, (old, seq) in enumerate(records):
    seq = seq.rstrip("*.")  # trailing stop codon
    if not seq:
        fail(f"empty sequence {old}")
    records[i] = (old, seq)
    m = regex.match(old)
    gene = m.group(1) if m else old
    genes.append(gene)
    if gene not in best or len(seq) > len(records[best[gene]][1]):
        best[gene] = i

keep = sorted(best.values())
new_id = {genes[i]: f"{sample}_{n:05d}" for n, i in enumerate(keep, 1)}

with open(snakemake.output.proteome, "w") as out:
    for i in keep:
        out.write(f">{new_id[genes[i]]}\n{records[i][1]}\n")

with open(snakemake.output.mapping, "w") as out:
    out.write("old\tnew\n")
    for (old, _), gene in zip(records, genes):
        out.write(f"{old}\t{new_id[gene]}\n")

with open(snakemake.log[0], "w") as log:
    log.write(f"{sample}: {len(records)} input, {len(keep)} kept, {len(records) - len(keep)} isoforms dropped\n")
