"""Convert MrBayes' consensus tree (.con.tre, FigTree format) to plain Newick.

Posterior probabilities become internal node labels; all other [&...] comments
are dropped; translate numbers -> t-names -> sample IDs.
"""

import re

taxa = {}
with open(snakemake.input.taxa) as fh:
    next(fh)
    for line in fh:
        t, s = line.rstrip("\n").split("\t")
        taxa[t] = s

text = open(snakemake.input.con).read()
block = re.search(r"translate\s+(.*?);", text, re.S | re.I)
if not block:
    raise ValueError("mrbayes_tree: no translate block in the consensus file")
number = {}
for item in block.group(1).split(","):
    num, tname = item.split()
    number[num] = taxa[tname]

tree = re.search(r"tree\s+\S+\s*=\s*(?:\[&[UR]\]\s*)?(.*?;)", text, re.S | re.I)
if not tree:
    raise ValueError("mrbayes_tree: no tree in the consensus file")
newick = tree.group(1)
# ')[&prob=0.98,...]' -> ')0.98'; then drop the remaining comments.
newick = re.sub(r"\)\[&prob=([0-9.eE+-]+)[^\]]*\]", r")\1", newick)
newick = re.sub(r"\[[^\]]*\]", "", newick)
newick = re.sub(r"(?<=[(,])(\d+)(?=[:,)])", lambda m: number[m.group(1)], newick)
newick = re.sub(r"\s+", "", newick)

if sorted(re.findall(r"(?<=[(,])([^(),:;]+)(?=[:,)])", newick)) != sorted(taxa.values()):
    raise ValueError(f"mrbayes_tree: taxa in {newick} differ from {sorted(taxa.values())}")
with open(snakemake.output[0], "w") as out:
    out.write(newick + "\n")

with open(snakemake.log[0], "w") as log:
    log.write(f"{len(taxa)} taxa in consensus tree\n")
