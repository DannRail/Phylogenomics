"""Check AMAS's supermatrix and write the final one (C4, C3 mapping, M7, M8).

Fails unless: taxa == sheet samples, all rows have the same length, partitions
are contiguous from 1 to the row length, and each partition is as long as its
trimmed alignment. Writes the matrix with '-' for AMAS's '?' padding, and the
partition file with the RAxML model from config instead of AMAS's fixed 'WAG'.
Empty trims are SCOs dropped by clean_trim (D15); they are listed in dropped_sco.txt.
"""

import re
from pathlib import Path


def fail(msg):
    raise ValueError(f"check_supermatrix: {msg}")


def read_fasta(path):
    records, head, parts = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if head is not None:
                    records[head] = "".join(parts)
                head, parts = line[1:].split()[0], []
                if head in records:
                    fail(f"{path}: duplicate taxon {head}")
            elif line:
                parts.append(line)
    if head is not None:
        records[head] = "".join(parts)
    return records


samples = set(snakemake.params.samples)
matrix = read_fasta(snakemake.input.matrix)
if set(matrix) != samples:
    fail(f"taxa {sorted(matrix)} != sheet samples {sorted(samples)}")
lengths = {len(s) for s in matrix.values()}
if len(lengths) != 1:
    fail(f"rows of unequal length {sorted(lengths)}")
total = lengths.pop()

trim_len, dropped = {}, []
for path in snakemake.input.trims:
    seqs = read_fasta(path)
    if seqs:
        trim_len[Path(path).stem] = len(next(iter(seqs.values())))
    else:
        dropped.append(Path(path).stem)

model = re.sub(r"^PROT(CAT|GAMMA)I?", "", snakemake.config["raxml"]["model"])
line_re = re.compile(r"^\S+, p\d+_(\S+) = (\d+)-(\d+)$")
parts, pos = [], 0
for line in Path(snakemake.input.parts).read_text().splitlines():
    if not line.strip():
        continue
    m = line_re.match(line.strip())
    if not m:
        fail(f"unparsed partition line {line!r}")
    name, start, end = m.group(1), int(m.group(2)), int(m.group(3))
    if start != pos + 1 or end < start:
        fail(f"partition {name} = {start}-{end} does not follow position {pos}")
    if trim_len.get(name) != end - start + 1:
        fail(f"partition {name} has {end - start + 1} sites, its alignment {trim_len.get(name)}")
    parts.append(f"{model}, {name} = {start}-{end}")
    pos = end
if pos != total or len(parts) != len(trim_len):
    fail(f"partitions cover {pos} of {total} sites, {len(parts)} of {len(trim_len)} SCOs")

missing = 0
with open(snakemake.output.matrix, "w") as out:
    for taxon in sorted(matrix):
        seq = matrix[taxon].replace("?", "-")
        missing += seq.count("-")
        out.write(f">{taxon}\n{seq}\n")
Path(snakemake.output.parts).write_text("\n".join(parts) + "\n")
Path(snakemake.output.dropped).write_text("".join(f"{og}\n" for og in dropped))

with open(snakemake.log[0], "w") as log:
    log.write(
        f"{len(matrix)} taxa x {total} sites, {len(parts)} partitions ({model}), "
        f"gap/missing share {missing / (len(matrix) * total):.4f}; "
        f"{len(dropped)} SCOs dropped by Gblocks (dropped_sco.txt)\n"
    )
