"""Turn a Gblocks output into a clean per-SCO alignment (M6, C3 header side).

Remove Gblocks' spaces, check that headers survived MAFFT and Gblocks unchanged and that
all rows have the same non-zero length, then strip the `_\\d{5}` locus suffix so
each header is the bare sample ID.

If Gblocks kept fewer than `gblocks.min_positions` positions, write an empty output:
the SCO is dropped from the supermatrix and listed by check_supermatrix (D15).
"""

import re

og = snakemake.wildcards.og
samples = set(snakemake.params.samples)
min_positions = snakemake.params.min_positions


def write_log(msg):
    with open(snakemake.log[0], "w") as log:
        log.write(f"{og}: {msg}\n")


def fail(msg):
    write_log(f"ERROR {msg}")
    raise ValueError(f"clean_trim {og}: {msg}")


def read_fasta(path):
    records, head, parts = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if head is not None:
                    records.append((head, "".join(parts)))
                head, parts = line[1:].strip(), []
            elif head is not None:
                parts.append(line.replace(" ", ""))
    if head is not None:
        records.append((head, "".join(parts)))
    return records


unaligned = read_fasta(snakemake.input.sco)
trimmed = read_fasta(snakemake.input.trimmed)

before = sorted(h.split()[0] for h, _ in unaligned)
if sorted(h for h, _ in trimmed) != before:
    fail(f"headers changed by MAFFT/Gblocks: {before} -> {[h for h, _ in trimmed]}")
lengths = {len(s) for _, s in trimmed}
if len(lengths) != 1:
    fail(f"rows of unequal length {sorted(lengths)}")
length = lengths.pop()
suffix = re.compile(r"_\d{5}$")
names = [suffix.sub("", h) for h, _ in trimmed]
if len(set(names)) != len(names) or not set(names) <= samples:
    fail(f"headers {names} are not distinct sheet samples")

with open(snakemake.output[0], "w") as out:
    if length < min_positions:  # D15: empty output = SCO dropped
        write_log(
            f"DROPPED: Gblocks kept {length} positions "
            f"(< gblocks.min_positions = {min_positions}); see logs/align"
        )
    else:
        for name, (_, seq) in zip(names, trimmed):
            out.write(f">{name}\n{seq}\n")
        write_log(f"{len(trimmed)} seqs, {length} positions after Gblocks")
