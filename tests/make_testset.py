#!/usr/bin/env python3
"""Synthetic test set with a known answer (stdlib only, seeded).

Writes proteomes, a test config and expected.json to $PHYLO_TESTDIR.
Traps: gene 0 duplicated in C1 (C1), gene 1 absent from C4 (occupancy),
isolate ID with '_' (C3), extra shorter .t2 isoform of gene 2 in CL_lup (C5),
and an extra gene that Gblocks empties (D15): near-identical copies (5% substitutions),
with C2 and C5 each missing every 10th residue, offset by 5. The alignment then has a
gap column every 5 columns, so no 10-column block survives (Gblocks b4 = 10, b5 = n),
while runs of 9 keep DIAMOND hits strong (e <= 1e-83) for OrthoFinder.
"""
import json
import math
import os
import random
from pathlib import Path

SEED = 20260401
N_GENES = 30
AA = "ACDEFGHIKLMNPQRSTVWY"
# Known tree. Each node: list of (branch length, child); child is a leaf name or a list.
ROOT_TREE = [
    (0.15, [(0.10, [(0.20, "C1"), (0.15, "C2")]), (0.25, "CL_lup")]),
    (0.12, [(0.20, "C4"), (0.30, "C5")]),
]
REPO = Path(__file__).resolve().parent.parent
TEST = Path(os.environ.get("PHYLO_TESTDIR", Path.home() / "phylo_test"))


def newick(children):
    parts = [(c if isinstance(c, str) else newick(c)) + f":{b}" for b, c in children]
    return "(" + ",".join(parts) + ")"


def leaves(children):
    for _, child in children:
        if isinstance(child, str):
            yield child
        else:
            yield from leaves(child)


def evolve(seq, rng, length):
    """Per-site substitution with probability 1 - exp(-length). No indels."""
    p = 1 - math.exp(-length)
    out = []
    for aa in seq:
        if rng.random() < p:
            aa = rng.choice([x for x in AA if x != aa])
        out.append(aa)
    return "".join(out)


def simulate(rng, n_genes):
    """Return {taxon: [protein per gene]} evolved down ROOT_TREE from random ancestors."""
    roots = ["".join(rng.choice(AA) for _ in range(rng.randint(200, 400))) for _ in range(n_genes)]
    seqs = {}

    def walk(children, parent):
        for length, child in children:
            here = [evolve(s, rng, length) for s in parent]
            if isinstance(child, str):
                seqs[child] = here
            else:
                walk(child, here)

    walk(ROOT_TREE, roots)
    return seqs


def proteome(taxon, genes, rng):
    """Shuffled Augustus-style records [(header, seq)] for one isolate."""
    recs = [(g, s) for g, s in enumerate(genes) if not (taxon == "C4" and g == 1)]
    if taxon == "C1":  # trap C1: slightly mutated second copy of gene 0
        recs.append((0, evolve(genes[0], rng, 0.05)))
    rng.shuffle(recs)
    numbers, out = {}, []
    for n, (g, s) in enumerate(recs, 1):
        numbers.setdefault(g, n)
        out.append((f"g{n}.t1", s))
    if taxon == "CL_lup":  # trap C5: shorter alternative transcript of gene 2
        out.append((f"g{numbers[2]}.t2", genes[2][: len(genes[2]) * 3 // 5]))
    return out


def write_fasta(path, records):
    with open(path, "w") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i : i + 60] + "\n")


# Protein models and MCMC settings come from DESIGN D3; test overrides shorten the run.
OUTGROUP = "C5"  # rooted RAxML tree: IQ-TREE then writes an all-NA root-branch row (fix 4275e6c)
OVERRIDES = [
    ('outgroup: ""', f"outgroup: {OUTGROUP}"),
    ("bootstraps: 1000", "bootstraps: 100"),
    ("mrbayes: false", "mrbayes: true"),
    ("ngen: 1000000", "ngen: 20000"),
    ("samplefreq: 1000", "samplefreq: 100"),
]


def write_config(path):
    text = (REPO / "config" / "config.yaml").read_text()
    for old, new in OVERRIDES:
        assert text.count(old) == 1, f"template key not found once: {old}"
        text = text.replace(old, new)
    path.write_text(text)


def main():
    rng = random.Random(SEED)
    seqs = simulate(rng, N_GENES)
    taxa = list(leaves(ROOT_TREE))
    # Trap D15, appended as gene N_GENES after the 30 genes' draws (their sequences are unchanged).
    gappy_root = "".join(rng.choice(AA) for _ in range(300))
    cut = {"C2": 2, "C5": 7}
    for taxon in taxa:
        seq = evolve(gappy_root, rng, 0.05)
        if taxon in cut:
            seq = "".join(aa for k, aa in enumerate(seq) if k % 10 != cut[taxon])
        seqs[taxon].append(seq)
    (TEST / "proteomes").mkdir(parents=True, exist_ok=True)
    (TEST / "config").mkdir(parents=True, exist_ok=True)
    for taxon in taxa:
        write_fasta(TEST / "proteomes" / f"{taxon}.faa", proteome(taxon, seqs[taxon], rng))
    write_config(TEST / "config" / "config.yaml")
    with open(TEST / "config" / "samples.tsv", "w") as fh:
        fh.write("sample\tproteome\tgenome\n")
        for taxon in taxa:
            fh.write(f"{taxon}\t{TEST / 'proteomes' / (taxon + '.faa')}\t\n")
    # 31 genes minus gene 1 (absent in C4) and gene 0 (duplicated in C1, not single-copy)
    # = 29 SCOs selected; the gappy gene is dropped by Gblocks, 28 go into the supermatrix.
    expected = {
        "n_taxa": len(taxa),
        "sco_selected": 29,
        "sco_dropped": 1,
        "sco_count": 28,
        "topology": newick(ROOT_TREE) + ";",
        "outgroup": OUTGROUP,
    }
    (TEST / "expected.json").write_text(json.dumps(expected, indent=2) + "\n")
    print(f"wrote test set to {TEST}")


if __name__ == "__main__":
    main()
