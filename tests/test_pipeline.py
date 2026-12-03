"""Check a finished test-set run in $PHYLO_TESTDIR against expected.json.

Run tests/run_tests.sh, which builds the test set and runs the pipeline first.
"""

import json
import os
from pathlib import Path

import pytest

RUN = Path(os.environ.get("PHYLO_TESTDIR", Path.home() / "phylo_test"))
EXPECTED = json.loads((RUN / "expected.json").read_text())


def read_fasta(path):
    seqs, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].strip()
            seqs[name] = ""
        elif line.strip():
            seqs[name] += line.strip()
    return seqs


def splits(newick):
    """Non-trivial unrooted bipartitions of a Newick tree, as frozensets of the
    side that does not hold the alphabetically first taxon."""
    text = newick.strip().rstrip(";")
    stack, clades, taxa, i = [], [], set(), 0
    while i < len(text):
        c = text[i]
        if c == "(":
            stack.append(set())
            i += 1
        elif c == ",":
            i += 1
        elif c == ")":
            clade = stack.pop()
            clades.append(clade)
            if stack:
                stack[-1] |= clade
            i += 1
            while i < len(text) and text[i] not in ",()":  # support label, branch length
                i += 1
        else:
            j = i
            while j < len(text) and text[j] not in ":,()":
                j += 1
            name = text[i:j].strip()
            taxa.add(name)
            stack[-1].add(name)
            i = j
            while i < len(text) and text[i] not in ",()":
                i += 1
    first = min(taxa)
    out = set()
    for clade in clades:
        side = frozenset(taxa - clade if first in clade else clade)
        if 1 < len(side) < len(taxa) - 1:
            out.add(side)
    return taxa, out


def summary():
    rows = (RUN / "results/summary.tsv").read_text().splitlines()
    return dict(r.split("\t", 1) for r in rows)


def test_sco_count():
    assert len(list((RUN / "results/sco").glob("*.faa"))) == EXPECTED["sco_selected"]
    assert int(summary()["n_sco_selected"]) == EXPECTED["sco_selected"]
    assert int(summary()["n_sco"]) == EXPECTED["sco_count"]


def test_gblocks_dropped():
    dropped = (RUN / "results/supermatrix/dropped_sco.txt").read_text().split()
    assert len(dropped) == EXPECTED["sco_dropped"]
    assert int(summary()["n_sco_dropped_gblocks"]) == EXPECTED["sco_dropped"]
    for og in dropped:
        assert (RUN / f"results/trim/{og}.faa").stat().st_size == 0
        assert "DROPPED" in (RUN / f"logs/clean_trim/{og}.log").read_text()


def test_supermatrix():
    matrix = read_fasta(RUN / "results/supermatrix/supermatrix.faa")
    assert len(matrix) == EXPECTED["n_taxa"]
    lengths = {len(s) for s in matrix.values()}
    assert len(lengths) == 1
    parts = (RUN / "results/supermatrix/partitions.txt").read_text().split("\n")
    total = 0
    for line in filter(None, parts):
        start, end = line.split("=")[1].strip().split("-")
        total += int(end) - int(start) + 1
    assert total == lengths.pop() == int(summary()["supermatrix_sites"])
    assert len(list(filter(None, parts))) == EXPECTED["sco_count"]


TREES = sorted((RUN / "results/trees").glob("*.tree")) if (RUN / "results/trees").is_dir() else []


def test_trees_present():
    assert TREES, "no trees"
    listed = {v for k, v in summary().items() if k.startswith("tree_")}
    assert listed == {f"results/trees/{t.name}" for t in TREES}


@pytest.mark.parametrize("tree", TREES, ids=lambda p: p.stem)
def test_topology_rf0(tree):
    exp_taxa, exp_splits = splits(EXPECTED["topology"])
    taxa, got = splits(tree.read_text())
    assert taxa == exp_taxa
    assert len(exp_splits ^ got) == 0, f"RF = {len(exp_splits ^ got)}"


def test_splits_parser():
    rooted = "(((A:1,B:1):1,C:1):1,(D:1,E:1):1);"
    unrooted = "(A,B,(C,(D,E)100:0.2)99:0.1);"
    assert splits(rooted)[1] == splits(unrooted)[1] == {frozenset("CDE"), frozenset("DE")}
    assert splits("(A,C,(B,(D,E)));")[1] != splits(rooted)[1]


def test_concordance():
    table = (RUN / "results/concordance/concordance.tsv").read_text().splitlines()
    header, rows = table[0].split("\t"), [dict(zip(table[0].split("\t"), r.split("\t"))) for r in table[1:]]
    assert len(rows) == EXPECTED["n_taxa"] - 3  # internal branches of a binary unrooted tree
    n_trees = int(summary()["n_gene_trees"])
    assert n_trees == EXPECTED["sco_count"]
    for r in rows:
        assert 0 <= float(r["gCF"]) <= 100 and 0 <= float(r["sCF"]) <= 100
        assert int(r["gN"]) <= n_trees
        assert EXPECTED["outgroup"] not in r["clade"].split(",")  # clade = side without the outgroup
    exp_taxa, exp_splits = splits(EXPECTED["topology"])
    first = min(exp_taxa)
    got = {frozenset(exp_taxa - set(c) if first in c else c) for c in (r["clade"].split(",") for r in rows)}
    assert got == exp_splits
