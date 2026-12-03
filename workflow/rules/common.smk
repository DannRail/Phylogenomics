import os

import pandas as pd
from snakemake.exceptions import WorkflowError
from snakemake.utils import validate

validate(config, "../schemas/config.schema.yaml")

samples = pd.read_csv(
    config["samples"], sep="\t", dtype=str, keep_default_na=False, comment="#"
)
if samples.empty:
    raise WorkflowError(f"{config['samples']}: no samples (need at least one row)")
validate(samples, "../schemas/samples.schema.yaml")
if samples["sample"].duplicated().any():
    raise WorkflowError(f"{config['samples']}: duplicate sample IDs")
samples = samples.set_index("sample", drop=False)


def sco_ids(wildcards):
    """SCO orthogroup IDs, known only after the select_sco checkpoint (D5)."""
    sco_dir = checkpoints.select_sco.get().output[0]
    return sorted(glob_wildcards(os.path.join(sco_dir, "{og}.faa")).og)


def sco_faa(wildcards):
    """One SCO's unaligned fasta, reached through the select_sco checkpoint."""
    sco_dir = checkpoints.select_sco.get().output[0]
    return os.path.join(sco_dir, f"{wildcards.og}.faa")


def sco_trims(wildcards):
    """All trimmed SCO alignments (aggregate over the select_sco checkpoint)."""
    return expand("results/trim/{og}.faa", og=sco_ids(wildcards))


if config["outgroup"] and config["outgroup"] not in samples.index:
    raise WorkflowError(
        f"outgroup {config['outgroup']!r} is not a sample in {config['samples']}"
    )


TREES = [m for m in ("raxml", "fasttree", "mrbayes") if config["trees"][m]]
if not TREES:
    raise WorkflowError("config trees: enable at least one of raxml, fasttree, mrbayes")


CONCORDANCE = config["concordance"]["enabled"]


def concordance_reference(wildcards):
    """Species tree for gCF/sCF: RAxML if built, else FastTree, else MrBayes (D17)."""
    return f"results/trees/{TREES[0]}.tree"


def sco_gene_trees(wildcards):
    """One gene tree per SCO (aggregate over the select_sco checkpoint)."""
    return expand("results/gene_trees/{og}.treefile", og=sco_ids(wildcards))


def summary_inputs(wildcards):
    inputs = {
        "matrix": "results/supermatrix/supermatrix.faa",
        "parts": "results/supermatrix/partitions.txt",
        "dropped": "results/supermatrix/dropped_sco.txt",
        "orthofinder": "results/orthofinder",
        "trees": expand("results/trees/{method}.tree", method=TREES),
    }
    if CONCORDANCE:
        inputs["concordance"] = "results/concordance/concordance.tsv"
        inputs["gene_trees"] = "results/concordance/gene_trees.nwk"
    if "mrbayes" in TREES:
        inputs["mrbayes_mcmc"] = "results/mrbayes/run/pg.nex.mcmc"
    return inputs


def proteome_input(wildcards):
    """The sheet's proteome, or the Helixer + gffread proteome for genome rows (D1)."""
    path = samples.loc[wildcards.sample, "proteome"]
    return path or f"results/annotation/{wildcards.sample}.faa"
