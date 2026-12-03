# Phylogenomics

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24781836.svg)](https://doi.org/10.5281/zenodo.24781836)

A Snakemake workflow for genome-scale phylogenomics of fungal isolates:
assembled genomes or proteomes → single-copy orthologs → trimmed per-gene
alignments → concatenated supermatrix → species trees (ML, Bayesian, approximate ML) → gene and
site concordance factors.

It implements the method of:

> Menicucci et al. (2025). Can whole genome sequencing resolve taxonomic ambiguities
> in fungi? The case study of *Colletotrichum* associated with ferns. *Frontiers in
> Fungal Biology* 6:1540469. https://doi.org/10.3389/ffunb.2025.1540469

The original bash scripts are kept in `legacy/` for provenance only. They contain
defects that corrupt results silently (`docs/BASELINE.md`); do not use them.

## How it works, in plain words

You give it one file per isolate: either an assembled genome or a set of predicted
proteins. It returns a species tree of those isolates, with support values, and a
table saying how many genes agree with each branch.

1. **Proteins.** For genome files, genes are predicted and translated to proteins.
2. **Orthologs.** OrthoFinder groups proteins that descend from the same ancestral
   gene (*orthogroups*). The workflow keeps only the groups present exactly once in
   every isolate: *single-copy orthologs* (SCOs). They are the genes whose history
   should follow the species history.
3. **Alignments.** Each SCO is aligned, and poorly aligned columns are removed (trimming).
4. **Supermatrix.** The trimmed alignments are joined end to end into one large
   alignment, one row per isolate. A *partition file* records where each gene starts and ends.
5. **Trees.** Species trees are inferred from the supermatrix with up to three methods
   (maximum likelihood, approximate maximum likelihood, Bayesian), each with branch support.
6. **Concordance.** One tree is also built per gene, and each branch of the species
   tree gets the share of genes (gCF) and of alignment sites (sCF) that support it.
   With thousands of genes, bootstrap support is near 100 everywhere; concordance
   shows where genes actually disagree.

Everything runs through [Snakemake](https://snakemake.readthedocs.io), which installs
each tool in its own conda environment, runs steps in parallel and, after a failure,
resumes where it stopped.

## Quick start

```bash
git clone https://github.com/DannRail/Phylogenomics.git && cd Phylogenomics
conda env create -f environment.yaml && conda activate phylo
mkdir -p /path/to/run && cp -r config /path/to/run/           # 1. a run directory
# 2. list your isolates in /path/to/run/config/samples.tsv (see Configure)
snakemake -s $PWD/workflow/Snakefile -d /path/to/run -n         # 3. dry run: lists the jobs
snakemake -s $PWD/workflow/Snakefile -d /path/to/run --cores 8  # 4. run
# 5. read /path/to/run/results/summary.tsv and results/trees/raxml.tree
```

## What it does

| Step | Tool | Output |
|---|---|---|
| Gene prediction (genome rows only) | Helixer via helixerlite 25.5.27, lineage `fungi` (CPU) + gffread 0.12.9 | proteins per isolate |
| Header clean-up | script | `results/proteomes/{sample}.faa`, headers `{sample}_00001`, longest isoform per gene |
| Orthology | OrthoFinder 3.2 | `results/orthofinder/` |
| Single-copy orthologs | script (checkpoint) | `results/sco/{og}.faa`: ≤ 1 copy per isolate, in ≥ `sco.min_occupancy` of isolates |
| Alignment, trimming | MAFFT 7.525 `--auto` then Gblocks 0.91b `-t=p`, one job per SCO | `results/trim/{og}.faa` |
| Concatenation | AMAS 1.0 + checks | `results/supermatrix/supermatrix.faa`, `partitions.txt`, `stats.tsv` |
| Trees | RAxML 8.2.13, FastTree 2.1.11, MrBayes 3.2.7a | `results/trees/{raxml,fasttree,mrbayes}.tree` (Newick with support) |
| Concordance | IQ-TREE 2.3.6: one tree per SCO, then gCF/sCF on the species tree | `results/concordance/concordance.tsv`, `concordance.tree` |
| Summary | script | `results/summary.tsv` |

Missing genes are gap-padded (`-`), and the supermatrix is checked before any tree
is built: every isolate present, equal row lengths, partitions tiling the matrix.
Tool and parameter choices, and where they differ from the paper, are in
`docs/DESIGN.md` (decisions D1–D17).

Out of scope: read QC, assembly, MLST, MEGA (GUI only).

## Status

Version 1.0. Tested on Linux (Ubuntu 24.04): the synthetic test set below, and the
18 genomes of the paper (see Validation).

## Install

You need conda (Miniforge recommended). No root, containers or GPU are needed.

```bash
git clone https://github.com/DannRail/Phylogenomics.git
cd Phylogenomics
conda env create -f environment.yaml   # runner env "phylo": snakemake, snakefmt, pytest
conda activate phylo
```

Snakemake builds one pinned conda env per tool on first run (`workflow/envs/`).
On Apple Silicon set `export CONDA_SUBDIR=osx-64` first: MAFFT 7.525 and Gblocks
0.91b have no osx-arm64 build, so they run under Rosetta.

## Configure

Make a run directory and copy the templates. On macOS, keep the run directory and the
input files out of iCloud- or OneDrive-synced folders (including `~/Desktop` when
it is synced): macOS can evict synced files mid-run.

```bash
mkdir -p /path/to/run && cp -r config /path/to/run/
```

The run directory holds your configuration, and all results and logs are written
there. The code stays in the repository.

`config/samples.tsv`: one row per isolate, tab-separated, with exactly one of `proteome`
(protein FASTA) or `genome` (assembled contigs, nucleotide FASTA), as absolute paths.
The sample ID is the name the isolate gets in the trees; it may contain letters,
digits, `_` and `-`. For `proteome` rows with several isoforms per gene, `isoform_regex`
in `config.yaml` says how to read the gene ID from a header, and the longest isoform is kept.

```
sample	proteome	genome
CL_lup	/data/proteomes/CL_lup.faa
C_fil		/data/genomes/C_fil.fasta
```

**Check `isoform_regex` against your protein headers.** The default treats a trailing
`.1`, `.2` or `.t1`, `.t2` as isoforms of one gene (`gene7.t1`, `gene7.t2` → gene `gene7`).
If your file uses such suffixes for *different* genes, all but the longest are dropped
without an error. The number dropped per isolate is in `logs/clean_proteome/{sample}.log`;
if it is not what you expect, change the regex (group 1 = the gene ID). Genome rows
are safe: Helixer predicts one transcript per gene.

`config/config.yaml`: every threshold is a key with its rationale. The ones you are
most likely to change:

| Key | Default | Meaning |
|---|---|---|
| `outgroup` | `""` | sample ID used to root RAxML and MrBayes trees; empty = unrooted (set it: trees are easier to read rooted) |
| `sco.min_occupancy` | `1.0` | fraction of isolates an ortholog must be in (1.0 = strict SCOs, as in the paper; values below 1 gap-pad missing genes and are not covered by the test set) |
| `gblocks.min_positions` | `1` | SCOs with fewer positions left after Gblocks are dropped and listed in `dropped_sco.txt` |
| `trees.raxml / fasttree / mrbayes` | `true / true / false` | which trees to build; MrBayes is slow on genome-scale matrices |
| `raxml.bootstraps` | `1000` | as in the paper |
| `mrbayes.ngen` | `1000000` | as in the paper |
| `mrbayes.beagle` | `false` | BEAGLE is faster but its conda build crashes on some CPUs |
| `concordance.enabled` | `true` | gene trees + gCF/sCF; costs about 1 core-minute per SCO |
| `concordance.gene_args` | `-m MFP` | IQ-TREE model for gene trees (ModelFinder per gene); `-m LG+G4` is faster |
| `helixer.peak_threshold`, `min_protein_length` | `0.8`, `60` | Helixer gene-calling cutoffs (helixerlite defaults) |

Gene prediction runs on CPU: about 80 minutes and 3 GB RAM per 50 Mb genome on a
4-thread laptop, faster on a cluster node. helixerlite downloads the Helixer model
into its conda env on first use, so the first genome job needs internet access.

## Run

From the repository root:

```bash
S=$PWD/workflow/Snakefile
snakemake -s $S -d /path/to/run -n                       # dry run
snakemake -s $S -d /path/to/run --cores 8
```

Default options (conda environments, rerun of incomplete jobs) come from
`profiles/default/` and are applied automatically. The first run spends some minutes
building the tool environments; add `--conda-prefix /some/shared/dir` to reuse them
across runs. On a long run use
`nohup … > run.log 2>&1 &` (or `screen`/`tmux`) so it survives a closed terminal.
If a job fails, its log is in `logs/`; fix the cause and run the same command again:
finished steps are not redone.

**Time and memory.** On the paper's 18 genomes (about 50 Mb each, a 96-core server):
gene prediction and OrthoFinder about 4 h, RAxML with 1,000 bootstraps about 50 min
(32 threads), FastTree about 2 h 20 min, and gene trees for concordance about one
core-minute per SCO (10,194 SCOs). OrthoFinder is the step that needs most memory;
on a machine with less than about 32 GB, set `orthofinder.args: "-M dendroblast"`.

**Memory requests.** Each step declares how much RAM it expects (`resources: mem_mb` in
`workflow/rules/`; at most 16 GB, sized on the paper's 18 genomes). On a single machine
these numbers are only used if you pass `--resources mem_mb=<your RAM>`: Snakemake then
runs fewer jobs at once so their total stays under that limit. They do not cap what a
tool actually uses. With many more isolates, OrthoFinder and RAxML need more RAM.

## Outputs

Start with `results/summary.tsv` (how many genes and sites went in) and
`results/trees/raxml.tree`. Tree files are Newick text; open them in a viewer such as
[FigTree](http://tree.bio.ed.ac.uk/software/figtree/) or [iTOL](https://itol.embl.de)
and show the node labels to see support. Then check `results/concordance/concordance.tsv`
(see below) for branches where genes disagree.

```
results/
├── summary.tsv              isolates, n orthogroups, n SCOs (selected, dropped, used), supermatrix sites,
│                            missing-data share, tree files, MrBayes ASDSF
├── concordance/             concordance.tsv (one row per branch: clade, support, gCF, gDF1/2/P, sCF,
│                            sDF1/2, weak/moderate/strong classes, χ² p-values), concordance.tree
│                            (labels support/gCF/sCF), gene_trees.nwk, raw IQ-TREE concord.cf.*
├── trees/                   raxml.tree (bootstrap), fasttree.tree (SH-like), mrbayes.tree (posterior)
├── supermatrix/             supermatrix.faa, partitions.txt (RAxML format), stats.tsv (AMAS summary),
│                            dropped_sco.txt (SCOs that Gblocks emptied)
├── trim/{og}.faa            trimmed per-SCO alignments, headers = sample IDs (empty = dropped)
├── sco/{og}.faa             unaligned SCOs
├── proteomes/, proteome_maps/   cleaned proteomes and old→new header maps
├── orthofinder/, raxml/, mrbayes/   raw tool output
logs/                        one log per job
```

FastTree, RAxML and MrBayes use their multi-threaded builds (FastTreeMP, RAxML
PTHREADS/AVX2, mb-mpi), and Snakemake runs independent jobs side by side up to
`--cores`. RAxML is run unpartitioned (the paper does not mention partitioning);
`partitions.txt` is written so you can run a partitioned analysis yourself
(`raxmlHPC -q partitions.txt`); nothing in the workflow reads it. Each gene gets the
model from `raxml.model` without its `PROTCAT`/`PROTGAMMA` prefix (`PROTCATLG` → `LG`).
For a model with no per-partition form, edit the model names before using the file.

### Reading the concordance table

With millions of sites, bootstrap is 100 almost everywhere, even where genes disagree.
gCF is the share of gene trees that contain a branch; sCF is the share of informative
sites that support it (Minh et al. 2020). Classes: weak < 33 %, moderate 33–50 %,
strong > 50 %. Each branch has two alternative arrangements of its neighbouring
groups; gDF1 and gDF2 (sDF1, sDF2 for sites) are the shares supporting each, and gDFP
the share of gene trees too scrambled to show any of the three. If the two alternatives
are about equally frequent (χ² p > 0.05), incomplete lineage sorting is enough to explain
the conflict; p < 0.05 points to something else (gene-tree error, introgression).

## Test

`tests/run_tests.sh` builds a small synthetic data set with a known tree (five
isolates, 31 genes, with a duplicated gene, a missing gene, an alternative
transcript, a gene that Gblocks empties and an `_` in an isolate name), runs the whole
workflow on it and checks the SCO counts (29 selected, 1 dropped, 28 used), the
supermatrix, that every tree recovers the true topology (Robinson–Foulds distance 0),
and that the concordance table has one row per branch
of that topology (rooted on isolate C5, so the rooted-tree path is tested too).
It takes about 15–20 minutes on 4 cores, most of it MrBayes.

```bash
PHYLO_TESTDIR=/path/to/testdir tests/run_tests.sh   # default ~/phylo_test
```

## Validation

On the paper's 18 genomes (details: `docs/VALIDATION.md`):

| | Paper | This workflow |
|---|---|---|
| Gene prediction | AUGUSTUS, custom *C. lupini* model | Helixer, `fungi` |
| Orthogroups | 19,218 | 19,909 |
| SCOs used | 7,830 | 10,194 |
| Supermatrix sites | 3,900,074 | 4,850,842 |

RAxML and FastTree give the same topology. It matches the paper's Fig. 4 (rooted on
*C. nymphaeae*), including the *Rumohra* clade (*C. filicis* CBS 101611 and the seven fern
isolates, groups 05 and H), except at two short internodes: the order of *C. filicis*, the 05 group
and the H group inside the *Rumohra* clade, and the order of *C. paranaense*,
*C. limetticola* and *C. melonis*. Both are near-ties: changing the substitution model
(LG to GTR) gives the same tree, and the gene and site concordance factors show the
three possible arrangements at each node with similar support (sCF 27–40 %). At
*C. paranaense* / *C. limetticola* / *C. melonis* slightly more gene trees agree with the paper,
and slightly more sites with this workflow. Neither result is an error; those two nodes are unresolved
by these data (`docs/VALIDATION.md`).

## Repository layout

`workflow/` (rules, scripts, conda envs), `config/` (templates), `tests/`, `profiles/`
(default Snakemake options, applied automatically). `docs/` holds the development
record: the audit of the original scripts (`BASELINE.md`), every tool and parameter
decision with its reason (`DESIGN.md`), and the validation run (`VALIDATION.md`).

## Citation

If you use this workflow, cite the paper above. To refer to the exact code version
you ran, also cite the software archive on Zenodo:
[10.5281/zenodo.24781836](https://doi.org/10.5281/zenodo.24781836) (all versions;
v1.0.0 is [10.5281/zenodo.24781837](https://doi.org/10.5281/zenodo.24781837)).
GitHub's "Cite this repository" button gives both.

Please also cite the tools:

- Helixer: Stiehler et al. (2020). *Bioinformatics* 36:5291–5298; Holst et al. (2023) bioRxiv 2023.02.06.527280. Run via helixerlite (github.com/nextgenusfs/helixerlite).
- gffread: Pertea & Pertea (2020). *F1000Research* 9:304.
- OrthoFinder: Emms & Kelly (2019). *Genome Biology* 20:238.
- MAFFT: Katoh & Standley (2013). *Mol. Biol. Evol.* 30:772–780.
- Gblocks: Castresana (2000). *Mol. Biol. Evol.* 17:540–552.
- AMAS: Borowiec (2016). *PeerJ* 4:e1660.
- RAxML: Stamatakis (2014). *Bioinformatics* 30:1312–1313.
- FastTree: Price, Dehal & Arkin (2010). *PLoS ONE* 5:e9490.
- MrBayes: Ronquist et al. (2012). *Syst. Biol.* 61:539–542.
- IQ-TREE 2: Minh et al. (2020). *Mol. Biol. Evol.* 37:1530–1534.
- Concordance factors: Minh, Hahn & Lanfear (2020). *Mol. Biol. Evol.* 37:2727–2733.
- ModelFinder: Kalyaanamoorthy et al. (2017). *Nature Methods* 14:587–589.
