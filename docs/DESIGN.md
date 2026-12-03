# Design — Snakemake port

Spec: Menicucci et al. 2025, *Front. Fungal Biol.* 6:1540469, §Materials and methods.
Audit of the legacy scripts: `docs/BASELINE.md` (IDs C1–C5, M1–M11).
Bioconda pins are resolved in Stage 1 and recorded in `workflow/envs/*.yaml`.

## 1. Paper method → pipeline

"MLST" = §MLST alignment and phylogenetic analysis; "PG" = §Proteome clustering and
phylogenomic analysis; "GP" = §Genome sequencing, assembly and gene prediction.

| Step | Paper (section) | Paper parameters | Legacy script | Pipeline (see §Decisions) |
|---|---|---|---|---|
| Gene prediction | AUGUSTUS v3.5.0, custom *C. lupini* model (GP) | model trained on rnaSPAdes transcripts; options not given | `augustus --species=Colletotrichum_lupini` | **Helixer**, lineage `fungi` (D1) |
| Protein extraction | getAnnoFasta.pl (GP, PG) | — | getAnnoFasta.pl | gffread -y (D1) |
| Renaming | ProtRename.py (GP) | format not given | awk `ISOLATE_00001` | `clean_proteome.py`, `{sample}_{00001}`, one isoform per gene (D6) |
| Orthology | OrthoFinder v3.0 (PG) | "identification of single-copy orthologues"; options not given | `orthofinder -f -o` | OrthoFinder 3.x, defaults (D5) |
| Alignment | MAFFT v7.525 (PG) | options not given | `mafft --auto` | MAFFT 7.525 `--auto` (D7) |
| Trimming | Gblocks v0.91 (PG) | "eliminate poorly aligned regions and gaps"; parameters not given | `Gblocks f g` | Gblocks 0.91b `-t=p`, defaults (D4) |
| Concatenation | not named (PG) | — | bash | AMAS concat (D8) |
| Matrix stats | AMAS (PG) | length, conserved sites | broken AMAS call | AMAS summary (D8) |
| ML | RAxML v8.2.7 (MLST, referenced by PG) | "GTR CAT", 1,000 bootstraps | `-m PROTCATGTR -# 1000` | raxmlHPC-PTHREADS 8.2.x, `-f a -m PROTCATLG -# 1000` (D2, D3) |
| Bayesian | MrBayes "v3.6.2" (MLST) | nst=2, rates=equal, 4 chains, 1e6 gens, sample 1000, burn-in 25% | printed only | MrBayes 3.2.7a, `aamodelpr=fixed(wag)`, invgamma, off by default (D2, D3) |
| Approx. ML | FastTree v2.1.11, standard settings (MLST) | defaults (JTT+CAT for protein) | FastTree | FastTree 2.1.11 defaults (D2) |
| Concordance | not in the paper; thesis ch4 (*Nectriaceae*) | IQ-TREE 2.3.5, per-gene ModelFinder, gCF/sCF/gDF, χ² ILS tests | — | IQ-TREE 2.3.6, `-m MFP` per SCO, `--gcf` + `--scf 100` on the first enabled tree (D17) |
| ML | MEGA11 (PG) | — | — | dropped: GUI only (D2) |
| Outgroup | *C. nymphaeae* (Table 1) | — | — | optional config `outgroup` |

Paper reference values (18 isolates): 19,218 OGs; 7,830 SCOs; 3,900,074 sites after trimming.

### Paper ↔ scripts disagreements, and paper inconsistencies
1. RAxML model: the paper gives "GTR CAT" (a nucleotide model, MLST section); the scripts use `PROTCATGTR`. → D3.
2. MrBayes: "v3.6.2" does not exist (latest 3.2.7a). nst=2 / rates=equal are nucleotide settings for a protein matrix. → D3.
3. Gblocks: the paper gives no parameters. The script's `g` is not a valid CLI flag (M6). → D4.
4. The concatenation tool is not named. AMAS is cited for stats only. → D8.
5. OrthoFinder "v3.0" is cited as Emms & Kelly 2019, which describes v2. We use 3.x as named.
6. The paper does not mention partitioned analysis. RAxML runs unpartitioned (D9).

## 2. DAG

```
samples.tsv ─┬─ genome ─► helixer ─► gffread ─┐
             └─ proteome ─────────────────────┴─► clean_proteome ─► orthofinder
  ─► checkpoint select_sco ─► align {og} (mafft+gblocks) ─► clean_trim {og} ─► amas_concat
  ─► check_supermatrix ─► raxml | fasttree | mrbayes(nexus) ─► summary
```

| Rule | In | Out | Wildcard |
|---|---|---|---|
| helixer | genome | `results/annotation/{sample}.gff3` (temp) | sample |
| gffread | genome, gff3 | `results/annotation/{sample}.faa` (temp) | sample |
| clean_proteome | raw proteome | `results/proteomes/{sample}.faa`, `results/proteome_maps/{sample}.tsv` | sample |
| orthofinder | all proteomes | `results/orthofinder/` (directory) | — |
| select_sco (checkpoint) | OrthoFinder GeneCount + Orthogroup_Sequences | `results/sco/{og}.faa` | — |
| align | sco | MAFFT then Gblocks in one job (fewer jobs for thousands of SCOs): `results/gblocks/{og}.faa-gb` (temp) | og |
| clean_trim | sco, Gblocks output | `results/trim/{og}.faa`, headers stripped to sample ID | og |
| amas_concat | all trimmed (aggregate over checkpoint) | AMAS matrix + partitions (temp), `results/supermatrix/stats.tsv` (AMAS summary) | — |
| check_supermatrix | AMAS outputs, trims | `results/supermatrix/supermatrix.faa` (`?`→`-`), `partitions.txt` (model from `raxml.model`); fails loudly | — |
| raxml / fasttree | supermatrix | `results/trees/{method}.tree` (+ `results/raxml/`) | — |
| write_nexus → mrbayes → mrbayes_tree | supermatrix | `results/mrbayes/pg.nex` (taxa `t1..tn`), `results/mrbayes/run/`, `results/trees/mrbayes.tree` | — |
| summary | all of the above | `results/summary.tsv` | — |

Loud checks (Stage 3): each sample yields ≥1 protein and unique headers. Each SCO
holds ≤1 sequence per sample. Header→sample mapping uses an explicit `_\d{5}$`
strip and is validated against the sheet. The supermatrix has equal row lengths,
taxa == samples, and partition lengths summing to the matrix length.

## 3. Config and sample sheet

`config/samples.tsv`: `sample`, `proteome`, `genome`. Exactly one of the two paths per
row. `sample` matches `^[A-Za-z0-9][A-Za-z0-9_-]*$` (`_` allowed, C3).

`config/config.yaml`. Keys marked † are required with no default (schema):

| Key | Default in template | Rationale |
|---|---|---|
| `samples` | `config/samples.tsv` | sample sheet |
| `outgroup` | `""` | paper: *C. nymphaeae*; empty = unrooted |
| `isoform_regex` | `^(.+)\.t?\d+$` | group transcripts to genes (C5) |
| `helixer.lineage`, `peak_threshold`, `min_protein_length` | `fungi`, `0.8`, `60` | helixerlite defaults (D1, D13) |
| `sco.min_occupancy` † | `1.0` | strict SCOs (D5) |
| `mafft.args` | `--auto` | legacy choice (D7) |
| `gblocks.b3`, `b4`, `b5` † | `8`, `10`, `n` | Gblocks protein defaults (D4) |
| `gblocks.min_positions` † | `1` | drop SCOs that Gblocks empties (D15) |
| `trees.raxml/fasttree/mrbayes` | `true/true/false` | D2 |
| `raxml.model` †, `bootstraps` †, `seed` | `PROTCATLG`, `1000`, `12345` | D3 |
| `fasttree.args` | `""` | "standard settings" |
| `mrbayes.aamodel` †, `rates`, `ngen` †, `samplefreq`, `nchains`, `nruns`, `burninfrac` †, `beagle` | `fixed(wag)`, `invgamma`, `1000000`, `1000`, `4`, `2`, `0.25`, `false` | paper + D3, D12 |

## 4. Environments

One env per tool group in `workflow/envs/`: `gffread`, `orthofinder`, `align`
(mafft 7.525 + gblocks 0.91b), `amas`, `raxml`, `fasttree`, `mrbayes`, `python`
(stdlib scripts), `helixerlite` (pip inside a pinned conda env, D13).
Runner env `environment.yaml`: snakemake, snakefmt, pytest.

## 5. Test plan

`tests/make_testset.py` (stdlib, seeded) → `$PHYLO_TESTDIR` (default `~/phylo_test`):
5 proteomes evolved down a fixed tree from ~30 ancestral proteins, with these traps:
a duplicated gene in one isolate (C1), a gene missing in one isolate (C4, occupancy),
an isolate name containing `_` (C3), a `.t2` alternative transcript (C5), and a gene
near-identical across isolates but with every 10th residue missing in two isolates (offset by 5), which Gblocks empties (D15).
`expected.json`: SCO count, supermatrix (taxa × sites before trimming is
data-dependent, so the test asserts taxa and SCO count exactly, and the site count from a
recorded run), and the Newick topology. `tests/run_tests.sh` runs the pipeline with a test
config (fewer bootstraps, MrBayes short run) and pytest compares unrooted RF = 0.
Helixer is tested on real genomes only (Phase 2), not in the synthetic test.

## Decisions

| # | Decision | Reason |
|---|---|---|
| D1 | Gene prediction by **Helixer** (lineage `fungi`; as helixerlite, D13), proteins by gffread -y. `samples.tsv` also accepts ready proteomes, which skip annotation. Augustus is dropped. | User choice 2026-12-01. The *C. lupini* Augustus model is custom and not distributable (closes M2, M3 as obsolete). |
| D2 | Trees: RAxML 8.2.x + FastTree 2.1.11 on by default, MrBayes 3.2.7a available but off. MEGA dropped. | User choice. Faithful tools; MrBayes on a ~4 Mb matrix is very slow; MEGA is GUI only. |
| D3 | Protein models: RAxML `PROTCATLG`, 1,000 rapid bootstraps (`-f a`). MrBayes `prset aamodelpr=fixed(wag)`, `lset rates=invgamma` (MrBayes has no LG), 4 chains, 1e6 gens, samplefreq 1000, burn-in 25%, nruns=2 for ASDSF. | User choice. The paper's GTR CAT / nst=2 are nucleotide settings. |
| D4 | Gblocks 0.91b `-t=p`, b3=8, b4=10, b5=n (protein defaults). b1/b2 stay at Gblocks defaults (relative to the number of sequences). Exit status is ignored; the output file is checked instead. | User choice; the paper gives no parameters. "Eliminate … gaps" matches b5=n. |
| D5 | SCOs: `sco.min_occupancy` (default 1.0 = exactly one copy in every isolate). At <1, keep OGs with ≤1 copy per isolate that are present in ≥ that fraction; missing taxa are gap-padded by AMAS. Derived from `Orthogroups.GeneCount.tsv`. | User choice; closes C1, C2. |
| D6 | Headers `{sample}_{00001}`, keeping the longest isoform per gene (`isoform_regex`); old→new map written. | Closes C5, M4; C3 by explicit suffix strip. |
| D7 | MAFFT `--auto` | The paper gives no options; legacy choice. |
| D8 | AMAS for concatenation (`concat`, gap-padding) and stats (`summary`), plus a stdlib check script. | User choice; the paper's tool. Closes C4, M7. |
| D9 | RAxML runs unpartitioned; `partitions.txt` (with model names, M8) is still written. | The paper does not mention partitioning; the partition file is a required output. |
| D10 | Pre-assembly steps, SPAdes contig filter scripts, MLST and MEGA are out of scope. Legacy files (incl. `requirements.txt`, `environment.yml`) move to `legacy/`. | Project scope; closes M11 and the Minor items. |
| D11 | Pins (bioconda, available on linux-64 and osx-64): mafft 7.525, gblocks 0.91b, fasttree 2.1.11, mrbayes 3.2.7a, raxml 8.2.13, orthofinder 3.2, amas 1.0, gffread 0.12.9, python 3.12. On Apple Silicon, run with `CONDA_SUBDIR=osx-64` (Rosetta), because mafft 7.525 and gblocks 0.91b have no osx-arm64 build. | Paper versions where they exist. RAxML 8.2.7 and OrthoFinder 3.0 are not on bioconda for both platforms, so we use the nearest release of the same major version. |
| D12 | MrBayes runs with `usebeagle=no` by default (`mrbayes.beagle: false`). | The bioconda MrBayes 3.2.7a BEAGLE build crashed with SIGILL in its resource benchmark on a Haswell i7 (AVX2) test host. MrBayes' own likelihood code gives the same results, slower; users with a working BEAGLE can switch it on. |
| D13 | Helixer runs as **helixerlite 25.5.27** (predict-only Helixer + HelixerPost; Helixer fungi model `fungi_v0.3_a_0100.h5`, downloaded into the env on first use) in a conda env with pip pins (python 3.11, tensorflow 2.15.1, keras 2.15.0, gfftk 26.5.22), not in an Apptainer image. | User choice 2026-12-01: Apptainer needs root or unprivileged user namespaces, which Ubuntu 24.04's AppArmor blocks on the test host; helixerlite installs without root and runs on CPU (78 min, 3 GB RAM for a 52 Mb genome on a 2014 i7). Replaces the pinned Docker image (helixer_v0.3.7, digest sha256:3cf00ef4…a861). |
| D14 | Parallel builds from the pinned packages: FastTreeMP (OpenMP), raxmlHPC-PTHREADS-AVX2 when the CPU has AVX2, mb-mpi (`mpirun --oversubscribe -np threads`, threads = nruns × nchains). | Same programs and results, faster. MrBayes test run: 12 → 7 min with 4 processes. FastTreeMP may differ from FastTree in the last digits of branch lengths. |
| D15 | SCOs with fewer than `gblocks.min_positions` (default 1) positions left after Gblocks are dropped: `clean_trim` writes an empty `results/trim/{og}.faa` and a `DROPPED` log line; `amas_concat` and `check_supermatrix` skip empty trims; `results/supermatrix/dropped_sco.txt` lists them; `summary.tsv` reports `n_sco_selected`, `n_sco_dropped_gblocks`, `n_sco`. Gblocks parameters (D4) are unchanged. The SLURM profile is removed (never requested; no SLURM on the run hosts). | User choice 2026-12-02. paper18 stopped when Gblocks kept 0 of 832 positions in OG0002660. The paper gives neither Gblocks parameters nor what happened to emptied SCOs; dropping them keeps every other alignment as D4 defines it, whereas relaxing b5 would change all of them. |
| D16 | Optional `orthofinder.args` (default empty = OF 3.x defaults, D5). Set `-M dendroblast` on machines with less than ~32 GB RAM. | OF 3.2's default MSA mode infers a species tree with FastTree from a concatenation of every all-species single-copy OG; on real8 (8 genomes, 9,450 OGs, 15 GB laptop) FastTree died with "Out of memory" after 30 min. The OGs we use come from MCL, before any tree step: on the synthetic set, default and `-M dendroblast` give identical `Orthogroups.GeneCount.tsv` and `Orthogroup_Sequences/`. `-og` also stops after MCL but writes no sequences, so it is not used. |
| D17 | **Gene and site concordance factors** (on by default, `concordance.enabled`). One IQ-TREE 2.3.6 tree per non-dropped SCO (`concordance.gene_args`, default `-m MFP`); then `iqtree2 -t <ref> --gcf gene_trees.nwk -s supermatrix.faa --scf 100` on the reference tree (RAxML if built, else FastTree, else MrBayes). `concordance_table.py` names each branch by its clade (side without the outgroup), classes gCF/sCF as weak < 33 ≤ moderate ≤ 50 < strong, and adds χ² tests of gDF1 vs gDF2 and sDF1 vs sDF2. Outputs in `results/concordance/`. Parsimony `--scf`, not the newer likelihood `--scfl`. | User choice 2026-12-02, after paper18 differed from the paper at two short internodes with bootstrap 100: at genome scale bootstrap is saturated and cannot show gene-tree conflict. Method follows thesis ch4 (Minh et al. 2020, *MBE* 37:2727). `--scfl` (Mo et al. 2022) cannot be combined with `--gcf` in one IQ-TREE call and would need a second run and a merge; `--scf` keeps one call and matches ch4. Gene-tree bootstraps (ch4) are skipped: gCF does not use them. Tested in a toy AliSim run: degenerate trims (1 site, identical rows, 3 taxa) all give a tree. |

## BASELINE closure

| ID | Closed by | How |
|---|---|---|
| C1 | a0e8c48 | `select_sco`: ≤ 1 copy per sample from GeneCount, re-checked on headers |
| C2 | a0e8c48 | only selected SCOs are copied to `results/sco/` |
| C3 | 703354b, 7c1bfc6 | explicit `_\d{5}$` strip in `clean_trim`; taxa == sheet checked in `check_supermatrix` |
| C4 | 7c1bfc6 | AMAS gap-pads missing taxa; `check_supermatrix` verifies equal rows and partition tiling |
| C5 | 4e2ab50 | `clean_proteome` keeps the longest isoform per gene |
| M1 | 703354b | Snakemake creates output dirs; no `mkdir` in rules |
| M2 | c010ea6 | obsolete: Augustus/getAnnoFasta replaced by Helixer + gffread (D1) |
| M3 | c010ea6 | obsolete: no species model; Helixer lineage is config (D1) |
| M4 | 4e2ab50 | input paths from the sheet, no globs |
| M5 | 74af7b9 | `orthofinder` clears its output dir; OF 3.2 paths fixed |
| M6 | 703354b | Gblocks on a per-OG copy, valid flags, output checked |
| M7 | 7c1bfc6 | no bash arrays; AMAS called by its real entry point `AMAS.py` |
| M8 | 7c1bfc6 | partitions written as `LG, OGx = a-b` (model from `raxml.model`) |
| M9 | 0f55a0d | `raxmlHPC-PTHREADS`, no failure swallowing |
| M10 | e1a89f4 | MrBayes actually runs; `prset aamodelpr` instead of `nst` (D3, D12) |
| M11 | b55b9dd | legacy files moved; runner env `environment.yaml` |
| Minor: README names missing files | 61e79f8 | README rewritten |
| Minor: MEGA GUI only | won't fix | D2, D10 |
| Minor: SPAdes filter scripts | won't fix | out of scope (D10) |
| Minor: 06 prints paper results | 61e79f8 | results and citations moved to README |
