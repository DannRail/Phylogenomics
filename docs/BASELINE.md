# Baseline audit — original scripts (commit `d9e274c`)

Static audit of the scripts as cloned on 2026-12-01. Line numbers refer to the
files as they are now. After stage 0 they move unchanged to `legacy/`, so the
numbers still hold. Severity: **critical** = wrong result with no error,
**major** = crash or step not done, **minor** = hygiene.

Method source of truth: Menicucci et al. 2025, *Front. Fungal Biol.* 6:1540469
(https://doi.org/10.3389/ffunb.2025.1540469). The scripts were reconstructed from
it later and have never been run as one pipeline.

## Overview

| Step | Script | Tool (paper version) | Works? |
|---|---|---|---|
| 0 (opt.) | `scripts/00_filter-sequences.py`, `scripts/filter_sequences.py` | Biopython; SPAdes contig filter by cov/len | duplicate scripts; not wired into anything |
| 1 | `01_augustus-annotation.sh` | Augustus 3.5.0 + getAnnoFasta.pl | likely fails (file moves) |
| 2 | `02_0_locus-tag-rename.sh`, `02_1_flexible-locus-tag.sh` | awk | 02_0 globs the wrong extension |
| 3 | `03_orthogroup-clustering.sh` | OrthoFinder 3.0 | wrong SCO logic, passes all OGs on |
| 4 | `04_msa-gblocks.sh` | MAFFT 7.525 `--auto` + Gblocks 0.91b | header rewrite breaks step 5 |
| 5 | `05_concatenate-alignments.sh` | "AMAS" (actually pure bash) | concatenation corrupt |
| 6 | `06_phylogenomic-inference.sh` | RAxML 8.2.7, MrBayes 3.2.x, FastTree 2.1.11, MEGA 11 | RAxML/FastTree only; MrBayes not implemented |

All steps read paths through `read -p` prompts, so none can run unattended.
`config/config.yaml` is written in Snakemake style, but no script reads it.

## Findings

### Critical (silent wrong results)

- **C1. SCO filter is wrong.** `03_orthogroup-clustering.sh:114-124` keeps an OG
  if its sequence count equals the number of genomes. An OG with 2 copies in A
  and 0 in B passes. OrthoFinder already writes
  `Orthogroup_Sequences/` + `Single_Copy_Orthologue_Sequences/`. Use those, or
  derive SCOs from `Orthogroups.GeneCount.tsv`.
- **C2. All orthogroups go to alignment, not SCOs.** `03:134-137` copies every
  `OG*.fa` to the cwd, and step 4 aligns that set. Paralogs enter the supermatrix.
- **C3. Taxon names differ per gene, so concatenation never joins rows.**
  `04_msa-gblocks.sh:58` turns `_` into spaces (`>CLUP02_00001` →
  `>CLUP02 00001`). `05:172` keys taxa on the whole header line, so every gene
  gets its own "taxon". Also, any isolate name that contains `_` is split. Fix: strip the
  locus suffix explicitly to a taxon ID, and validate that the IDs match the sample sheet.
- **C4. Missing taxa are not gap-padded.** `05:165-183` appends sequences per
  taxon without padding OGs a taxon lacks. Rows end up with different lengths and the
  columns shift. The partition lengths are taken from the first sequence only (`05:165`).
- **C5. Alternative transcripts collide.** `02_0:41-56` maps `g123.t1` and
  `g123.t2` to the same `name_00123`. Keep one transcript per gene (longest, or `.t1`).

### Major (crash, or a step that does not run)

- **M1.** `01:43` `mkdir AA/ CODINSEQ/ GFF/` fails on rerun under `set -e`. The same goes for `04:44`.
- **M2.** `01:61-62` moves the getAnnoFasta outputs from `$GENOME_DIR`, but
  getAnnoFasta writes them next to the GFF, in the cwd. The `mv` fails.
- **M3.** `01:52`: species model `Colletotrichum_lupini` is hard-coded. It is not a
  stock Augustus model, so it must be a custom-trained one. Ask the user where it lives.
- **M4.** `02_0:33` globs `*.fasta`, but step 1 produces `*.aa`. `02_0:35`
  sed does not strip `.fasta` from `x.fasta`. It renames in place (not idempotent) and
  `cat`s every file to stdout (`02_0:59`). `02_1` is the working variant; merge the two.
- **M5.** `03:80` OrthoFinder refuses an existing `-o` dir. `03:88,99` looks
  for `OG*.fa` at the root of `Results_*`, where none exist, so the count is 0.
- **M6.** `04:63-64` `rm`/`mv` run inside the loop on globs. Gblocks is called as
  `Gblocks file g` (`04:56`). Check that syntax against the Gblocks docs
  (`-t=p -b4=… -b5=…`). Gblocks also returns a non-zero exit status, which kills
  `set -e`; check this before relying on it. The paper's Gblocks settings are the spec.
- **M7.** `05:157` `declare -A` needs bash ≥ 4, but macOS ships 3.2. The "AMAS" stats
  (`05:53,115-119`) parse output that does not exist; `python3 -m amas` is not
  a valid entry point.
- **M8.** `05:183` partition lines `PROT, OGxxx = a-b` are not valid RAxML 8 syntax.
  RAxML needs a model name, e.g. `LG, OGxxx = a-b`.
- **M9.** `06:4` the shebang is not on line 1. `06:161` calls `raxml`, but bioconda
  ships `raxmlHPC*`. `|| { echo … }` (`06:161,247`) swallows failures.
- **M10.** `06:205-216` MrBayes is only printed, never run. `nst=2` is a nucleotide
  setting and means nothing for protein data, where it needs `prset aamodelpr=…`. Check the
  model against the paper.
- **M11.** `requirements.txt:4` is not valid pip syntax (comment on the same line). `environment.yml`
  holds none of the bioinformatics tools.

### Minor

- `README.md` names files that don't exist (`paper_inventory.md`,
  `02_locus-tag-rename.sh`). The phase numbering in the script headers does not match the README.
- MEGA 11 is GUI-only, so it cannot be a rule.
- `scripts/*filter*.py` parse SPAdes headers by position (`fields[3]`, `fields[5]`).
  They are upstream of this pipeline's input (assembled genomes) and probably drop out.
- `06` prints the paper's results and citations at runtime. That text belongs in the README.

## What to keep

- The method order and the paper's tool/parameter choices (the spec).
- The protein-level analysis (Augustus `.aa` → OrthoFinder → protein alignments).
- The 5-digit locus tag scheme `ISOLATE_00001`, once the transcript collision (C5) is fixed.
