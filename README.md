# Colletotrichum Phylogenomic Annotation Pipeline

A comprehensive bioinformatics pipeline for fungal genome annotation and phylogenomic analysis, based on the methodology from Menicucci et al. (2025). This pipeline processes assembled fungal genomes through gene prediction, ortholog clustering, multiple sequence alignment, and phylogenetic tree construction.

## Citation

**Paper:** Can whole genome sequencing resolve taxonomic ambiguities in fungi? The case study of Colletotrichum associated with ferns

**Authors:** Menicucci et al.  
**Journal:** Frontiers in Fungal Biology  
**Volume:** 6, Article 1540469  
**Date:** 28 February 2025  
**DOI:** https://doi.org/10.3389/ffunb.2025.1540469

## Starting Point

**Input Data Type:** Assembled fungal genomes (FASTA format, ≥40 Mb per isolate)  
**Typical Source:** Whole genome sequencing data (Illumina NovaSeq 6000, 150 bp paired-end) assembled using SPAdes v3.15.1 or equivalent  
**Expected Input Files:** `*.fasta` or `*.fa` files (one per isolate)

**NOTE:** This pipeline assumes genomes are already assembled and quality-checked (BUSCO, QUAST). For pre-assembly steps (quality control, trimming, merging), see Supplementary Methods section.

## Pipeline Overview

This pipeline implements the complete phylogenomic workflow from assembled genomes to phylogenetic trees. Following Menicucci et al. (2025), it consists of the following phases:

### Phase 1: Gene Prediction & Protein Extraction

1. **Quality Filtering** (Optional, BioPython) – Filter sequences by contamination/coverage
2. **Gene Annotation** (Augustus v3.5.0) – Predict genes from assembled genomes
3. **Protein Extraction** (getAnnoFasta.pl) – Extract amino acid sequences from GFF output
4. **Header Standardization** – Reformat protein identifiers for downstream analysis

### Phase 2: Ortholog Clustering & Alignment

5. **Ortholog Clustering** (OrthoFinder v3.0) – Identify orthologous protein families across isolates ✓ **[IMPLEMENTED]**
6. **Single-Copy Orthologs Selection** – Filter to single-copy orthologs for phylogenomics
7. **Multiple Sequence Alignment** (MAFFT v7.525) – Align orthologs
8. **Alignment Refinement** (Gblocks v0.91) – Remove poorly aligned regions

### Phase 3: Phylogenomic Analysis

9. **Alignment Concatenation** (AMAS) – Concatenate single-copy alignments into master dataset ✓ **[IMPLEMENTED]**
10. **Phylogenetic Inference** (RAxML, MrBayes, FastTree, MEGA) ✓ **[IMPLEMENTED]**
11. **Tree Construction & Comparison** – Generate and compare phylogenetic trees

### Phase 4: Supplementary MLST Analysis (Optional)

12. **MLST Loci Extraction** – Extract 7 marker loci (ITS, GAPDH, GS, TUB2, HIS-3, CHS-1, ACT)
13. **MLST Alignment & Analysis** – Generate single-gene and concatenated trees

### Phase 5: Post-Processing (Optional)

14. **Flexible Locus Tagging** – Advanced renaming for specific downstream tools

## Current Implementation Status

### ✓ IMPLEMENTED

- [x] Quality-based filtering (optional, 00_filter-sequences.py)
- [x] Gene annotation (Augustus v3.5.0, 01_augustus-annotation.sh)
- [x] Protein/header renaming (02_locus-tag-rename.sh)
- [x] FASTA sequence extraction (built into 01_augustus-annotation.sh)
- [x] **Ortholog clustering** (OrthoFinder v3.0, 06_orthogroup-clustering.sh) – **NEW**
- [x] Multiple sequence alignment (MAFFT v7.525, 04_msa-gblocks.sh)
- [x] Alignment refinement (Gblocks v0.91, 04_msa-gblocks.sh)
- [x] **Alignment concatenation** (AMAS, 07_concatenate-alignments.sh) – **NEW**
- [x] **Phylogenetic inference** (RAxML, MrBayes, FastTree, 08_phylogenomic-inference.sh) – **NEW**
- [x] Flexible locus tagging (optional post-processing, 05_flexible-locus-tag.sh)

### ✓ CRITICAL PIPELINE COMPLETE

**All critical steps now implemented!** The pipeline is complete from gene prediction through phylogenetic tree construction.

### ⚠️ OPTIONAL/SUPPLEMENTARY

- [ ] Assembly quality verification (BUSCO v3.1, QUAST v5.0.2)
- [ ] MLST analysis workflow
- [ ] MEGA phylogenetic platform integration
- [ ] Advanced tree comparison metrics

## Dependencies (Tool Versions from Paper)

| Tool | Version | Category | Required | Installation |
|------|---------|----------|----------|--------------|
| Augustus | 3.5.0 | Gene prediction | ✓ Yes | http://augustus.busco.org/ |
| MAFFT | 7.525 | Multiple alignment | ✓ Yes | `brew install mafft` or compile |
| Gblocks | 0.91 | Alignment refinement | ✓ Yes | http://molevol.cmima.csic.es/castresana/Gblocks/ |
| OrthoFinder | 3.0 | Ortholog clustering | ✓ Critical | `pip install orthofinder` |
| RAxML | 8.2.7 | Maximum likelihood | ✓ Critical | Compile from source |
| MrBayes | 3.6.2 | Bayesian inference | ✓ Critical | http://nbisweden.github.io/MrBayes/ |
| FastTree | 2.1.11 | Approximate ML | ✓ Recommended | Compile from source |
| MEGA | 11 | Phylogenetic platform | ⚠️ Optional | http://www.megasoftware.net/ |
| AMAS | Latest | Alignment QC | ⚠️ Optional | https://github.com/marekborowiec/AMAS |
| BUSCO | 3.1 | Assembly QC | ⚠️ Optional | `conda install busco` |
| QUAST | 5.0.2 | Assembly metrics | ⚠️ Optional | `conda install quast` |
| Perl | 5.x | Scripting | ✓ Built-in | Pre-installed |
| Python | 3.6+ | Scripting | ✓ Built-in | Pre-installed |
| BioPython | Latest | Python library | ✓ Required | `pip install biopython` |


## Directory Structure

```
colletotrichum-phylogenomics-pipeline/
├── 00_filter-sequences.py              # Phase 1, Step 0 (Optional): Quality filtering
├── 01_augustus-annotation.sh           # Phase 1, Step 1: Gene prediction & protein extraction (Augustus v3.5.0)
├── 02_locus-tag-rename.sh              # Phase 1, Step 2: Header standardization
├── 04_msa-gblocks.sh                   # Phase 3, Step 4: MSA + alignment refinement (MAFFT + Gblocks)
├── 05_flexible-locus-tag.sh            # Phase 5, Step 7 (Optional): Advanced locus tag renaming
├── 06_orthogroup-clustering.sh         # Phase 2, Step 3: OrthoFinder clustering
├── 07_concatenate-alignments.sh        # Phase 4, Step 5: AMAS alignment concatenation
├── 08_phylogenomic-inference.sh        # Phase 4, Step 6: Phylogenetic tree construction (RAxML/MrBayes/FastTree)
├── README.md                           # This file
├── paper_inventory.md                  # Complete mapping of paper methodology to scripts
├── requirements.txt                    # Python dependencies
├── environment.yml                     # Conda environment
├── LICENSE                             # MIT License
├── .gitignore                          # Git exclusions
├── config/
│   └── config.yaml                     # Configuration (paths, parameters)
├── scripts/
│   └── filter_sequences.py             # Helper script for sequence filtering
└── data/
    └── (user-provided assembled genomes)
```

**See [paper_inventory.md](paper_inventory.md) for detailed mapping of each paper step to corresponding scripts.**

## Installation

1. Clone this repository:
   ```bash
   git clone https://github.com/yourusername/colletotrichum-phylogenomics.git
   cd colletotrichum-phylogenomics
   ```

2. Install external dependencies. On macOS:
   ```bash
   # MAFFT (multiple alignment)
   brew install mafft
   
   # Augustus (gene prediction) - compile from source
   # Download from: http://augustus.busco.org/
   
   # Gblocks (alignment refinement) - download binary
   # From: http://molevol.cmima.csic.es/castresana/Gblocks/
   
   # OrthoFinder (ortholog clustering)
   conda install -c bioconda orthofinder
   
   # Phylogenetic tools (RAxML, MrBayes, FastTree)
   # See: https://github.com/stamatak/standard-RAxML
   # See: http://nbisweden.github.io/MrBayes/
   ```

3. Install Python dependencies:
   ```bash
   pip install -r requirements.txt
   ```
   
   Or use Conda with environment file:
   ```bash
   conda env create -f environment.yml
   conda activate fungal-phylogenomics
   ```

### Runtime Inputs (Interactive Prompts)

All scripts collect filesystem paths interactively at runtime. When you run any script, you will be prompted to enter the paths to tools and data directories on your system. **No need to edit scripts directly.**

| Script | Variable | Description |
|--------|----------|-------------|
| 00_filter-sequences.py | input_file | FASTA file to filter |
| 00_filter-sequences.py | cov_min, cov_max | Coverage range thresholds |
| 00_filter-sequences.py | len_min | Minimum sequence length threshold |
| 00_filter-sequences.py | output_prefix | Prefix for output .good.fasta and .bad.fasta files |
| 01_augustus-annotation.sh | GENOME_DIR | Directory containing assembled genomes (*.fasta) |
| 01_augustus-annotation.sh | AUGUSTUS_BIN | Path to Augustus binary executable |
| 01_augustus-annotation.sh | GETANNOFASTA_SCRIPT | Path to getAnnoFasta.pl Perl script |
| 02_locus-tag-rename.sh | INPUT_DIR | Directory containing FASTA files to rename |
| 04_msa-gblocks.sh | ORTHOGROUP_DIR | Directory containing OG*.fa orthogroup files |
| 04_msa-gblocks.sh | MAFFT_BIN | Path to MAFFT binary executable |
| 04_msa-gblocks.sh | GBLOCKS_BIN | Path to Gblocks binary executable |
| 05_flexible-locus-tag.sh | INPUT_DIR | Directory containing FASTA files to rename |
| 05_flexible-locus-tag.sh | FILE_EXTENSION | File extension to process (e.g., fasta, aa) |
| 06_orthogroup-clustering.sh | input_dir | Directory containing *.aa protein sequence files |
| 07_concatenate-alignments.sh | input_dir | Directory containing trimmed alignment files (*.fasta) |
| 08_phylogenomic-inference.sh | alignment_file | Path to concatenated alignment file (FASTA format) |

## Usage

### Complete Workflow

Follow these steps in order. **All steps are critical for complete phylogenomic analysis:**

```bash
# ==================== PHASE 1: Gene Prediction & Header Standardization ====================

# Step 0 (Optional): Filter sequences by contamination/coverage (Python/BioPython)
python 00_filter-sequences.py
# Input:  Sequence FASTA files (if pre-filtering needed)
# Output: .good.fasta and .bad.fasta files
# Notes:  Run before Step 1 only if quality filtering is needed

# Step 1: Annotate genes with Augustus (Augustus v3.5.0)
./01_augustus-annotation.sh
# Input:  Directory containing assembled genomes (*.fasta)
# Output: GFF/, AA/, CODINSEQ/ directories with annotations and protein sequences (.aa)

# Step 2: Standardize protein headers (Bash/awk)
./02_locus-tag-rename.sh
# Input:  Protein sequences from Step 1 (*.aa files)
# Output: Renamed sequences with standardized LocusTag format

# ==================== PHASE 2: Ortholog Clustering ====================

# Step 3: Cluster orthologs with OrthoFinder (OrthoFinder v3.0)
./06_orthogroup-clustering.sh
# Input:  Directory containing standardized *.aa protein sequence files from Step 2
# Output: OrthoFinder results + OG*.fa files (ortholog groups)
# Notes:  Identifies single-copy orthologs for phylogenomics

# ==================== PHASE 3: Multiple Sequence Alignment ====================

# Step 4: Align single-copy orthologs & refine (MAFFT v7.525 + Gblocks v0.91)
./04_msa-gblocks.sh
# Input:  OG*.fa files (ortholog groups from Step 3)
# Output: Refined aligned sequences in final_output/
# Notes:  Individual alignments ready for concatenation

# ==================== PHASE 4: Phylogenomic Dataset Preparation ====================

# Step 5: Concatenate alignments (AMAS)
./07_concatenate-alignments.sh
# Input:  Directory with refined alignment files (*.fasta from Step 4)
# Output: Concatenated alignment + partition file + statistics

# Step 6: Construct phylogenetic trees (RAxML v8.2.7 / MrBayes v3.6.2 / FastTree v2.1.11)
./08_phylogenomic-inference.sh
# Input:  Concatenated alignment from Step 5
# Output: Phylogenetic trees with bootstrap/posterior probability support
# Notes:  Methods available: RAxML (ML), MrBayes (Bayesian), FastTree (Approximate ML)

# ==================== PHASE 5: Post-Processing (Optional) ====================

# Step 7 (Optional): Advanced locus tag renaming (Bash/awk)
./05_flexible-locus-tag.sh
# Input:  FASTA files with headers to rename
# Output: FASTA files with custom locus tags
# Notes:  More flexible than Step 2; for specific downstream tool requirements
```

### Recommended Workflow for First-Time Users

```bash
# 1. Prepare your data
mkdir data/
cp /path/to/assembled/genomes/*.fasta data/

# 2a. Optional: Pre-filtering for contamination/coverage
# python 00_filter-sequences.py
# (Only if you have quality metadata in sequence headers)

# 2b. Run gene prediction and standardization
./01_augustus-annotation.sh         # Point to data/ directory when prompted
./02_locus-tag-rename.sh             # Standardize headers

# 3. Run OrthoFinder clustering
./06_orthogroup-clustering.sh
# Input: AA/ directory with *.aa protein files
# Output: OG*.fa files ready for alignment

# 4. Align orthogroups and refine alignments
./04_msa-gblocks.sh
# Input: current directory with OG*.fa files
# Output: final_output/ with refined alignments

# 5. Concatenate alignments for phylogenomics
./07_concatenate-alignments.sh
# Input: final_output/ (or directory with *.fasta alignments)
# Output: concatenated_alignment.fasta + partitions.txt

# 6. Build phylogenetic trees
./08_phylogenomic-inference.sh
# Input: concatenated_alignment.fasta
# Choose methods: 1 (RAxML), 2 (MrBayes), 3 (FastTree), or 4 (all)
# Output: trees/ directory with results from selected methods

# 7. Optional: Advanced post-processing
# ./05_flexible-locus-tag.sh
# (Use if you need custom renaming for specific tools)
```

## Input/Output Specifications

### Input Requirements

**Starting Material:** Assembled fungal genomes

- **Format:** FASTA (.fasta or .fa extension)
- **File size:** Typically 40-60 Mb per isolate (as per Menicucci et al.)
- **Expected number:** 2+ genomes (minimum for comparative analysis); 18+ recommended for phylogenomics
- **Naming:** Simple filenames without special characters (e.g., `isolate_05155.fasta`, `strain_H3.fasta`)

**Pre-requisites for input genomes:**
- Already assembled (SPAdes v3.15.1 or equivalent)
- Quality checked (BUSCO completeness ≥ 91.5%, as per paper)
- Contigs merged or consolidated to single FASTA file per genome

**If starting from raw reads:** Follow upstream pipeline (see Supplementary Methods)

### Output Files by Phase

| Phase | Step | Tool | Output Files | Format |
|-------|------|------|--------------|--------|
| 1 | Augustus | Gene prediction | `*.augustus.gff`, `*.augustus.aa`, `*.augustus.codingseq` | GFF3 + FASTA |
| 1 | Header rename | Standardization | `*_renamed.aa`, `*_renamed.codingseq` | FASTA |
| 1 | Extract FASTA | Annotation | `*.fasta` | FASTA |
| 1 | Filter (optional) | Quality control | `*.good.fasta`, `*.bad.fasta` | FASTA |
| 2 | OrthoFinder | Clustering | `OG*.fa` | FASTA (ortholog groups) |
| 2 | MAFFT | Alignment | `*_AL.fa` | FASTA (aligned) |
| 2 | Gblocks | Refinement | `*_AL.fa-gb` | FASTA (trimmed aligned) |
| 3 | Concatenation | Concatenation | `concatenated_alignment.fa` | FASTA |
| 3 | Phylogenetics | Tree inference | `*.treefile`, `*.txt`, `*.phy` | Tree formats |

## Configuration

### Interactive Path Input

**All paths are entered interactively when each script runs.** When you execute a script, it will prompt you for the paths to tools and data directories. Simply enter the correct path on your system and press Enter.

Example:
```
$ ./01_augustus-annotation.sh
Enter directory containing assembled genomes (*.fasta): /path/to/genomes/
Enter path to Augustus binary (e.g., /opt/augustus/bin/augustus): /usr/local/bin/augustus
Enter path to getAnnoFasta.pl script: /usr/local/Augustus/scripts/getAnnoFasta.pl
```

### Modify Augustus Species Model

Default species model: **Colletotrichum_lupini**

To use a different organism, when running `01_augustus-annotation.sh`, the script uses the species model internally. To change it:

1. Edit line in `01_augustus-annotation.sh`: `--species=Colletotrichum_lupini` 
2. Replace with your desired species model (e.g., `--species=YOUR_ORGANISM_NAME`)

**Available species:** Run `augustus --species=help` to list installed models.

### Tool Binary Locations

Each script detects and validates tool paths at runtime. Ensure the following tools are installed and accessible:

- **Augustus** – Gene prediction (http://augustus.busco.org/)
- **MAFFT** – Multiple sequence alignment (installed via `brew install mafft` or from source)
- **Gblocks** – Alignment refinement (http://molevol.cmima.csic.es/castresana/Gblocks/)
- **OrthoFinder** – Ortholog clustering (installed via `pip install orthofinder`)
- **RAxML, MrBayes, FastTree** – Phylogenetic inference tools

## Implementation Summary: Complete Pipeline

### ✅ Pipeline Complete (May 6, 2026)

All critical steps now implemented:

#### ✓ Step 0 (Optional): Quality Filtering (00_filter-sequences.py)
- **Tool:** BioPython
- **Function:** Filters sequences by contamination coverage and length
- **Output:** .good.fasta and .bad.fasta files
- **Features:** Interactive prompts for coverage thresholds and length filtering
- **Usage:** Run before Step 1 if pre-filtering is needed

#### ✓ Step 3: OrthoFinder Clustering (06_orthogroup-clustering.sh)
- **Tool:** OrthoFinder v3.0
- **Function:** Clusters amino acid sequences into orthologous groups
- **Output:** OG*.fa files + single-copy ortholog identification
- **Features:** Automatic genome counting, single-copy filtering, statistics

#### ✓ Step 5: Alignment Concatenation (07_concatenate-alignments.sh)
- **Tool:** AMAS (Alignment Manipulation and Summary)
- **Function:** Concatenates individual alignments into master dataset
- **Output:** concatenated_alignment.fasta + partitions.txt + statistics
- **Features:** AMAS quality metrics, partition file for RAxML/MrBayes
- **Alternative to:** Geneious Prime (open-source replacement)

#### ✓ Step 6: Phylogenetic Inference (08_phylogenomic-inference.sh)
- **Tools:** RAxML, MrBayes, FastTree (MEGA optional)
- **Function:** Constructs phylogenetic trees using multiple methods
- **Output:** Tree files + bootstrap/posterior probability support
- **Features:** 
  - RAxML: GTR CAT model, 1,000 bootstraps
  - MrBayes: 4 chains, 1,000,000 generations, 25% burn-in
  - FastTree: Approximate ML for comparison
  - Interactive method selection

### Installation Requirements

```bash
# All required phylogenetic tools
conda install -c bioconda orthofinder raxml mrbayes fasttree

# AMAS for alignment processing
pip install amas

# MEGA (optional, GUI-based)
# Download from: http://www.megasoftware.net/
```

### Upstream Steps (Optional)

These steps are recommended if starting from raw sequencing data:

1. **Quality Control** – FastQC v0.12.1 (assess read quality)
2. **Trimming** – Trimmomatic v0.33 (remove adapters, low-quality bases)
3. **Merging** – FLASH v1.2.11 (merge overlapping paired-end reads)
4. **Assembly** – SPAdes v3.15.1 (assemble trimmed reads into contigs)
5. **Assembly QC** – BUSCO v3.1 (validate assembly completeness)

**Current status:** Not implemented (assumes user provides pre-assembled genomes)

## Troubleshooting

### Common Issues

**Error: "ERROR: Path not found: [path]"**
- **Cause:** The path entered at the interactive prompt does not exist on this system
- **Solution:** 
  1. Verify the path exists: `ls -la [path]`
  2. Re-run the script and enter the correct path
  3. Use full absolute paths (not relative paths like `~/` or `./`)

**Error: "Augustus binary not found"**
- **Cause:** Augustus is not installed or the path entered is incorrect
- **Solution:** 
  1. Install Augustus from http://augustus.busco.org/
  2. Check: `which augustus` or `augustus --version`
  3. Re-run the script with correct path

**Error: "MAFFT command not found"**
- **Cause:** MAFFT is not installed or not in PATH
- **Solution:** 
  1. Install MAFFT: `brew install mafft` (macOS) or compile from source
  2. Check: `which mafft` or `mafft --version`
  3. Re-run the script with correct path

**Error: "OG* files not found"**
- **Cause:** OrthoFinder clustering step not completed successfully
- **Solution:** 
  1. Run `./06_orthogroup-clustering.sh` and provide the correct input directory
  2. Check `orthofinder_results/` directory for output
  3. Verify: `ls -la OG*.fa` should show ortholog group files

**Error: "No phylogenetic tools found"**
- **Cause:** Required tools (RAxML, MrBayes, FastTree) not installed
- **Solution:** 
  1. Install tools: `conda install -c bioconda raxml mrbayes fasttree`
  2. Check: `which raxml`, `which mb`, `which FastTree`
  3. Re-run the script

**Error: "AMAS not found"**
- **Cause:** AMAS alignment processing tool not installed
- **Solution:** 
  1. Install AMAS: `pip install amas` or `conda install -c bioconda amas`
  2. Check: `python3 -m amas --help`
  3. Re-run the script

### Performance Optimization

- **Parallelize scripts:** Modify loops to run multiple jobs simultaneously (GNU Parallel, xargs)
- **Use MAFFT `--auto`:** Already implemented; automatically selects best alignment strategy
- **Reduce Gblocks stringency:** Edit `-g` parameter in `04_msa-gblocks.sh` for larger datasets
- **Increase MrBayes chains:** More chains = more reliable posterior probabilities (trade-off with runtime)

## Supplementary Methods: Pre-Assembly Pipeline

If starting from raw Illumina reads (not recommended for this pipeline, but documented for reference):

```bash
# 1. Quality control
fastqc reads_R1.fastq.gz reads_R2.fastq.gz

# 2. Trimming and adapter removal
trimmomatic PE -threads 16 reads_R1.fastq.gz reads_R2.fastq.gz \
    trimmed_R1_paired.fastq.gz trimmed_R1_unpaired.fastq.gz \
    trimmed_R2_paired.fastq.gz trimmed_R2_unpaired.fastq.gz \
    ILLUMINACLIP:adapters.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36

# 3. Merge overlapping reads
flash trimmed_R1_paired.fastq.gz trimmed_R2_paired.fastq.gz \
    -o merged_reads

# 4. Assemble with SPAdes
spades.py -1 trimmed_R1_paired.fastq.gz -2 trimmed_R2_paired.fastq.gz \
    -s merged_reads.extendedFrags.fastq.gz -o spades_output/

# 5. Check assembly quality
busco -i spades_output/contigs.fasta -l sordariomycetes_odb10 -m genome
quast.py spades_output/contigs.fasta -o quast_output/

# Output: Assembled genome ready for 00_filter-sequences.py (optional) or 01_augustus-annotation.sh
```

## License

This project is licensed under the MIT License. See [LICENSE](LICENSE) file for details.

## Citation & Attribution

**Pipeline Paper:**
Menicucci et al. (2025). "Can whole genome sequencing resolve taxonomic ambiguities in fungi? The case study of Colletotrichum associated with ferns." *Frontiers in Fungal Biology*, 6:1540469. https://doi.org/10.3389/ffunb.2025.1540469

**If you use this pipeline, please cite:**
1. Menicucci et al. (2025) – the original paper
2. Each tool used with their respective publications

## Support & Contributing

For issues, questions, or feature requests:

1. **Documentation:** Check [paper_inventory.md](paper_inventory.md) for detailed step mapping
2. **Scripts:** Ensure all external dependencies are installed (see Dependencies section)
3. **Paths:** Update tool binary paths in each script to match your system
4. **Contributing:** Submit pull requests or issues to improve the pipeline

## Development Roadmap

### Completed (May 6, 2026)
- [x] Implement `06_orthogroup-clustering.sh` (OrthoFinder v3.0)
- [x] Implement `07_concatenate-alignments.sh` (AMAS alignment concatenation)
- [x] Implement `08_phylogenomic-inference.sh` (RAxML, MrBayes, FastTree)
- [x] Reorganize script numbering (00-08 sequential)

### In Progress / Planned
- [ ] Add MEGA integration to `08_phylogenomic-inference.sh` (GUI-based)
- [ ] Add Snakemake workflow (automated DAG execution)
- [ ] Create Docker container for reproducibility
- [ ] Add MLST supplementary pipeline (`10_mlst-analysis.sh`)
- [ ] Add tree comparison metrics (Shimodaira-Hasegawa test)
- [ ] Add tree visualization tools (FigTree integration, iTOL export)
- [ ] Add phylogenetic tree rooting and clade annotation
- [ ] Create interactive workflow tutorial with example data

## References

**Primary Publication:**
- Menicucci et al. (2025). Can whole genome sequencing resolve taxonomic ambiguities in fungi? The case study of *Colletotrichum* associated with ferns. *Frontiers in Fungal Biology*, 6:1540469. https://doi.org/10.3389/ffunb.2025.1540469

**Tool References:**
- Augustus: Stanke & Waack (2003); Hoff et al. (2019)
- MAFFT: Katoh & Standley (2013)
- Gblocks: Castresana (2000)
- OrthoFinder: Emms & Kelly (2019)
- RAxML: Stamatakis (2014)
- MrBayes: Ronquist & Huelsenbeck (2003)
- FastTree: Price et al. (2010)

**Online Resources:**
- Augustus: http://augustus.busco.org/
- MAFFT: https://mafft.cbrc.jp/alignment/software/
- Gblocks: http://molevol.cmima.csic.es/castresana/Gblocks/
- OrthoFinder: https://github.com/davidemms/OrthoFinder
- BioPython: https://biopython.org/
