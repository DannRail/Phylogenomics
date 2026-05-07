# Phylogenomic Annotation Pipeline

A comprehensive bioinformatics pipeline for fungal genome annotation and phylogenomic analysis, based on the methodology from Menicucci et al. (2025). This pipeline processes assembled fungal genomes through gene prediction, ortholog clustering, multiple sequence alignment, and phylogenetic tree construction.

## Citation

- **Paper:** Can whole genome sequencing resolve taxonomic ambiguities in fungi? The case study of Colletotrichum associated with ferns
- **Authors:** Menicucci et al.
- **Journal:** Frontiers in Fungal Biology
- **Volume:** 6, Article 1540469
- **Date:** 28 February 2025
- **DOI:** [https://doi.org/10.3389/ffunb.2025.1540469](https://doi.org/10.3389/ffunb.2025.1540469)

## Starting Point

- **Input Data Type:** Assembled fungal genomes (FASTA format)
- **Typical Source:** Whole genome sequencing data (Illumina NovaSeq 6000, 150 bp paired-end) assembled using SPAdes v3.15.1 or equivalent
- **Expected Input Files:** `*.fasta` or `*.fa` files (one per isolate)

> **NOTE:** This pipeline assumes genomes are already assembled and quality-checked (BUSCO, QUAST).

## Pipeline Overview

This pipeline implements the complete phylogenomic workflow from assembled genomes to phylogenetic trees. Following Menicucci et al. (2025), it consists of the following phases:

### Phase 1: Gene Prediction & Protein Extraction

- Gene Annotation (Augustus v3.5.0) -- Predict genes from assembled genomes
- Protein Extraction (getAnnoFasta.pl) -- Extract amino acid sequences from GFF output
- Header Standardization -- Reformat protein identifiers for downstream analysis

### Phase 2: Ortholog Clustering & Alignment

- Ortholog Clustering (OrthoFinder v3.0) -- Identify orthologous protein families across isolates the dataset. 6. Single-Copy Orthologs Sequences will be used from this point on.
- Multiple Sequence Alignment (MAFFT v7.525) -- Align Single-Copy Orthologs Sequences
- Alignment Refinement (Gblocks v0.91) -- Remove poorly aligned regions

### Phase 3: Phylogenomic Analysis

- Alignment Concatenation (AMAS) -- Concatenate single-copy alignments into master dataset
- Phylogenetic Inference (RAxML, MrBayes, FastTree, MEGA)
- Tree Construction & Comparison -- Generate and compare phylogenetic trees

### Phase 4: Supplementary MLST Analysis (Optional)

- MLST Loci Extraction -- Extract 7-12 marker loci (i.e. ITS, GAPDH, GS, TUB2, HIS-3, CHS-1, ACT)
- MLST Alignment & Analysis -- Generate single-gene and concatenated trees

## Dependencies (Tool Versions from Paper)

| Tool | Version | Category | Required | Installation |
|------|---------|----------|----------|--------------|
| Augustus | 3.5.0 | Gene prediction | Yes | [http://augustus.busco.org/](http://augustus.busco.org/) |
| MAFFT | 7.525 | Multiple alignment | Yes | [https://github.com/GSLBiotech/mafft](https://github.com/GSLBiotech/mafft) |
| Gblocks | 0.91 | Alignment refinement | Yes | [http://molevol.cmima.csic.es/castresana/Gblocks/](http://molevol.cmima.csic.es/castresana/Gblocks/) |
| OrthoFinder | 3.0 | Ortholog clustering | Critical | [https://github.com/davidemms/OrthoFinder](https://github.com/davidemms/OrthoFinder) |
| RAxML | 8.2.7 | Maximum likelihood | Critical | Compile from source |
| MrBayes | 3.6.2 | Bayesian inference | Critical | [http://nbisweden.github.io/MrBayes/](http://nbisweden.github.io/MrBayes/) |
| FastTree | 2.1.11 | Approximate ML | Recommended | Compile from source |
| MEGA | 11 | Phylogenetic platform | Optional | [http://www.megasoftware.net/](http://www.megasoftware.net/) |
| AMAS | Latest | Alignment QC | Optional | [https://github.com/marekborowiec/AMAS](https://github.com/marekborowiec/AMAS) |
| BUSCO | 3.1 | Assembly QC | Optional | `conda install busco` |
| QUAST | 5.0.2 | Assembly metrics | Optional | `conda install quast` |
| Perl | 5.x | Scripting | Built-in | Pre-installed |
| Python | 3.6+ | Scripting | Built-in | Pre-installed |
| BioPython | Latest | Python library | Required | `pip install biopython` |

## Directory Structure

```bash
Phylogenomics-pipeline/
├── 01_augustus-annotation.sh           # Phase 1, Step 1: Gene prediction & protein extraction (Augustus v3.5.0)
├── 02_locus-tag-rename.sh              # Phase 1, Step 2: Header standardization
├── 02_1_flexible-locus-tag_rename.sh   # Alternative script that prompt for the extension of the input file to Phase 1, Step 2: Advanced locus tag renaming
├── 03_orthogroup-clustering.sh         # Phase 2, Step 3: OrthoFinder clustering
├── 04_msa-gblocks.sh                   # Phase 3, Step 4: MSA + alignment refinement (MAFFT + Gblocks)
├── 05_concatenate-alignments.sh        # Phase 4, Step 5: AMAS alignment concatenation
├── 06_phylogenomic-inference.sh        # Phase 4, Step 6: Phylogenetic tree construction (RAxML/MrBayes/FastTree)
├── README.md                           # This file
├── requirements.txt                    # Python dependencies
├── environment.yml                     # Conda environment
├── LICENSE                             # MIT License
├── .gitignore                          # Git exclusions
├── config/
│   └── config.yaml                     # Configuration (paths, parameters)
├── scripts/
│   └── filter_sequences.py             # Helper script for sequence filtering
└── data/
    └── (test-data)
```

## Runtime Inputs (Interactive Prompts)

All scripts collect filesystem paths interactively at runtime. When you run any script, you will be prompted to enter the paths to tools and data directories on your system. No need to edit scripts directly.

| Script | Variable | Description |
|--------|----------|-------------|
| `01_augustus-annotation.sh` | `GENOME_DIR` | Directory containing assembled genomes (`*.fasta`) |
| `01_augustus-annotation.sh` | `AUGUSTUS_BIN` | Path to Augustus binary executable |
| `01_augustus-annotation.sh` | `GETANNOFASTA_SCRIPT` | Path to getAnnoFasta.pl Perl script |
| `02_locus-tag-rename.sh` | `INPUT_DIR` | Directory containing FASTA files to rename |
| `02_1_flexible-locus-tag.sh` | `FILE_EXTENSION` | File extension to process (e.g., fasta, aa) |
| `02_1_flexible-locus-tag.sh` | `INPUT_DIR` | Directory containing FASTA files to rename |
| `03_orthogroup-clustering.sh` | `input_dir` | Directory containing `*.aa` protein sequence files |
| `04_msa-gblocks.sh` | `ORTHOGROUP_DIR` | Directory containing `OG*.fa` orthogroup files |
| `04_msa-gblocks.sh` | `MAFFT_BIN` | Path to MAFFT binary executable |
| `04_msa-gblocks.sh` | `GBLOCKS_BIN` | Path to Gblocks binary executable |
| `05_concatenate-alignments.sh` | `input_dir` | Directory containing trimmed alignment files (`*.fasta`) |
| `06_phylogenomic-inference.sh` | `alignment_file` | Path to concatenated alignment file (FASTA format) |

## Usage

### Complete Workflow

Follow these steps in order. All steps are critical for complete phylogenomic analysis:

```bash
# ==================== PHASE 1: Gene Prediction & Header Standardization ====================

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
./03_orthogroup-clustering.sh
# Input:  Directory containing standardized *.aa protein sequence files from Step 2
# Output: OrthoFinder results + Directory containing Single Copy Orthologues (OG*.fa files)
# Notes:  Identifies single-copy orthologs for phylogenomics

# ==================== PHASE 3: Multiple Sequence Alignment ====================

# Step 4: Align single-copy orthologs & refine (MAFFT v7.525 + Gblocks v0.91)
./04_msa-gblocks.sh
# Input:  OG*.fa files (ortholog groups from Step 3)
# Output: Refined aligned sequences in final_output/
# Notes:  Individual alignments ready for concatenation

# ==================== PHASE 4: Phylogenomic Dataset Preparation ====================

# Step 5: Concatenate alignments (AMAS)
./05_concatenate-alignments.sh
# Input:  Directory with refined alignment files (*.fasta from Step 4)
# Output: Concatenated alignment + partition file + statistics

# Step 6: Construct phylogenetic trees (RAxML v8.2.7 / MrBayes v3.6.2 / FastTree v2.1.11)
./06_phylogenomic-inference.sh
# Input:  Concatenated alignment from Step 5
# Output: Phylogenetic trees with bootstrap/posterior probability support
# Notes:  Methods available: RAxML (ML), MrBayes (Bayesian), FastTree (Approximate ML)
```

### Recommended Workflow for First-Time Users

```bash
# 1. Prepare your data
mkdir data/
cp /path/to/assembled/genomes/*.fasta data/

# 2. Run gene prediction and standardization
./01_augustus-annotation.sh         # Point to data/ directory when prompted
./02_locus-tag-rename.sh             # Standardize headers

# 3. Run OrthoFinder clustering
./03_orthogroup-clustering.sh
# Input: AA/ directory with *.aa protein files
# Output: OG*.fa files ready for alignment

# 4. Align orthogroups and refine alignments
./04_msa-gblocks.sh
# Input: current directory with OG*.fa files
# Output: final_output/ with refined alignments

# 5. Concatenate alignments for phylogenomics
./05_concatenate-alignments.sh
# Input: final_output/ (or directory with *.fasta alignments)
# Output: concatenated_alignment.fasta + partitions.txt

# 6. Build phylogenetic trees
./06_phylogenomic-inference.sh
# Input: concatenated_alignment.fasta
# Choose methods: 1 (RAxML), 2 (MrBayes), 3 (FastTree), or 4 (all)
# Output: trees/ directory with results from selected methods
```

## Output Files by Phase

| Phase | Step | Tool | Output Files | Format |
|-------|------|------|--------------|--------|
| 1 | Augustus | Gene prediction | `*.augustus.gff`, `*.augustus.aa`, `*.augustus.codingseq` | GFF3 + FASTA |
| 1 | Header rename | Standardization | `*_renamed.aa`, `*_renamed.codingseq` | FASTA |
| 1 | Extract FASTA | Annotation | `*.fasta` | FASTA |
| 2 | OrthoFinder | Clustering | `OG*.fa` | FASTA (ortholog groups) |
| 2 | MAFFT | Alignment | `*_AL.fa` | FASTA (aligned) |
| 2 | Gblocks | Refinement | `*_AL.fa-gb` | FASTA (trimmed aligned) |
| 3 | Concatenation | Concatenation | `concatenated_alignment.fa` | FASTA |
| 3 | Phylogenetics | Tree inference | `*.treefile`, `*.txt`, `*.phy` | Tree formats |

## Configuration

### Interactive Path Input

All paths are entered interactively when each script runs. When you execute a script, it will prompt you for the paths to tools and data directories. Simply enter the correct path on your system and press Enter.

**Example:**

```bash
$ ./01_augustus-annotation.sh
Enter directory containing assembled genomes (*.fasta): /path/to/genomes/
Enter path to Augustus binary (e.g., /opt/augustus/bin/augustus): /usr/local/bin/augustus
Enter path to getAnnoFasta.pl script: /usr/local/Augustus/scripts/getAnnoFasta.pl
```

### Modify Augustus Species Model

Default species model: `Colletotrichum_lupini`

To use a different organism, when running `01_augustus-annotation.sh`, the script uses the species model internally. To change it:

- Edit line in `01_augustus-annotation.sh`: `--species=Colletotrichum_lupini`
- Replace with your desired species model (e.g., `--species=YOUR_ORGANISM_NAME`)
- Available species: Run `augustus --species=help` to list installed models.

### Tool Binary Locations

Each script detects and validates tool paths at runtime. Ensure the following tools are installed and accessible:

- **Augustus** -- Gene prediction ([http://augustus.busco.org/](http://augustus.busco.org/))
- **MAFFT** -- Multiple sequence alignment (installed via `brew install mafft` or from source)
- **Gblocks** -- Alignment refinement ([http://molevol.cmima.csic.es/castresana/Gblocks/](http://molevol.cmima.csic.es/castresana/Gblocks/))
- **OrthoFinder** -- Ortholog clustering (installed via `pip install orthofinder`)
- **RAxML, MrBayes, FastTree** -- Phylogenetic inference tools

## Supplementary Methods: Pre-Assembly Pipeline

If starting from raw Illumina reads (documented for reference):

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
busco -i spades_output/scaffolds.fasta -l fungi_odb10 -m genome
quast.py spades_output/contigs.fasta -o quast_output/

# Output: Assembled genome ready for 01_augustus-annotation.sh
```

## License

This project is licensed under the MIT License. See [LICENSE](LICENSE) file for details.

## Citation & Attribution

Pipeline Paper: Menicucci et al. (2025). "Can whole genome sequencing resolve taxonomic ambiguities in fungi? The case study of Colletotrichum associated with ferns." Frontiers in Fungal Biology, 6:1540469. [https://doi.org/10.3389/ffunb.2025.1540469](https://doi.org/10.3389/ffunb.2025.1540469)

If you use this pipeline, please cite:

- Menicucci et al. (2025) -- the original paper
- Each tool used with their respective publications

## Support & Contributing

For issues, questions, or feature requests:

- **Documentation:** Check [paper_inventory.md](paper_inventory.md) for detailed step mapping
- **Scripts:** Ensure all external dependencies are installed (see Dependencies section)
- **Paths:** Update tool binary paths in each script to match your system
- **Contributing:** Submit pull requests or issues to improve the pipeline

## References

### Primary Publication

Menicucci et al. (2025). Can whole genome sequencing resolve taxonomic ambiguities in fungi? The case study of Colletotrichum associated with ferns. *Frontiers in Fungal Biology*, 6:1540469. [https://doi.org/10.3389/ffunb.2025.1540469](https://doi.org/10.3389/ffunb.2025.1540469)

### Tool References

- **Augustus:** [http://augustus.busco.org/](http://augustus.busco.org/)
- **MAFFT:** [https://mafft.cbrc.jp/alignment/software/](https://mafft.cbrc.jp/alignment/software/)
- **Gblocks:** [http://molevol.cmima.csic.es/castresana/Gblocks/](http://molevol.cmima.csic.es/castresana/Gblocks/)
- **OrthoFinder:** [https://github.com/davidemms/OrthoFinder](https://github.com/davidemms/OrthoFinder)
- **RAxML:** [https://cme.h-its.org/exelixis/web/software/raxml/](https://cme.h-its.org/exelixis/web/software/raxml/)
- **MrBayes:** [https://github.com/NBISweden/MrBayes](https://github.com/NBISweden/MrBayes)
- **FastTree:** [https://morgannprice.github.io/fasttree/](https://morgannprice.github.io/fasttree/)
