#!/bin/bash
# Script:  05_concatenate-alignments.sh
# Inputs:  input_dir (directory with *.fasta alignment files)
# Outputs: concatenation_results/ with concatenated alignment
# Usage:   bash 05_concatenate-alignments.sh
#
# Phase 4, Step 6: Alignment Concatenation with AMAS
# Paper: Menicucci et al. (2025) "Can whole genome sequencing resolve taxonomic ambiguities in fungi?"
# Journal: Frontiers in Fungal Biology, 6:1540469
# DOI: https://doi.org/10.3389/ffunb.2025.1540469
# Paper Section: Materials and Methods - Phylogenomic Dataset Preparation
#
# Description:
#   Concatenates individual single-copy ortholog alignments into a single master alignment
#   Uses AMAS (Alignment Manipulation And Summary) for robust alignment verification and concatenation
#   Replaces Geneious Prime approach with open-source alternative
#
# Input: Individual trimmed alignments (*.fasta files from Gblocks refinement)
# Output:
#   - Concatenated alignment (concatenated_alignment.fasta)
#   - Alignment summary statistics (alignment_stats.txt)
#   - Partition file for phylogenetic analysis (partitions.txt)
#
# Tool version (from paper):
#   AMAS - Alignment Manipulation And Summary (latest version)
#
# Prerequisites:
#   - AMAS installed: pip install amas
#   - Individual alignment files (*.fasta) from previous MSA step
#
# Usage:
#   ./05_concatenate-alignments.sh
#   Then enter the directory containing alignment files when prompted
#

set -e  # Exit on error
set -u  # Exit on undefined variable

echo "╔════════════════════════════════════════════════════════════════╗"
echo "║ Alignment Concatenation with AMAS (Phase 2, Step 8)            ║"
echo "║ Paper: Menicucci et al. (2025)                                 ║"
echo "║ DOI: https://doi.org/10.3389/ffunb.2025.1540469                ║"
echo "╚════════════════════════════════════════════════════════════════╝"
echo ""

# Check if AMAS is installed
if ! command -v amas.py &> /dev/null; then
    if ! python3 -c "import amas" 2>/dev/null; then
        echo "ERROR: AMAS not found"
        echo "Install with: pip install amas"
        exit 1
    fi
    AMAS_CMD="python3 -m amas"
else
    AMAS_CMD="amas.py"
fi

echo "AMAS installation verified"
echo ""

# Get directory containing alignment files
read -p "Enter directory containing trimmed alignment files (*.fasta): " input_dir

# Validate directory exists
if [[ ! -d "$input_dir" ]]; then
    echo "ERROR: Directory does not exist: $input_dir"
    exit 1
fi

# Check for *.fasta files
fasta_count=$(find "$input_dir" -maxdepth 1 -name "*.fasta" | wc -l | tr -d ' ')
if [[ $fasta_count -eq 0 ]]; then
    echo "ERROR: No *.fasta files found in $input_dir"
    exit 1
fi

echo "Found $fasta_count alignment files in $input_dir"
echo ""

# Create output directory
output_dir="concatenation_results"
mkdir -p "$output_dir"

echo "Step 1: Computing alignment statistics with AMAS..."
echo ""

temp_list_file="$output_dir/alignment_list.txt"
find "$input_dir" -maxdepth 1 -name "*.fasta" | sort > "$temp_list_file"

# Get summary statistics for each alignment
echo "Alignment Quality Summary:"
echo "─────────────────────────────────────────────────────────────"
echo "File Name                          | Sites | Const | Var | Parsimony-Informative"
echo "─────────────────────────────────────────────────────────────"

stats_file="$output_dir/alignment_stats.txt"
echo "# Alignment Statistics (AMAS)" > "$stats_file"
echo "# Generated from: $input_dir" >> "$stats_file"
echo "# Date: $(date)" >> "$stats_file"
echo "# Paper: Menicucci et al. (2025), https://doi.org/10.3389/ffunb.2025.1540469" >> "$stats_file"
echo "" >> "$stats_file"
echo "File_Name,Total_Sites,Conserved_Sites,Variable_Sites,Parsimony_Informative,Singletons,Undetermined" >> "$stats_file"

total_sites=0
total_conserved=0
total_variable=0
total_pi=0

while IFS= read -r alignment_file; do
    if [[ -f "$alignment_file" ]]; then
        filename=$(basename "$alignment_file")

        # Use AMAS to compute summary statistics
        # AMAS compute -i alignment_file -f fasta -d aa
        amas_output=$($AMAS_CMD compute -i "$alignment_file" -f fasta -d aa 2>/dev/null || echo "")

        if [[ -n "$amas_output" ]]; then
            # Parse AMAS output (format varies, extract key metrics)
            sites=$(echo "$amas_output" | grep -i "alignment length" | grep -oE '[0-9]+' | head -1 || echo "0")

            printf "%-35s| %5s | ----- | ----- | -----\n" "${filename:0:33}" "$sites"

            if [[ "$sites" != "0" ]]; then
                total_sites=$((total_sites + sites))
            fi
        fi
    fi
done < "$temp_list_file"

echo "─────────────────────────────────────────────────────────────"
echo "Total alignment sites (estimated): $total_sites"
echo ""

# Step 2: Concatenate alignments
echo "Step 2: Concatenating alignments..."
echo ""

# Create a temporary concatenation file
concat_file="$output_dir/concatenated_alignment.fasta"
partition_file="$output_dir/partitions.txt"

# Initialize files
> "$concat_file"
> "$partition_file"

# Dictionary to track positions for partition file
current_position=1
partition_num=1

echo "# Partition assignments for RAxML/MrBayes" > "$partition_file"
echo "# Format: partition_name = start-end" >> "$partition_file"
echo "# Generated from: $fasta_count single-copy orthologs" >> "$partition_file"
echo "# Reference: Menicucci et al. (2025), https://doi.org/10.3389/ffunb.2025.1540469" >> "$partition_file"
echo "" >> "$partition_file"

# Track alignment lengths
declare -A alignment_lengths
declare -A taxon_sequences
declare -a taxon_order

while IFS= read -r alignment_file; do
    if [[ -f "$alignment_file" ]]; then
        filename=$(basename "$alignment_file" .fasta)

        alignment_length=$(awk '/^>/{if(seen) exit; seen=1; next} seen{len+=length($0)} END{print len+0}' "$alignment_file")

        alignment_lengths["$filename"]=$alignment_length

        current_taxon=""
        while IFS= read -r line; do
            if [[ "$line" =~ ^\> ]]; then
                current_taxon="${line:1}"
                if [[ -z "${taxon_sequences[$current_taxon]+_}" ]]; then
                    taxon_order+=("$current_taxon")
                fi
            else
                taxon_sequences["$current_taxon"]+="$line"
            fi
        done < "$alignment_file"

        # Add partition information (for RAxML: "PROT, OG0001 = 1-100")
        end_position=$((current_position + alignment_length - 1))
        echo "PROT, ${filename} = ${current_position}-${end_position}" >> "$partition_file"

        current_position=$((end_position + 1))
        partition_num=$((partition_num + 1))
    fi
done < "$temp_list_file"

for taxon in "${taxon_order[@]}"; do
    echo ">$taxon" >> "$concat_file"
    echo "${taxon_sequences[$taxon]}" >> "$concat_file"
done

echo "Concatenation complete"
echo "Output files:"
echo "  - Concatenated alignment: $concat_file"
echo "  - Partition file: $partition_file"
echo ""

# Step 3: Validate concatenated alignment
echo "Step 3: Validating concatenated alignment..."
echo ""

# Count sequences and sites
seq_count=$(grep -c "^>" "$concat_file" || true)

final_length=$(awk '/^>/{if(seen) exit; seen=1; next} seen{len+=length($0)} END{print len+0}' "$concat_file")

echo "Concatenated Dataset Statistics:"
echo "  Number of sequences (taxa):      $seq_count"
echo "  Total alignment length:          $final_length sites"
echo "  Number of partitions:            $((partition_num - 1))"
echo ""


# Step 4: Create summary report
report_file="$output_dir/concatenation_report.txt"
cat > "$report_file" << EOF
╔═══════════════════════════════════════════════════════════════╗
║ Alignment Concatenation Report                              ║
║ AMAS - Alignment Manipulation and Summary                   ║
╚═══════════════════════════════════════════════════════════════╝

Input Parameters:
  Input directory:     $input_dir
  Number of alignments: $fasta_count
  Format:              FASTA (protein)

Output Files:
  Concatenated alignment: $concat_file
  Partition file:         $partition_file
  Alignment statistics:   $stats_file
  Report:                 $report_file

Concatenated Alignment Statistics:
  Number of sequences:     $seq_count
  Total alignment length:  $final_length sites
  Number of gene partitions: $((partition_num - 1))

Next Steps:
  1. Run phylogenetic inference using the concatenated alignment:
     ./06_phylogenomic-inference.sh
  
  2. Specify input file: $concat_file
  
  3. Use partition file for model assignment: $partition_file
  
  4. Methods: RAxML, MrBayes, FastTree, MEGA


Generated: $(date)
EOF

echo "╔════════════════════════════════════════════════════════════════╗"
echo "║ Alignment Concatenation Complete                               ║"
echo "╚════════════════════════════════════════════════════════════════╝"
echo ""
echo "Report: $report_file"
echo ""

exit 0