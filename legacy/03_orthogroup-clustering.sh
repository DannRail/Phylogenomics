#!/bin/bash
# Script:  03_orthogroup-clustering.sh
# Inputs:  input_dir (directory with *.aa files)
# Outputs: orthofinder_results/ with OG*.fa files
# Usage:   bash 03_orthogroup-clustering.sh
#
# Phase 2, Step 4: Ortholog Clustering with OrthoFinder
# Paper: Menicucci et al. (2025) "Can whole genome sequencing resolve taxonomic ambiguities in fungi?"
# Journal: Frontiers in Fungal Biology, 6:1540469
# DOI: https://doi.org/10.3389/ffunb.2025.1540469
# Paper Section: Materials and Methods - Orthogroup Clustering
#
# Input: Directory containing amino acid FASTA files (*.aa) from all isolates
# Output: 
#   - OrthoFinder results directory (orthofinder_results/)
#   - OG*.fa files (ortholog groups for multiple sequence alignment)
#   - Single-copy orthologs identified and ready for alignment
#
# Tool version (from paper):
#   OrthoFinder v3.0 (Emms and Kelly, 2019)
#

set -e  # Exit on error
set -u  # Exit on undefined variable

echo "╔════════════════════════════════════════════════════════════════╗"
echo "║ OrthoFinder Ortholog Clustering (Phase 2, Steps 4-5)          ║"
echo "║ Paper: Menicucci et al. (2025)                               ║"
echo "║ DOI: https://doi.org/10.3389/ffunb.2025.1540469              ║"
echo "╚════════════════════════════════════════════════════════════════╝"
echo ""

# Check if OrthoFinder is installed
if ! command -v orthofinder &> /dev/null; then
    echo "ERROR: OrthoFinder not found in PATH"
    echo "Install with: conda install -c bioconda orthofinder"
    exit 1
fi

echo "OrthoFinder version:"
orthofinder -h | head -2
echo ""

# Get directory containing amino acid sequences
read -p "Enter directory containing amino acid FASTA files (*.aa): " input_dir

# Validate directory exists
if [[ ! -d "$input_dir" ]]; then
    echo "ERROR: Directory does not exist: $input_dir"
    exit 1
fi

# Check for *.aa files
aa_count=$(find "$input_dir" -maxdepth 1 -name "*.aa" | wc -l | tr -d ' ')
if [[ $aa_count -eq 0 ]]; then
    echo "ERROR: No *.aa files found in $input_dir"
    exit 1
fi

echo "Found $aa_count amino acid files in $input_dir"
echo ""

# Create output directory for OrthoFinder results
output_dir="orthofinder_results"
if [[ -d "$output_dir" ]]; then
    echo "WARNING: $output_dir already exists"
    read -p "Overwrite? (y/n): " overwrite
    if [[ "$overwrite" != "y" ]]; then
        echo "Aborting"
        exit 0
    fi
    rm -rf "$output_dir"
fi

# Run OrthoFinder
echo "Step 1: Running OrthoFinder v3.0 on amino acid sequences..."
echo "Command: orthofinder -f $input_dir -o $output_dir"
echo ""

orthofinder -f "$input_dir" -o "$output_dir"

echo ""
echo "Step 1 Complete: OrthoFinder clustering finished"
echo "Results directory: $output_dir"
echo ""

# Find the results subdirectory (OrthoFinder creates timestamped directories)
results_subdir=$(find "$output_dir" -maxdepth 1 -type d -name "Results_*" | head -1)

if [[ -z "$results_subdir" ]]; then
    echo "ERROR: Could not find OrthoFinder results subdirectory"
    exit 1
fi

echo "OrthoFinder results location: $results_subdir"
echo ""

# Count orthogroups
og_count=$(find "$results_subdir" -maxdepth 1 -name "OG*.fa" | wc -l | tr -d ' ')
echo "Step 2: Identifying single-copy orthologs..."
echo "Total orthogroups found: $og_count"
echo ""

# Extract single-copy orthologs (those present in all genomes with exactly 1 copy)
# This is identified by OG files that have exactly N sequences where N = number of genomes
single_copy_dir="$results_subdir/Single_Copy_Orthologue_Sequences"
mkdir -p "$single_copy_dir"

num_genomes=$aa_count

single_copy_count=0
echo "Filtering for single-copy orthologs (present in all $num_genomes genomes, 1 copy each)..."

for og_file in "$results_subdir"/OG*.fa; do
    [[ -f "$og_file" ]] || continue
    og_name=$(basename "$og_file")
    seq_count=$(grep -c "^>" "$og_file" || true)

    # Single-copy: exactly one sequence per genome
    if [[ $seq_count -eq $num_genomes ]]; then
        cp "$og_file" "$single_copy_dir/"
        single_copy_count=$((single_copy_count + 1))
    fi
done

echo "Single-copy orthologs identified: $single_copy_count"
echo "Single-copy ortholog directory: $single_copy_dir"
echo ""

# Copy all OG files to current directory for MSA pipeline
echo "Step 3: Preparing orthogroups for alignment..."
echo "Copying all OG*.fa files to current directory for multiple sequence alignment..."

for og_file in "$results_subdir"/OG*.fa; do
    [[ -f "$og_file" ]] || continue
    cp "$og_file" ./
done

og_current_count=$(ls -1 OG*.fa 2>/dev/null | wc -l)
echo "OG*.fa files copied to current directory: $og_current_count"
echo ""

# Generate summary statistics
echo "╔════════════════════════════════════════════════════════════════╗"
echo "║ OrthoFinder Clustering Complete                              ║"
echo "╚════════════════════════════════════════════════════════════════╝"
echo ""
echo "Summary Statistics:"
echo "  Number of genomes analyzed:    $num_genomes"
echo "  Total orthogroups:             $og_count"
echo "  Single-copy orthologs:         $single_copy_count"
echo "  OG*.fa files ready for MSA:    $og_current_count"
echo ""
echo "Next Steps:"
echo "  1. Review orthogroup statistics in: $results_subdir"
echo "  2. Run: ./04_msa-gblocks.sh"
echo "  3. Input directory: ./ (current directory with OG*.fa files)"
echo ""

exit 0