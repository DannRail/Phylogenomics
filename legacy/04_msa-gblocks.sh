#!/bin/bash
# Script:  04_msa-gblocks.sh
# Inputs:  ORTHOGROUP_DIR, MAFFT_BIN, GBLOCKS_BIN
# Outputs: final_output/ directory with trimmed alignments
# Usage:   bash 04_msa-gblocks.sh
#
# Phase 3, Step 5: Multiple Sequence Alignment & Alignment Refinement
# Paper: Menicucci et al. (2025) "Can whole genome sequencing resolve taxonomic ambiguities in fungi?"
# Journal: Frontiers in Fungal Biology, 6:1540469
# DOI: https://doi.org/10.3389/ffunb.2025.1540469
# Paper Section: Materials and Methods - Phylogenomic Analysis
#
# Description:
#   Step 1: Aligns single-copy orthologs using MAFFT v7.525 (--auto mode)
#   Step 2: Refines alignments with Gblocks v0.91 to remove poorly aligned regions
#   Step 3: Generates final trimmed alignments for phylogenetic analysis
#

set -e
set -u

# Collect input paths
read -rp "Enter directory containing OG*.fa orthogroup files: " ORTHOGROUP_DIR
if [[ ! -d "$ORTHOGROUP_DIR" ]]; then
    echo "ERROR: Directory not found: $ORTHOGROUP_DIR"
    exit 1
fi

read -rp "Enter path to MAFFT binary (e.g., /opt/mafft/core/mafft): " MAFFT_BIN
if [[ ! -e "$MAFFT_BIN" ]]; then
    echo "ERROR: MAFFT binary not found: $MAFFT_BIN"
    exit 1
fi

read -rp "Enter path to Gblocks binary (e.g., /opt/Gblocks_0.91b/Gblocks): " GBLOCKS_BIN
if [[ ! -e "$GBLOCKS_BIN" ]]; then
    echo "ERROR: Gblocks binary not found: $GBLOCKS_BIN"
    exit 1
fi

set -x

#Create final_output
mkdir final_output

# Loop through each file in the directory
for file in "$ORTHOGROUP_DIR"/OG*; do
    # Check if the file exists and is a regular file
    if [ -f "$file" ]; then
        # Get the base name of the file without the extension
        filename=$(basename "$file" .fa)
        # Generate the output filename for MAFFT alignment
        mafft_output="${filename}_AL.fa"
        "$MAFFT_BIN" --auto "$file" > "$mafft_output"
        # Command 2: Apply Gblocks to the MAFFT output
        "$GBLOCKS_BIN" "$mafft_output" g
        gblock_output="${filename}_AL.fa-gb"
	sed 's/_/ /g' "$gblock_output" > "${filename}.fasta"
    else
        echo "File $file does not exist."
        continue  # Skip to the next iteration of the loop if the file doesn't exist
    fi
rm *_AL.fa *_AL.fa-gb *_AL.fa-gb.htm
mv ./*.fasta ./final_output/
done
