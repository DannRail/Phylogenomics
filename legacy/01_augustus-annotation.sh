#!/bin/bash
# Script:  01_augustus-annotation.sh
# Inputs:  GENOME_DIR, AUGUSTUS_BIN, GETANNOFASTA_SCRIPT
# Outputs: GFF/, AA/, CODINSEQ/ directories with annotations and sequences
# Usage:   bash 01_augustus-annotation.sh
#
# Phase 1, Steps 1-2: Gene Prediction & Protein Extraction
# Paper: Menicucci et al. (2025) "Can whole genome sequencing resolve taxonomic ambiguities in fungi?"
# Journal: Frontiers in Fungal Biology, 6:1540469
# DOI: https://doi.org/10.3389/ffunb.2025.1540469
# Paper Section: Materials and Methods - Gene Prediction
#
# Description:
#   Step 1: Predicts genes in assembled genomes using Augustus v3.5.0
#   Step 2: Extracts amino acid and CDS sequences using getAnnoFasta.pl
#   Species model: Colletotrichum lupini (can be modified for other organisms)
#

set -e
set -u

# Collect input paths
read -rp "Enter directory containing assembled genomes (*.fasta): " GENOME_DIR
if [[ ! -d "$GENOME_DIR" ]]; then
    echo "ERROR: Directory not found: $GENOME_DIR"
    exit 1
fi

read -rp "Enter path to Augustus binary (e.g., /opt/augustus/bin/augustus): " AUGUSTUS_BIN
if [[ ! -e "$AUGUSTUS_BIN" ]]; then
    echo "ERROR: Augustus binary not found: $AUGUSTUS_BIN"
    exit 1
fi

read -rp "Enter path to getAnnoFasta.pl script: " GETANNOFASTA_SCRIPT
if [[ ! -e "$GETANNOFASTA_SCRIPT" ]]; then
    echo "ERROR: getAnnoFasta.pl not found: $GETANNOFASTA_SCRIPT"
    exit 1
fi

set -x
#Create final_output
mkdir AA/ CODINSEQ/ GFF/
# Loop through each file in the directory
for file in "$GENOME_DIR"/*.fasta; do
    # Check if the file exists and is a regular file
    if [ -f "$file" ]; then
        # Get the base name of the file without the extension
        filename=$(basename "$file" .fasta)
        # Generate the output filename for MAFFT alignment
        augustus_output="${filename}.augustus.gff"
        "$AUGUSTUS_BIN" --species=Colletotrichum_lupini \
        --protein=on \
        --codingseq=on \
        "$file" > "$augustus_output"
        # Command 2: GetAnnoFasta
        echo "Running getAnnoFasta.pl for $augustus_output"
        perl "$GETANNOFASTA_SCRIPT" "$augustus_output"
        echo "Moving files to appropriate directories"
        mv "$augustus_output" GFF/
        mv "$GENOME_DIR"/"$filename".augustus.codingseq CODINSEQ/"$filename".augustus.codingseq
        mv "$GENOME_DIR"/"$filename".augustus.aa AA/"$filename".augustus.aa
    else
        echo "File $file does not exist."
        continue  # Skip to the next iteration of the loop if the file doesn't exist
    fi
done
