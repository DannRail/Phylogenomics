#!/bin/bash
# Script:  02_locus-tag-rename.sh
# Inputs:  INPUT_DIR
# Outputs: Renamed FASTA files with standardized headers
# Usage:   bash 02_locus-tag-rename.sh
#
# Phase 1, Step 2: Protein Sequence Header Standardization
# Paper: Menicucci et al. (2025) "Can whole genome sequencing resolve taxonomic ambiguities in fungi?"
# Journal: Frontiers in Fungal Biology, 6:1540469
# DOI: https://doi.org/10.3389/ffunb.2025.1540469
# Paper Section: Materials and Methods - Protein Sequence Renaming
#
# Description:
#   Standardizes protein sequence headers from Augustus format (g[number])
#   to consistent format: filename_XXXXX (5-digit zero-padded)
#

set -e
set -u

# Collect input paths
read -rp "Enter directory containing FASTA files to rename: " INPUT_DIR

# Check if the directory exists
if [[ ! -d "$INPUT_DIR" ]]; then
    echo "Error: Directory does not exist."
    exit 1
fi

set -x

# Loop through files matching the pattern
for file in "$INPUT_DIR"/*.fasta; do
    # Extract the base filename correctly
    filename=$(basename "$file" | sed -E 's/\.fasta\..*//')
    echo "Filename: $filename"
    # Create a temporary file
    tmp_file=$(mktemp)

    # Process the file with awk
    awk -v filename="$filename" '
        BEGIN { 
	    OFS="\t"; 
	}
        {
            for (i=1; i<=NF; i++) {
                if ($i ~ /g[0-9]+/) {
                    if (match($i, /[0-9]+/)) {
                       new_id = substr($i, RSTART, RLENGTH);
                        $i = ">" filename "_" sprintf("%05d", new_id);
                    }
                }
             }
             print;
         }
     ' "$file" > "$tmp_file"
    # Debugging option: Check if awk produced output
    echo "Processed content:"
    cat "$tmp_file"
    # Replace the original file with the processed content
    mv "$tmp_file" "$file"
done
