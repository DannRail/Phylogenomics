#!/bin/bash
# Script:  05_flexible-locus-tag.sh
# Inputs:  INPUT_DIR, FILE_EXTENSION
# Outputs: Renamed FASTA files with standardized headers
# Usage:   bash 05_flexible-locus-tag.sh
#
# Phase 5, Step 9 (Optional): Flexible Locus Tag Renaming
# Paper: Menicucci et al. (2025) "Can whole genome sequencing resolve taxonomic ambiguities in fungi?"
# Journal: Frontiers in Fungal Biology, 6:1540469
# DOI: https://doi.org/10.3389/ffunb.2025.1540469
#
# Description:
#   Advanced/alternative locus tag renaming with configurable file extensions.
#   More flexible than Step 2 (02_locus-tag-rename.sh); handles various naming formats
#   and provides customizable output for integration with specific downstream tools.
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

# Ask for file extension (without dot)
read -rp "Enter file extension (e.g., fasta, aa): " FILE_EXTENSION

# Validate extension
if [[ -z "$FILE_EXTENSION" ]]; then
    echo "Error: No extension provided."
    exit 1
fi

set -x

# Loop through matching files
shopt -s nullglob
for file in "$INPUT_DIR"/*."$FILE_EXTENSION"; do
    # Get base name
    base=$(basename "$file")

    # Remove .augustus if it exists before the extension
    filename=$(echo "$base" | sed -E "s/\.augustus\.${FILE_EXTENSION}$//; s/\.${FILE_EXTENSION}$//")

    echo "Filename: $filename"

    # Create a temporary file
    tmp_file=$(mktemp)

    # Process the file with awk
    awk -v filename="$filename" '
        BEGIN { OFS="\t"; }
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

    # Debugging: check output
    echo "Processed content:"
    cat "$tmp_file"

    # Replace the original file
    mv "$tmp_file" "$file"
done
