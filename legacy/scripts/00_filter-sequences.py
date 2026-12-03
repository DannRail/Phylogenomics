#!/usr/bin/env python3
# Script:  00_filter-sequences.py
# Inputs:  input_file, coverage_min, coverage_max, length_min, output_prefix
# Outputs: .good.fasta and .bad.fasta files
# Usage:   python 00_filter-sequences.py
#
# Phase 1, Step 0 (Optional): Quality-Based Sequence Filtering
# Paper: Menicucci et al. (2025) "Can whole genome sequencing resolve taxonomic ambiguities in fungi?"
# Journal: Frontiers in Fungal Biology, 6:1540469
# DOI: https://doi.org/10.3389/ffunb.2025.1540469
#
# Description:
#   Optional post-processing step to filter sequences based on coverage and length thresholds.
#   Parses FASTA headers to extract metadata (length, coverage) and generates
#   two output files: passing sequences (.good.fasta) and filtered sequences (.bad.fasta)
#

from Bio import SeqIO
import os

# Collect input paths interactively
print("Sequence Filtering Tool")
print("=" * 60)
print()

cov_min = float(input("Enter the minimum coverage: "))
cov_max = float(input("Enter the maximum coverage: "))
len_min = float(input("Enter the minimum length: "))
input_file = input("Enter the input FASTA file: ")

# Validate input file
if not os.path.isfile(input_file):
    print(f"ERROR: Input file not found: {input_file}")
    exit(1)

output_prefix = input("Enter the output file prefix: ")

keepers = []
rejects = []

print(f"\nProcessing {input_file}...")
print()

for record in SeqIO.parse(input_file, 'fasta'):
    print(record.id)
    fields = record.id.split('_')

    cov = float(fields[5])
    length = float(fields[3])

    if cov > cov_min and cov < cov_max and length > len_min:
        keepers.append(record)
    else:
        rejects.append(record)

print()
print(f"Sequences passing filters: {len(keepers)}")
print(f"Sequences failing filters: {len(rejects)}")
print()

SeqIO.write(keepers, output_prefix + '.good.fasta', 'fasta')
SeqIO.write(rejects, output_prefix + '.bad.fasta', 'fasta')

print(f"Output files created:")
print(f"  - {output_prefix}.good.fasta ({len(keepers)} sequences)")
print(f"  - {output_prefix}.bad.fasta ({len(rejects)} sequences)")
