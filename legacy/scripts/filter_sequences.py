#!/usr/bin/env python3
# Script for Rule 4: filter_sequences
# Filters FASTA sequences by coverage range and minimum length
# Input header format: expected to have fields delimited by '_'
#   fields[3] = length
#   fields[5] = coverage

from Bio import SeqIO

def filter_sequences(input_file, output_good, output_bad, cov_min, cov_max, len_min):
    """Filter sequences by coverage and length thresholds."""
    keepers = []
    rejects = []
    
    for record in SeqIO.parse(input_file, 'fasta'):
        print(record.id)
        fields = record.id.split('_')
        
        try:
            cov = float(fields[5])
            length = float(fields[3])
            
            if cov_min < cov < cov_max and length > len_min:
                keepers.append(record)
            else:
                rejects.append(record)
        except (IndexError, ValueError) as e:
            print(f"Warning: Could not parse record {record.id}: {e}")
            rejects.append(record)
    
    # Write output files
    SeqIO.write(keepers, output_good, 'fasta')
    SeqIO.write(rejects, output_bad, 'fasta')
    
    print(f"Kept: {len(keepers)} sequences")
    print(f"Rejected: {len(rejects)} sequences")

# Run filter
if __name__ == "__main__":
    filter_sequences(
        input_file=snakemake.input.fasta,
        output_good=snakemake.output.good,
        output_bad=snakemake.output.bad,
        cov_min=snakemake.params.cov_min,
        cov_max=snakemake.params.cov_max,
        len_min=snakemake.params.len_min
    )
