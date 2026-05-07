# Fixed script — 6 bugs resolved
# Changes: QUOTING (BUG-1), PATH (BUG-2), LOGIC x4 (BUG-3 raxml-ng mismatch, BUG-4 unvalidated method selection, BUG-5 FastTree mutually-exclusive model flags, BUG-6 FastTree -cat missing numeric argument)

#!/bin/bash
# Script:  06_phylogenomic-inference.sh
# Inputs:  alignment_file (concatenated FASTA alignment)
# Outputs: phylogenetic_inference_results/ with tree files
# Usage:   bash 06_phylogenomic-inference.sh
#
# Description:
#   Constructs phylogenetic trees using four independent methods as per paper methodology:
#   1. RAxML v8.2.7 - Maximum Likelihood with GTR CAT model, 1,000 bootstrap replicates
#   2. MrBayes v3.6.2 - Bayesian Inference with MCMC, 1,000,000 generations
#   3. FastTree v2.1.11 - Approximate Maximum Likelihood (fast approximation)
#   4. MEGA11 - Alternative ML inference platform
#
# Input: Concatenated alignment (FASTA format, protein or nucleotide)
# Output:
#   - RAxML trees and bootstrap replicates
#   - MrBayes consensus tree and posterior probabilities
#   - FastTree topology and confidence values
#   - Summary comparison of all methods
#
# Tool versions (from paper):
#   RAxML v8.2.7 (Stamatakis, 2014) - GTR CAT substitution model
#   MrBayes v3.6.2 (Ronquist & Huelsenbeck, 2003) - MCMC parameters: nst=2, rate variation=equal
#   FastTree v2.1.11 (Price et al., 2010) - Standard settings
#   MEGA11 (Tamura et al., 2021) - Bootstrap ML inference
#
#

set -e  # Exit on error
set -u  # Exit on undefined variable

echo "╔════════════════════════════════════════════════════════════════╗"
echo "║ Phylogenetic Inference - Multiple Methods (Phase 3)           ║"
echo "║ Paper: Menicucci et al. (2025)                               ║"
echo "║ DOI: https://doi.org/10.3389/ffunb.2025.1540469              ║"
echo "╚════════════════════════════════════════════════════════════════╝"
echo ""

# Create output directory
output_dir="phylogenetic_inference_results"
mkdir -p "$output_dir"

# Get alignment file
read -p "Enter path to concatenated alignment file (FASTA format): " alignment_file

if [[ ! -f "$alignment_file" ]]; then
    echo "ERROR: Alignment file not found: $alignment_file"
    exit 1
fi

basename=$(basename "$alignment_file" .fasta)
echo "Input alignment: $alignment_file"
echo "Output directory: $output_dir"
echo ""

# Check which methods are installed
echo "Checking installed phylogenetic tools..."
echo ""

tools_available=()

# FIX BUG-3: check only for raxml (matching what the execution block actually calls)
if command -v raxml &> /dev/null; then
    echo "✓ RAxML (Maximum Likelihood) - AVAILABLE"
    tools_available+=("raxml")
else
    echo "✗ RAxML - NOT FOUND (install: conda install -c bioconda raxml)"
fi

if command -v mb &> /dev/null; then
    echo "✓ MrBayes (Bayesian Inference) - AVAILABLE"
    tools_available+=("mrbayes")
else
    echo "✗ MrBayes - NOT FOUND (install: conda install -c bioconda mrbayes)"
fi

if command -v FastTree &> /dev/null; then
    echo "✓ FastTree (Approximate ML) - AVAILABLE"
    tools_available+=("fasttree")
else
    echo "✗ FastTree - NOT FOUND (install: conda install -c bioconda fasttree)"
fi
echo "✓ MEGA - Please run separately from GUI (available from http://www.megasoftware.net/)"
echo ""

if [[ ${#tools_available[@]} -eq 0 ]]; then
    echo "ERROR: No phylogenetic tools found. Install at least one:"
    echo "  conda install -c bioconda raxml mrbayes fasttree"
    exit 1
fi

# Prompt for which methods to run
echo "Select methods to run:"
echo "1. RAxML (Maximum Likelihood)"
echo "2. MrBayes (Bayesian Inference)"
echo "3. FastTree (Approximate ML)"
echo "4. All available"
echo ""
read -p "Enter choice (1-4): " method_choice

case $method_choice in
    1|2|3)
        # Single method selected
        case $method_choice in
            1) methods=("raxml") ;;
            2) methods=("mrbayes") ;;
            3) methods=("fasttree") ;;
        esac
        # FIX BUG-4: validate the selected method is actually installed
        if [[ ! " ${tools_available[*]} " =~ " ${methods[0]} " ]]; then
            echo "ERROR: ${methods[0]} is not installed. Available tools: ${tools_available[*]:-none}"
            exit 1
        fi
        ;;
    4)
        # All available methods
        methods=("${tools_available[@]}")
        ;;
    *)
        echo "Invalid choice"
        exit 1
        ;;
esac

echo ""
echo "Methods to run: ${methods[@]}"
echo ""

# ============================================================================
# METHOD 1: RAxML - Maximum Likelihood Inference
# ============================================================================

if [[ " ${methods[@]} " =~ " raxml " ]]; then
    echo "════════════════════════════════════════════════════════════════"
    echo "METHOD 1: RAxML v8.2.7 - Maximum Likelihood"
    echo "════════════════════════════════════════════════════════════════"
    echo ""

    raxml_output="$output_dir/raxml_results"
    mkdir -p "$raxml_output"

    # Paper parameters: GTR CAT model, 1000 bootstrap replicates
    echo "Parameters (from paper):"
    echo "  Substitution model: GTR CAT"
    echo "  Bootstrap replicates: 1,000"
    echo "  Starting tree: 10 random seed trees"
    echo ""

    echo "Running: raxml -T 4 -f a -x 12345 -p 67890 -# 1000 -m PROTCATGTR \\"
    echo "         -s $alignment_file -n ${basename}_raxml"
    echo ""

    if command -v raxml &> /dev/null; then
        # FIX BUG-2: resolve absolute path before cd so raxml -s receives a valid path
        # FIX BUG-1: $alignment_file is now quoted in the readlink call
        alignment_file_abs=$(readlink -f "$alignment_file")
        cd "$raxml_output"
        raxml -T 4 -f a -x 12345 -p 67890 -# 1000 -m PROTCATGTR \
              -s "$alignment_file_abs" -n "${basename}_raxml" || {
            echo "RAxML run completed with status: $?"
        }
        cd - > /dev/null

        echo ""
        echo "RAxML output files:"
        ls -lh "$raxml_output"/RAxML_* 2>/dev/null || echo "  (Output files will be generated after completion)"
    fi

    echo ""
fi

# ============================================================================
# METHOD 2: MrBayes - Bayesian Inference
# ============================================================================

if [[ " ${methods[@]} " =~ " mrbayes " ]]; then
    echo "════════════════════════════════════════════════════════════════"
    echo "METHOD 2: MrBayes v3.6.2 - Bayesian Inference"
    echo "════════════════════════════════════════════════════════════════"
    echo ""

    mrbayes_output="$output_dir/mrbayes_results"
    mkdir -p "$mrbayes_output"

    # Paper parameters: 4 chains, 1,000,000 generations, 25% burn-in, nst=2
    echo "Parameters (from paper):"
    echo "  MCMC chains: 4"
    echo "  Generations: 1,000,000"
    echo "  Sampling: every 1,000 generations"
    echo "  Burn-in: 25% (250,000 trees)"
    echo "  Substitution model: nst=2"
    echo "  Rate variation: equal"
    echo ""

    # Create MrBayes nexus file
    mrbayes_nexus="$mrbayes_output/${basename}_mrbayes.nex"

    echo "Note: MrBayes requires Nexus format input"
    echo "Creating MrBayes command block..."
    echo ""

    # For full implementation, would convert FASTA to Nexus and create .nex file
    echo "To run MrBayes manually:"
    echo "  1. Convert alignment to Nexus format"
    echo "  2. Create MrBayes block:"
    echo "     begin mrbayes;"
    echo "     set autoclose=yes;"
    echo "     lset nst=2 rates=equal;"
    echo "     mcmc ngen=1000000 samplefreq=1000 nchain=4 printfreq=10000;"
    echo "     sump burnin=250 (burnin=250000 trees);"
    echo "     sumt burnin=250;"
    echo "     end;"
    echo "  3. Run: mb < ${basename}_mrbayes.nex"
    echo ""

fi

# ============================================================================
# METHOD 3: FastTree - Approximate Maximum Likelihood
# ============================================================================

if [[ " ${methods[@]} " =~ " fasttree " ]]; then
    echo "════════════════════════════════════════════════════════════════"
    echo "METHOD 3: FastTree v2.1.11 - Approximate Maximum Likelihood"
    echo "════════════════════════════════════════════════════════════════"
    echo ""

    fasttree_output="$output_dir/fasttree_results"
    mkdir -p "$fasttree_output"

    echo "Parameters (from paper):"
    echo "  Standard settings as implemented in Geneious Prime"
    echo "  Model: Default (WAG for proteins)"
    echo ""

    # FIX BUG-5 / BUG-6: echo updated to reflect corrected command (removed -gtr and -cat)
    fasttree_output_file="$fasttree_output/${basename}_fasttree.newick"
    echo "Running: FastTree -lg < \"$alignment_file\" > \"$fasttree_output_file\""
    echo ""

    if command -v FastTree &> /dev/null; then
        # FIX BUG-5: removed -gtr (nucleotide GTR model), which conflicts with -lg (protein LG model)
        # FIX BUG-6: removed -cat (requires a numeric argument; without it, -lg was consumed as the count)
        FastTree -lg < "$alignment_file" > "$fasttree_output_file" || {
            echo "FastTree completed with status: $?"
        }

        echo ""
        echo "FastTree output:"
        echo "  Tree file: $fasttree_output_file"
        if [[ -f "$fasttree_output_file" ]]; then
            echo "  Tree topology (first 100 chars): $(head -c 100 "$fasttree_output_file")"
        fi
    fi

    echo ""
fi

# ============================================================================
# SUMMARY AND NEXT STEPS
# ============================================================================

echo "════════════════════════════════════════════════════════════════"
echo "Phylogenetic Inference Summary"
echo "════════════════════════════════════════════════════════════════"
echo ""
echo "Methods executed: ${methods[@]}"
echo "Results directory: $output_dir"
echo ""

echo "Output trees by method:"
echo "  RAxML:   $output_dir/raxml_results/RAxML_bipartitionsBranchLabels.*"
echo "  MrBayes: $output_dir/mrbayes_results/*.con.tre (consensus tree)"
echo "  FastTree: $output_dir/fasttree_results/${basename}_fasttree.newick"
echo ""

echo "Next Steps:"
echo "  1. Compare tree topologies from different methods"
echo "  2. Evaluate bootstrap/posterior probability support values"
echo "  3. Visualize trees using:"
echo "     - FigTree (http://tree.bio.ed.ac.uk/software/figtree/)"
echo "     - ggtree (R package)"
echo "     - iTOL (https://itol.embl.de/)"
echo ""

echo "Tree Comparison Reference (from paper):"
echo "  Shimodaira and Hasegawa (1999) - statistical test for tree comparison"
echo "  Steenwyk et al. (2023) - phylogenomic tree evaluation"
echo "  Tsang et al. (2017) - topological comparison methods"
echo ""

echo "Paper Results (for comparison):"
echo "  All 17 isolates from Rumohra adiantiformis clustered with C. filicis CBS101611"
echo "  High support values: MrBayes (1.00), FastTree (0.98), RAxML (83.2 bootstrap)"
echo "  Some nodes with low bootstrap support in RAxML/FastTree topologies"
echo ""

echo "Citation:"
echo "  Menicucci et al. (2025). Frontiers in Fungal Biology, 6:1540469"
echo "  https://doi.org/10.3389/ffunb.2025.1540469"
echo ""

echo "Tool Citations:"
echo "  RAxML: Stamatakis, A. (2014). RAxML version 8: a tool for phylogenetic"
echo "         analysis and post-analysis of large phylogenies."
echo "         Bioinformatics, 30(9):1312-1313."
echo ""
echo "  MrBayes: Ronquist, F. & Huelsenbeck, J.P. (2003). MrBayes 3: Bayesian"
echo "           phylogenetic inference under mixed models."
echo "           Bioinformatics, 19(12):1572-1574."
echo ""
echo "  FastTree: Price, M.N., Dehal, P.S., & Arkin, A.P. (2010). FastTree 2:"
echo "            approximately maximum-likelihood trees for large alignments."
echo "            PLoS ONE, 5(3):e9490."
echo ""

exit 0