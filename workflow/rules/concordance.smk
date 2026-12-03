rule gene_tree:
    input:
        "results/trim/{og}.faa",
    output:
        temp("results/gene_trees/{og}.treefile"),
    log:
        "logs/gene_tree/{og}.log",
    conda:
        "../envs/iqtree.yaml"
    threads: 1
    resources:
        mem_mb=2000,
    params:
        args=config["concordance"]["gene_args"],
        seed=config["concordance"]["seed"],
        work=lambda wc: f"results/gene_trees/{wc.og}.work",
    shell:
        # D17: one ML tree per SCO. An empty trim is an SCO dropped by Gblocks (D15): no tree.
        "rm -rf {params.work} && "
        "if [ -s {input} ]; then "
        "mkdir -p {params.work} && "
        "iqtree2 -s {input} {params.args} -T {threads} -seed {params.seed} "
        "--prefix {params.work}/{wildcards.og} > {log} 2>&1 && "
        "cp {params.work}/{wildcards.og}.treefile {output} && rm -rf {params.work}; "
        "else echo 'empty trim (dropped SCO): no gene tree' > {log}; : > {output}; fi"


rule gene_trees:
    input:
        sco_gene_trees,
    output:
        "results/concordance/gene_trees.nwk",
    log:
        "logs/gene_trees.log",
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=1000,
    shell:
        # One Newick per line, in SCO order; dropped SCOs contribute nothing.
        "(cat {input} > {output} && test -s {output} && wc -l < {output}) > {log} 2>&1"


rule concordance:
    input:
        tree=concordance_reference,
        genes="results/concordance/gene_trees.nwk",
        matrix="results/supermatrix/supermatrix.faa",
    output:
        stat="results/concordance/concord.cf.stat",
        branch="results/concordance/concord.cf.branch",
        tree="results/concordance/concordance.tree",
    log:
        "logs/concordance.log",
    conda:
        "../envs/iqtree.yaml"
    threads: 8
    resources:
        mem_mb=16000,
    params:
        quartets=config["concordance"]["scf_quartets"],
        seed=config["concordance"]["seed"],
    shell:
        # D17: gCF/gDF on the gene trees and parsimony sCF on the supermatrix, in one call
        # (as in thesis ch4 and Minh et al. 2020). Labels in the tree: support/gCF/sCF.
        "iqtree2 -t {input.tree} --gcf {input.genes} -s {input.matrix} "
        "--scf {params.quartets} -T {threads} -seed {params.seed} "
        "--prefix results/concordance/concord -redo > {log} 2>&1 && "
        "cp results/concordance/concord.cf.tree {output.tree}"


rule concordance_table:
    input:
        stat="results/concordance/concord.cf.stat",
        branch="results/concordance/concord.cf.branch",
    output:
        "results/concordance/concordance.tsv",
    log:
        "logs/concordance_table.log",
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=1000,
    params:
        outgroup=config["outgroup"],
    script:
        "../scripts/concordance_table.py"
