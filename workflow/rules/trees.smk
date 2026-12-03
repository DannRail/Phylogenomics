rule raxml:
    input:
        "results/supermatrix/supermatrix.faa",
    output:
        tree="results/trees/raxml.tree",
        raw=directory("results/raxml"),
    log:
        "logs/raxml.log",
    conda:
        "../envs/raxml.yaml"
    threads: 8
    resources:
        mem_mb=16000,
    params:
        model=config["raxml"]["model"],
        bootstraps=config["raxml"]["bootstraps"],
        seed=config["raxml"]["seed"],
        outgroup=f"-o {config['outgroup']}" if config["outgroup"] else "",
    shell:
        # M9: RAxML refuses to overwrite a run name and needs an absolute -w;
        # PTHREADS needs -T >= 2. Unpartitioned (D9). No failure swallowing.
        "rm -rf {output.raw} && mkdir -p {output.raw} && "
        # Same RAxML, AVX2-vectorised build where the CPU has it (faster, same results).
        "R=raxmlHPC-PTHREADS; grep -qw avx2 /proc/cpuinfo 2>/dev/null && R=raxmlHPC-PTHREADS-AVX2; "
        "$R -T $(( {threads} > 1 ? {threads} : 2 )) -f a -m {params.model} "
        "-p {params.seed} -x {params.seed} -# {params.bootstraps} {params.outgroup} "
        "-s {input} -n pg -w $(pwd)/{output.raw} > {log} 2>&1 && "
        "cp {output.raw}/RAxML_bipartitions.pg {output.tree}"


rule fasttree:
    input:
        "results/supermatrix/supermatrix.faa",
    output:
        "results/trees/fasttree.tree",
    log:
        "logs/fasttree.log",
    conda:
        "../envs/fasttree.yaml"
    threads: 4
    resources:
        mem_mb=8000,
    params:
        args=config["fasttree"]["args"],
    shell:
        # FastTreeMP: the OpenMP build of FastTree 2.1.11.
        "OMP_NUM_THREADS={threads} FastTreeMP {params.args} {input} > {output} 2> {log}"


rule write_nexus:
    input:
        "results/supermatrix/supermatrix.faa",
    output:
        nexus="results/mrbayes/pg.nex",
        taxa="results/mrbayes/taxa.tsv",
    log:
        "logs/write_nexus.log",
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=8000,
    script:
        "../scripts/write_nexus.py"


rule mrbayes:
    input:
        "results/mrbayes/pg.nex",
    output:
        con="results/mrbayes/run/pg.nex.con.tre",
        mcmc="results/mrbayes/run/pg.nex.mcmc",
    log:
        "logs/mrbayes.log",
    conda:
        "../envs/mrbayes.yaml"
    threads: config["mrbayes"]["nruns"] * config["mrbayes"]["nchains"]
    resources:
        mem_mb=16000,
    params:
        chains=config["mrbayes"]["nruns"] * config["mrbayes"]["nchains"],
    shell:
        # M10: actually run MrBayes, in batch mode, in a clean directory.
        "rm -rf results/mrbayes/run && mkdir -p results/mrbayes/run && cp {input} results/mrbayes/run/pg.nex && "
        # One MPI process per chain where cores allow (mb-mpi ships with the bioconda build).
        # mb-mpi needs a process count that divides nruns*nchains; --cores may have lowered
        # {threads}, so use its largest divisor that fits.
        # --oversubscribe: Open MPI counts physical cores as slots, Snakemake counts threads.
        "(cd results/mrbayes/run && np={threads} && "
        "while [ $(({params.chains} % np)) -ne 0 ]; do np=$((np - 1)); done && "
        "if [ $np -gt 1 ]; then mpirun --oversubscribe -np $np mb-mpi pg.nex; "
        "else mb pg.nex; fi < /dev/null) > {log} 2>&1 && test -s {output.con}"


rule mrbayes_tree:
    input:
        con="results/mrbayes/run/pg.nex.con.tre",
        taxa="results/mrbayes/taxa.tsv",
    output:
        "results/trees/mrbayes.tree",
    log:
        "logs/mrbayes_tree.log",
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=1000,
    script:
        "../scripts/mrbayes_tree.py"
