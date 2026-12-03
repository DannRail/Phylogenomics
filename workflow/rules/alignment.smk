rule align:
    input:
        sco_faa,
    output:
        temp("results/gblocks/{og}.faa-gb"),
    log:
        "logs/align/{og}.log",
    conda:
        "../envs/align.yaml"
    threads: 1
    resources:
        mem_mb=2000,
    params:
        work=lambda wc, output: output[0].removesuffix("-gb"),
        args=config["mafft"]["args"],
        b3=config["gblocks"]["b3"],
        b4=config["gblocks"]["b4"],
        b5=config["gblocks"]["b5"],
    shell:
        # MAFFT then Gblocks in one job: thousands of SCOs, so fewer jobs = less overhead.
        # D4, M6: Gblocks writes next to its input and exits non-zero on success,
        # so ignore its status and check the output instead.
        "mafft {params.args} --thread {threads} {input} > {params.work} 2> {log} && "
        "(Gblocks {params.work} -t=p -b3={params.b3} -b4={params.b4} -b5={params.b5} >> {log} 2>&1 || true) && "
        "rm -f {params.work} {output}.htm && test -s {output}"


rule clean_trim:
    input:
        sco=sco_faa,
        trimmed="results/gblocks/{og}.faa-gb",
    output:
        "results/trim/{og}.faa",
    log:
        "logs/clean_trim/{og}.log",
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=1000,
    params:
        samples=list(samples.index),
        min_positions=config["gblocks"]["min_positions"],
    script:
        "../scripts/clean_trim.py"
