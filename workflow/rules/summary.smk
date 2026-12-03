rule summary:
    input:
        unpack(summary_inputs),
    output:
        "results/summary.tsv",
    log:
        "logs/summary.log",
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=8000,
    script:
        "../scripts/summary.py"
