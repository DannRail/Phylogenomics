rule clean_proteome:
    input:
        proteome=proteome_input,
    output:
        proteome="results/proteomes/{sample}.faa",
        mapping="results/proteome_maps/{sample}.tsv",
    log:
        "logs/clean_proteome/{sample}.log",
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=1000,
    script:
        "../scripts/clean_proteome.py"
