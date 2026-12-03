rule orthofinder:
    input:
        proteomes=expand("results/proteomes/{sample}.faa", sample=samples.index),
    output:
        directory("results/orthofinder"),
    log:
        "logs/orthofinder.log",
    conda:
        "../envs/orthofinder.yaml"
    threads: 8
    resources:
        mem_mb=16000,
    params:
        # Optional key (D16): configs written before it still validate.
        args=config.get("orthofinder", {}).get("args", ""),
    shell:
        # M5: OrthoFinder refuses an existing -o dir, so remove it first.
        "rm -rf {output} && "
        "orthofinder -f results/proteomes -o {output} -n run -t {threads} -a {threads} {params.args} > {log} 2>&1"


checkpoint select_sco:
    input:
        "results/orthofinder",
    output:
        directory("results/sco"),
    log:
        "logs/select_sco.log",
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=2000,
    params:
        samples=list(samples.index),
    script:
        "../scripts/select_sco.py"
