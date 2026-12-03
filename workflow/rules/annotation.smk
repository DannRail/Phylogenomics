rule helixer:
    input:
        genome=lambda wc: samples.loc[wc.sample, "genome"],
    output:
        temp("results/annotation/{sample}.gff3"),
    log:
        "logs/helixer/{sample}.log",
    conda:
        "../envs/helixerlite.yaml"
    threads: 4
    resources:
        mem_mb=8000,
    params:
        lineage=config["helixer"]["lineage"],
        peak=config["helixer"]["peak_threshold"],
        minprot=config["helixer"]["min_protein_length"],
    shell:
        # D1, D13: helixerlite (Helixer + HelixerPost, CPU). It downloads the
        # lineage model into its conda env on first use.
        "helixerlite -f {input.genome} -o {output} -l {params.lineage} -c {threads} "
        "-p {params.peak} -m {params.minprot} > {log} 2>&1 && test -s {output}"


rule gffread:
    input:
        genome=lambda wc: samples.loc[wc.sample, "genome"],
        gff="results/annotation/{sample}.gff3",
    output:
        temp("results/annotation/{sample}.faa"),
    log:
        "logs/gffread/{sample}.log",
    conda:
        "../envs/gffread.yaml"
    threads: 1
    resources:
        mem_mb=4000,
    shell:
        "gffread -y {output} -g {input.genome} {input.gff} > {log} 2>&1 && test -s {output}"
