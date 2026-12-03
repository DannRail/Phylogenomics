rule amas_concat:
    input:
        sco_trims,
    output:
        matrix=temp("results/supermatrix/amas_concat.faa"),
        parts=temp("results/supermatrix/amas_partitions.txt"),
        stats="results/supermatrix/stats.tsv",
    log:
        "logs/amas_concat.log",
    conda:
        "../envs/amas.yaml"
    threads: 2
    resources:
        mem_mb=8000,
    shell:
        # D8: AMAS pads missing taxa with '?'; check_supermatrix turns them into '-'.
        # D15: empty trims are SCOs dropped by clean_trim; leave them out.
        "(kept=$(for f in {input}; do if [ -s $f ]; then echo $f; fi; done) && "
        'test -n "$kept" || {{ echo "no SCO left after Gblocks" >&2; exit 1; }} && '
        "AMAS.py concat -i $kept -f fasta -d aa -y raxml -e "
        "-t {output.matrix} -p {output.parts} && "
        "AMAS.py summary -i {output.matrix} -f fasta -d aa -c {threads} -o {output.stats}) > {log} 2>&1"


rule check_supermatrix:
    input:
        trims=sco_trims,
        matrix="results/supermatrix/amas_concat.faa",
        parts="results/supermatrix/amas_partitions.txt",
    output:
        matrix="results/supermatrix/supermatrix.faa",
        parts="results/supermatrix/partitions.txt",
        dropped="results/supermatrix/dropped_sco.txt",
    log:
        "logs/check_supermatrix.log",
    conda:
        "../envs/python.yaml"
    threads: 1
    resources:
        mem_mb=8000,
    params:
        samples=list(samples.index),
    script:
        "../scripts/check_supermatrix.py"
