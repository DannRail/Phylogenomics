"""Write the supermatrix as a MrBayes NEXUS file with a batch mrbayes block (D3, M10).

Taxa are named t1..tn in the NEXUS (sample IDs may contain '-', which NEXUS
treats as punctuation); the t-name -> sample map is written alongside.
The matrix is interleaved in blocks of BLOCK sites: MrBayes rejects words longer
than 99,990 characters, so one line per taxon fails on genome-scale matrices.
"""

BLOCK = 1000

cfg = snakemake.config["mrbayes"]
outgroup = snakemake.config["outgroup"]

matrix, name = {}, None
with open(snakemake.input[0]) as fh:
    for line in fh:
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            matrix[name] = []
        elif line:
            matrix[name].append(line)
taxa = sorted(matrix)
tname = {s: f"t{i}" for i, s in enumerate(taxa, 1)}
matrix = {s: "".join(matrix[s]) for s in taxa}
nchar = len(matrix[taxa[0]])

with open(snakemake.output.nexus, "w") as out:
    out.write("#NEXUS\n\nbegin data;\n")
    out.write(f"  dimensions ntax={len(taxa)} nchar={nchar};\n")
    out.write("  format datatype=protein missing=? gap=- interleave=yes;\n  matrix\n")
    for start in range(0, nchar, BLOCK):
        for s in taxa:
            out.write(f"  {tname[s]} {matrix[s][start : start + BLOCK]}\n")
        out.write("\n")
    out.write("  ;\nend;\n\nbegin mrbayes;\n")
    beagle = "yes" if cfg["beagle"] else "no"
    out.write(f"  set autoclose=yes nowarn=yes quitonerror=yes usebeagle={beagle};\n")
    out.write(f"  lset rates={cfg['rates']};\n")
    out.write(f"  prset aamodelpr={cfg['aamodel']};\n")
    if outgroup:
        out.write(f"  outgroup {tname[outgroup]};\n")
    out.write(
        f"  mcmc ngen={cfg['ngen']} samplefreq={cfg['samplefreq']} "
        f"printfreq={cfg['samplefreq']} nchains={cfg['nchains']} nruns={cfg['nruns']} "
        f"relburnin=yes burninfrac={cfg['burninfrac']};\n"
    )
    out.write(f"  sump relburnin=yes burninfrac={cfg['burninfrac']};\n")
    out.write(f"  sumt relburnin=yes burninfrac={cfg['burninfrac']};\n")
    out.write("  quit;\nend;\n")

with open(snakemake.output.taxa, "w") as out:
    out.write("nexus\tsample\n")
    for s in taxa:
        out.write(f"{tname[s]}\t{s}\n")

with open(snakemake.log[0], "w") as log:
    log.write(f"{len(taxa)} taxa, {nchar} sites written to NEXUS\n")
