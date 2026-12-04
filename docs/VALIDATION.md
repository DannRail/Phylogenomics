# Validation on real data

## paper18: the paper's 18 genomes (run 2026-12-01/02)

Reference: Menicucci et al. (2025), Fig. 4.

**Run.** A 96-core Linux server, pre-release code including D15 (D17 was added afterwards and run on the same outputs).
Config = repo template plus `outgroup: Cnym_IMI504889`. Helixer gene calls for all 18 genomes (D1),
`sco.min_occupancy` 1.0, Gblocks defaults (D4), RAxML PROTCATLG with 1000 bootstraps, FastTree.
MrBayes is off: a 1e6-generation run on 4.85 M sites would take months, so it was not run.
Timings from file timestamps: supermatrix done 11:09; RAxML (32 threads) done 12:00, about 50 min;
FastTree (16 threads) done 13:29, about 2 h 20 min. A first run, which stopped at the Gblocks-emptied SCO that led to D15, had taken 4 h 17 min for Helixer, OrthoFinder and the first SCO alignments.

### Numbers

| | Paper | This run |
|---|---|---|
| Orthogroups | 19,218 | 19,909 |
| Orthogroups with all 18 genomes | 8,552 | n/a |
| Single-copy orthogroups | 7,830 | 10,202 selected, 8 emptied by Gblocks, **10,194 used** |
| Supermatrix sites | 3,900,074 | **4,850,842** |
| Missing data | n/a | 0 % |

There are more SCOs than the paper had orthogroups with all genomes present. The likely cause is gene prediction (Helixer here, Augustus in the paper).

### Topology (rooted on *C. nymphaeae* IMI 504889)

RAxML and FastTree give the same topology (RF = 0). All nodes have bootstrap 100 / SH-like 1.000, except
(05-161, 05-200): 63 / 0.988 (paper RAxML: 58.5).

**Same as the paper:**
- The grey *Rumohra* clade: Cfil CBS 101611 + 05-* + H-* (bootstrap 100).
- The backbone, from the outgroup in: (Cpar, Clim, Cmel), then Ccus, then (Cabs, (Clup, Clup)), then Ccos, then Ctam sister to the *Rumohra* clade.
  The Ctam node gets bootstrap 100 here; the paper's support is 1.00/0.98/53.90/79.
- The 05 clade, (05-155, (05-161, 05-200)), and the H clade, (H-8, (H-3, (H-19, H-24))).

**Different from the paper (2 nodes):**

| Node | Paper | This run |
|---|---|---|
| Inside the *Rumohra* clade | Cfil, (05-*, H-*) | H-*, (Cfil, 05-*): 100 / 1.000, internal branch 0.0007 |
| Cpar / Clim / Cmel | Cpar, (Clim, Cmel): 1.00/1.00/1.00/97 | Cmel, (Cpar, Clim): 100 / 1.000 |

### Why the two nodes differ (2026-12-03)

**Model: ruled out.** RAxML `PROTCATGTR` on the same supermatrix (run outside the workflow) gives the same topology as
`PROTCATLG` (RF = 0), so both differences remain.

**Gene and site concordance (D17).** 10,194 IQ-TREE gene trees (`-m MFP`) and 100-quartet parsimony sCF, scored on
the RAxML tree and, outside the workflow, on the paper's topology (same gene trees and supermatrix, seed 1).
Counts are gene trees out of 10,194. sCF has 33 % as the no-signal value.

| Node | Resolution | Gene trees | sCF |
|---|---|---|---|
| Cpar / Clim / Cmel | (Cpar, Clim), this run | 1,587 | 35.5 |
| | **(Clim, Cmel), paper** | **1,733** | 34.3 |
| | (Cpar, Cmel) | 1,273 | 30.2 |
| Inside the *Rumohra* clade | **(Cfil, 05), this run** | **637** | **40.1** |
| | (05, H), paper | 578 | 33.1 |
| | (Cfil, H) | 431 | 26.9 |

- Both nodes are close to a three-way tie. Bootstrap 100 there reflects 4.85 M sites, not agreement among genes.
- Cpar / Clim / Cmel: gene trees slightly favour the paper's (Clim, Cmel) (1,733 vs 1,587, χ² p = 0.011); sites slightly favour
  this run's (Cpar, Clim). Concatenation follows the sites. This node is unresolved; the paper's resolution is the gene-tree majority.
- *Rumohra* clade: genes (637 vs 578, p = 0.09) and sites (40 vs 33) both lean to (Cfil, 05), weakly. The paper's (05, H) is
  the second resolution, not ruled out.
- Under incomplete lineage sorting alone the two minority resolutions are about equally frequent. Here they are not, on
  either reference tree (p ≤ 4e-6 at both nodes). So something besides ILS shapes these gene trees: introgression,
  or systematic gene-tree error at internodes of 0.0007–0.0013 substitutions per site. These data do not separate the two.
- gDFP (genes decisive but discordant through polyphyly) is 55–89 % on most branches: most gene trees do not recover the
  neighbouring clades at all, since a typical gene has less than one substitution on these internodes. Compare gCF with gDF1/gDF2, not with 33.
- Elsewhere: (05-161, 05-200) (bootstrap 63) is contradicted by genes (383 vs 2,389 for an alternative) and by sites.
  Well supported (sCF 58–88): the *Rumohra* clade, the 05 clade, (H-19, H-24), the Clup pair, (Cpar, Clim, Cmel).

**Conclusion.** The pipeline reproduces the paper except at two near-polytomies, where the paper and this run each report
one of three resolutions that the data barely separate. The differences are not pipeline errors and not caused by the model.
The gene set (Helixer vs Augustus) cannot be tested, since the Augustus proteomes are not available.

### Open
- A Bayesian tree (MrBayes) is missing (MrBayes off, see above).
- Fig. 4 leaves the support of the paper's (05, H) node unlabelled.
