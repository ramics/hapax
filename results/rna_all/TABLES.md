# "All the RNA": a looser operating point inside the RNA scope, priced

Generated from `rna_all_s1.json` by `experiments/rna_all_tables.py`. Declaration `rna_all.json`, sha256 `7262ff1f18138a2e…`. Seed 1.

## 1. Amendment 2: the declared axis was the wrong one

**Declared:** a sweep of the operating bitscore from 50 down to 25. **What it does:** nothing below about 40 bits, because region_contest.read_hsps drops every HSP above E = 1e-5 before any bitscore applies. **The tell:** the protein tier saturates and the shuffled arm reads exactly 0 at every declared bitscore although its hit table holds rows.

every manifest pins experiments/rna_all.json by sha256; editing a pre-registration breaks the link to the runs that cite it. The declared axis's saturation is reported as the measurement that found this.

**The wider consequence.** every 'operating bitscore 50' this project has reported is conditional on an E-value of 1e-5 that no table carries. region_contest.read_hsps now takes the value as a keyword so it can be swept without a second parser; its default is unchanged.

## 1b. Amendment 3: the label table had its own operating point

**What went wrong:** the label table was built from the hit tables AS READ at the shipped significance, so a subject reachable only at a looser E-value was absent from it, labelled 'unresolved', and read as not-RNA - which refuses exactly the calls the looser points exist to admit. **The tell:** with four arms the production library read 343 in scope at E = 1e-3 and with eight arms 351, from the same hit tables. The answer depended on which other arms were in the invocation. **How it was found:** running the grid twice with different arm sets, which was not a test aimed at this.

**The fix.** the table is built from every subject in every hit file at ANY E-value, and grid_point RAISES on a subject reachable at the point being read but absent from the table. Two tests separate 'absent' (an error) from 'present but outside every known lineage' (the declared unresolved class).

## 2. The declared grid, saturating

| arm | b50 | b40 | b35 | b30 | b25 |
|---|---|---|---|---|---|
| the production library, 45,180 contigs | 321 | 329 | 329 | 329 | 329 |
| its dinucleotide-shuffled twin | 0 | 0 | 0 | 0 | 0 |
| RNA, 500 nt | 363 | 363 | 363 | 363 | 363 |
| RNA 500 nt, shuffled | 0 | 0 | 0 | 0 | 0 |
| plasmid fragments (negative) | 0 | 0 | 0 | 0 | 0 |
| dsDNA phage fragments | 0 | 0 | 0 | 0 | 0 |
| divergent panel, genomes, id35 | 75 | 75 | 75 | 75 | 75 |
| divergent panel, genomes, id25 | 57 | 57 | 57 | 57 | 57 |
| divergent panel, fragments, id35 | 216 | 216 | 216 | 216 | 216 |
| divergent panel, fragments, id25 | 53 | 53 | 53 | 53 | 53 |

In-scope calls. The columns below 40 bits are identical to the 40-bit column on every arm, which is amendment 2's tell: the E-value filter has already removed everything the lower floors would have admitted.

## 3. The real axis (post hoc), at bitscore 35

| arm | asked | E=1e-5 | E=1e-3 | E=0.1 | E=1 |
|---|---:|---:|---:|---:|---:|
| the production library, 45,180 contigs | 45180 | 329 | 353 | 396 | 420 |
| its dinucleotide-shuffled twin | 45180 | 0 | 0 | 19 | 47 |
| RNA, 500 nt | 365 | 363 | 363 | 364 | 364 |
| RNA 500 nt, shuffled | 365 | 0 | 0 | 0 | 0 |
| plasmid fragments (negative) | 995 | 0 | 0 | 1 | 2 |
| dsDNA phage fragments | 400 | 0 | 0 | 0 | 0 |
| divergent panel, genomes, id35 | 160 | 75 | 75 | 77 | 78 |
| divergent panel, genomes, id25 | 160 | 57 | 59 | 63 | 63 |
| divergent panel, fragments, id35 | 4552 | 216 | 226 | 249 | 260 |
| divergent panel, fragments, id25 | 4552 | 53 | 59 | 72 | 78 |

## 4. What the loosening buys, and what it costs, per point

| E | bits | extra RNA on the real library | shuffled contigs in scope | named-cellular false calls | plasmid in scope | dsDNA phage in scope | panel fragments id35 | panel fragments id25 | panel genomes id25 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1e-5 | 50 | +0 | 0 | 0 of 14934 (0.000%) | 0 | 0 | 216 | 53 | 57 |
| 1e-5 | 35 | +8 | 0 | 0 of 14934 (0.000%) | 0 | 0 | 216 | 53 | 57 |
| 1e-5 | 25 | +8 | 0 | 0 of 14934 (0.000%) | 0 | 0 | 216 | 53 | 57 |
| 0.001 | 50 | +1 | 0 | 0 of 14934 (0.000%) | 0 | 0 | 220 | 54 | 58 |
| 0.001 | 35 | +32 | 0 | 0 of 14934 (0.000%) | 0 | 0 | 226 | 59 | 59 |
| 0.001 | 25 | +32 | 0 | 0 of 14934 (0.000%) | 0 | 0 | 226 | 59 | 59 |
| 0.1 | 50 | +1 | 0 | 0 of 14934 (0.000%) | 0 | 0 | 220 | 54 | 58 |
| 0.1 | 35 | +75 | 19 | 13 of 14934 (0.087%) | 1 | 0 | 249 | 72 | 63 |
| 0.1 | 25 | +82 | 29 | 18 of 14934 (0.121%) | 1 | 0 | 249 | 72 | 63 |
| 1 | 50 | +1 | 0 | 0 of 14934 (0.000%) | 0 | 0 | 220 | 54 | 58 |
| 1 | 35 | +99 | 47 | 23 of 14934 (0.154%) | 2 | 0 | 260 | 78 | 63 |
| 1 | 25 | +229 | 215 | 84 of 14934 (0.562%) | 2 | 0 | 261 | 78 | 63 |

The plasmid and dsDNA phage columns are in-scope counts out of 995 and 400. The panel columns are in-scope calls with the tier's relatives removed from the index.

## 5. Why the loosening is affordable: the scope gate's own removal

| arm | point | protein tier | contest survivors | calls | in scope | removed by the scope gate |
|---|---|---:|---:|---:|---:|---:|
| the production library, 45,180 contigs | `b50_m0_won` | 5442 | 1095 | 752 | 321 | 57.314% |
| the production library, 45,180 contigs | `e0.001_b35_m0_won` | 6500 | 1323 | 925 | 353 | 61.838% |
| the production library, 45,180 contigs | `e0.1_b35_m0_won` | 7695 | 1643 | 1218 | 396 | 67.488% |
| the production library, 45,180 contigs | `e1_b25_m0_won` | 10626 | 2803 | 2350 | 550 | 76.596% |
| its dinucleotide-shuffled twin | `b50_m0_won` | 0 | 0 | 0 | 0 | — |
| its dinucleotide-shuffled twin | `e0.001_b35_m0_won` | 2 | 2 | 2 | 0 | 100.000% |
| its dinucleotide-shuffled twin | `e0.1_b35_m0_won` | 161 | 161 | 158 | 19 | 87.975% |
| its dinucleotide-shuffled twin | `e1_b25_m0_won` | 1628 | 1574 | 1554 | 215 | 86.165% |
| RNA, 500 nt | `b50_m0_won` | 363 | 363 | 363 | 363 | 0.000% |
| RNA, 500 nt | `e0.001_b35_m0_won` | 363 | 363 | 363 | 363 | 0.000% |
| RNA, 500 nt | `e0.1_b35_m0_won` | 364 | 364 | 364 | 364 | 0.000% |
| RNA, 500 nt | `e1_b25_m0_won` | 364 | 364 | 364 | 364 | 0.000% |
| RNA 500 nt, shuffled | `b50_m0_won` | 0 | 0 | 0 | 0 | — |
| RNA 500 nt, shuffled | `e0.001_b35_m0_won` | 0 | 0 | 0 | 0 | — |
| RNA 500 nt, shuffled | `e0.1_b35_m0_won` | 2 | 2 | 2 | 0 | 100.000% |
| RNA 500 nt, shuffled | `e1_b25_m0_won` | 13 | 13 | 13 | 4 | 69.231% |
| plasmid fragments (negative) | `b50_m0_won` | 377 | 188 | 137 | 0 | 100.000% |
| plasmid fragments (negative) | `e0.001_b35_m0_won` | 414 | 208 | 159 | 0 | 100.000% |
| plasmid fragments (negative) | `e0.1_b35_m0_won` | 464 | 245 | 195 | 1 | 99.487% |
| plasmid fragments (negative) | `e1_b25_m0_won` | 521 | 273 | 225 | 2 | 99.111% |
| dsDNA phage fragments | `b50_m0_won` | 260 | 245 | 238 | 0 | 100.000% |
| dsDNA phage fragments | `e0.001_b35_m0_won` | 282 | 267 | 259 | 0 | 100.000% |
| dsDNA phage fragments | `e0.1_b35_m0_won` | 296 | 281 | 274 | 0 | 100.000% |
| dsDNA phage fragments | `e1_b25_m0_won` | 315 | 297 | 290 | 0 | 100.000% |
| divergent panel, genomes, id35 | `b50_m0_won` | 148 | 146 | 145 | 75 | 48.276% |
| divergent panel, genomes, id35 | `e0.001_b35_m0_won` | 150 | 148 | 148 | 75 | 49.324% |
| divergent panel, genomes, id35 | `e0.1_b35_m0_won` | 151 | 150 | 150 | 77 | 48.667% |
| divergent panel, genomes, id35 | `e1_b25_m0_won` | 152 | 151 | 151 | 78 | 48.344% |
| divergent panel, genomes, id25 | `b50_m0_won` | 122 | 118 | 116 | 57 | 50.862% |
| divergent panel, genomes, id25 | `e0.001_b35_m0_won` | 124 | 120 | 119 | 59 | 50.420% |
| divergent panel, genomes, id25 | `e0.1_b35_m0_won` | 127 | 123 | 123 | 63 | 48.780% |
| divergent panel, genomes, id25 | `e1_b25_m0_won` | 129 | 125 | 125 | 63 | 49.600% |
| divergent panel, fragments, id35 | `b50_m0_won` | 2226 | 1955 | 1869 | 216 | 88.443% |
| divergent panel, fragments, id35 | `e0.001_b35_m0_won` | 2481 | 2204 | 2122 | 226 | 89.350% |
| divergent panel, fragments, id35 | `e0.1_b35_m0_won` | 2741 | 2444 | 2360 | 249 | 89.449% |
| divergent panel, fragments, id35 | `e1_b25_m0_won` | 2935 | 2634 | 2556 | 261 | 89.789% |
| divergent panel, fragments, id25 | `b50_m0_won` | 409 | 330 | 318 | 53 | 83.333% |
| divergent panel, fragments, id25 | `e0.001_b35_m0_won` | 537 | 418 | 406 | 59 | 85.468% |
| divergent panel, fragments, id25 | `e0.1_b35_m0_won` | 710 | 536 | 519 | 72 | 86.127% |
| divergent panel, fragments, id25 | `e1_b25_m0_won` | 821 | 618 | 601 | 78 | 87.022% |

The last column is the share of this arm's raw calls that the Orthornavirae scope removes. It is what makes a looser floor affordable: the floor admits more calls on every arm, and the scope removes nearly all of the ones it admits on the noise arms.

## 6. The contest margin is not monotone

25 of 90 grid points lose a call the shipped point had, and every one of them is a point where the contest margin was loosened: `b25_m-25_won` (−1), `b25_m-50_won` (−1), `b30_m-25_won` (−1), `b30_m-50_won` (−1), and so on. A negative margin lets a cellular rival stay in the contest too, so a call the shipped point keeps can be taken off it. Loosening an axis is not the same as gaining calls, and the bitscore and E-value axes lose none.

## 7. Where the extra calls land, by the committed fate partition

Read from `results/contig_fates/contig_fates_s1.tsv` (sha256 `2c38df2d98da546c…`).

| fate | contigs in the library |
|---|---:|
| named cellular, ribosomal or taxonomic background | 14934 |
| named by the protein index the run never opened | 12951 |
| residue: nothing reached it | 7899 |
| viral protein hit, refused by the false-call gates | 5062 |
| residue: curated family placed | 3361 |
| reported as a viral call | 742 |
| residue: a raw call its own control could not keep | 173 |
| residue: structural superfamily placed only | 58 |

**b35_m0_won** — 8 extra in-scope calls:

| fate of the contig | extra calls |
|---|---:|
| residue: a raw call its own control could not keep | 4 |
| reported as a viral call | 2 |
| residue: curated family placed | 2 |

**e0.001_b35_m0_won** — 32 extra in-scope calls:

| fate of the contig | extra calls |
|---|---:|
| residue: a raw call its own control could not keep | 13 |
| reported as a viral call | 8 |
| residue: nothing reached it | 5 |
| residue: curated family placed | 4 |
| viral protein hit, refused by the false-call gates | 2 |

**e0.1_b35_m0_won** — 75 extra in-scope calls:

| fate of the contig | extra calls |
|---|---:|
| residue: a raw call its own control could not keep | 20 |
| residue: nothing reached it | 18 |
| named cellular, ribosomal or taxonomic background | 13 |
| reported as a viral call | 12 |
| residue: curated family placed | 7 |
| viral protein hit, refused by the false-call gates | 3 |
| named by the protein index the run never opened | 2 |

**e1_b25_m0_won** — 229 extra in-scope calls:

| fate of the contig | extra calls |
|---|---:|
| named cellular, ribosomal or taxonomic background | 84 |
| residue: nothing reached it | 77 |
| residue: a raw call its own control could not keep | 20 |
| residue: curated family placed | 20 |
| reported as a viral call | 18 |
| viral protein hit, refused by the false-call gates | 5 |
| named by the protein index the run never opened | 3 |
| residue: structural superfamily placed only | 2 |

## 8. Are the extra calls nameable or diffuse?

| arm | point | extra | distinct products | share in the top three | commonest |
|---|---|---:|---:|---:|---|
| prod_contigs | `e0.001_b35_m0_won` | 32 | 24 | 28.1% | 4× maturation protein, 3× rna-dependent rna polymerase, 2× putative viral capsid |
| prod_contigs | `e0.1_b35_m0_won` | 75 | 39 | 26.7% | 8× maturation protein, 6× polyprotein, 6× rna-dependent rna polymerase |
| prod_contigs | `e1_b25_m0_won` | 229 | 99 | 27.1% | 24× rna-dependent rna polymerase, 21× polyprotein, 17× maturation protein |
| prod_shuffled | `e0.1_b35_m0_won` | 19 | 16 | 31.6% | 4× polyprotein, 1× overlapping protein/movement protein, 1× putative glycoprotein |
| prod_shuffled | `e1_b25_m0_won` | 215 | 125 | 22.8% | 26× polyprotein, 15× rna-dependent rna polymerase, 8× rna-directed rna polymerase |
| nonrefseq_RNA_b500 | `e0.1_b35_m0_won` | 1 | 1 | 100.0% | 1× maturation protein |
| nonrefseq_RNA_b500 | `e1_b25_m0_won` | 1 | 1 | 100.0% | 1× maturation protein |
| nonrefseq_RNA_b500_shuffled | `e1_b25_m0_won` | 4 | 4 | 75.0% | 1× orf1ab polyprotein, 1× gag-pol fusion protein, 1× rna-dependent rna polymerase |
| neg_plasmid_b1500 | `e0.1_b35_m0_won` | 1 | 1 | 100.0% | 1× replicase protein |
| neg_plasmid_b1500 | `e1_b25_m0_won` | 2 | 2 | 100.0% | 1× replicase protein, 1× gene ii product |
| panel_genomes@id35 | `e0.1_b35_m0_won` | 2 | 1 | 100.0% | 2× replication associated protein |
| panel_genomes@id35 | `e1_b25_m0_won` | 3 | 2 | 100.0% | 2× replication associated protein, 1× tail fiber protein |
| panel_genomes@id25 | `e0.001_b35_m0_won` | 2 | 2 | 100.0% | 1× coat protein, 1× polyprotein |
| panel_genomes@id25 | `e0.1_b35_m0_won` | 6 | 5 | 66.7% | 2× coat protein, 1× envelope, 1× maturation protein |
| panel_genomes@id25 | `e1_b25_m0_won` | 6 | 5 | 66.7% | 2× coat protein, 1× envelope, 1× maturation protein |
| panel_fragments@id35 | `e0.001_b35_m0_won` | 10 | 9 | 40.0% | 2× hypothetical protein, 1× hypothetical protein qkj68_gp3, 1× 1a |
| panel_fragments@id35 | `e0.1_b35_m0_won` | 33 | 24 | 27.3% | 5× polyprotein, 2× glycoprotein, 2× 1ab |
| panel_fragments@id35 | `e1_b25_m0_won` | 45 | 31 | 28.9% | 7× polyprotein, 3× hypothetical protein, 3× rna-dependent rna polymerase |
| panel_fragments@id25 | `e0.001_b35_m0_won` | 6 | 5 | 66.7% | 2× coat protein, 1× rt, 1× polyprotein |
| panel_fragments@id25 | `e0.1_b35_m0_won` | 19 | 16 | 31.6% | 3× coat protein, 2× polyprotein, 1× hypothetical protein 2 |
| panel_fragments@id25 | `e1_b25_m0_won` | 25 | 20 | 32.0% | 3× coat protein, 3× polyprotein, 2× glycoprotein |
| prod_contigs_on_the_named_cellular_partition | `e0.1_b35_m0_won` | 13 | 11 | 38.5% | 3× replicase, 1× nsp6 (hydrophobic domain), 1× orf2 |
| prod_contigs_on_the_named_cellular_partition | `e1_b25_m0_won` | 84 | 41 | 25.0% | 9× rna-dependent rna polymerase, 7× replicase, 5× polyprotein |

## 9. The label table

203616 distinct subjects, 99.7240% resolved against a floor of 99%. dna 188812, reverse_transcribing 1672, rna 12570, unresolved 562.

Built from every subject in every hit file at **any** E-value, not from the tables read at the shipped significance — see the run script's trap 2.

## 10. Provenance

| field | value |
|---|---|
| `code_sha256` | `da07ca966a9d8f0e` |
| `git_sha` | `0a14c2863a0fd247416f88a76669305f06f8a16d` |
| `git_sha_source` | `repo` |
| `modules_sha256` | `{'experiments/berlin_io.py': '2357f8fa390b9b2a', 'experiments/codon_assembler/experiments/common.py': '4fe666dfe8bc5766', 'experiments/distant_range.py': 'bac6840b7e548e90', 'experiments/dna_arm.py': '5264268c497e711f', 'experiments/false_call_cut.py': '0776f56faec90e39', 'experiments/library_facts.py': '057c46d53c7a3abd', 'experiments/loud.py': 'f4092b57016034c2', 'experiments/matched_specificity.py': 'fa76e1cdd6a0ff61', 'experiments/opensource_bench.py': '7d82ec47f0c5e3c4', 'experiments/opensource_bench_protein_tier.py': '866440ecc2a6bd73', 'experiments/opensource_bench_report.py': 'd52e87c11cfd6e87', 'experiments/plasmid_below_one.py': 'aadec0352bdb9c19', 'experiments/plasmid_calls.py': 'd034f7973ce32551', 'experiments/provenance.py': '392798d6f6b2b2f4', 'experiments/reference_classes.py': '703ce8eaee3ad9ad', 'experiments/region_contest.py': 'ffaaa509af1a4adb', 'experiments/residue_report.py': '2000082e2ec24120', 'experiments/rna_only_scope.py': '0d12ef18fda4582e', 'experiments/search_hits.py': 'bf8df74ed64dbe91', 'experiments/shuffle_control.py': '1185d0c48296a803', 'experiments/spike_holdout.py': 'edb9fe7af6a5d06c', 'experiments/subtract_known.py': '8fe97eb5c6c50170', 'experiments/viral_call_arms.py': '218fcf23e4717b64'}` |
| `script_sha256` | `5a83fa47da2c5260` |
| `tree_dirty` | `False` |

