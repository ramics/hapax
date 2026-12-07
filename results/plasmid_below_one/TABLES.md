# plasmid_below_one — tables

Generated from `results/plasmid_below_one/plasmid_below_one_s1.json` by `experiments/plasmid_below_one_tables.py`. Seed 1. Declaration `plasmid_below_one.json` sha256 `35375a391ec59e65…`.

## 1. The arms, what the cascade does to each, and the ceiling that follows

`protein tier` is the share of an arm on which any viral HSP reaches the operating bitscore. It is a hard ceiling on every curve below: the cascade can only remove calls, so no threshold, rule or classifier can lift an arm above it.

| arm | asked | protein tier | contest | after witness | after gate | rate | ≥95% id over ≥50 aa | ceiling |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `neg_plasmid_b1500` | 995 | 377 | 188 | 137 | 107 | 10.75% | 4.42% | 37.89% |
| `nonrefseq_dsDNAphage_b1500` | 400 | 260 | 245 | 238 | 236 | 59.00% | 7.00% | 65.00% |
| `nonrefseq_RNA` | 365 | 365 | 365 | 365 | 365 | 100.00% | 88.77% | 100.00% |
| `timesplit_whole` | 934 | 911 | 911 | 910 | 910 | 97.43% | 29.98% | 97.54% |
| `neg_plasmid_b1500_shuffled` | 995 | 0 | 0 | 0 | 0 | 0.00% | 0.00% | 0.00% |
| `nonrefseq_dsDNAphage_b1500_shuffled` | 399 | 0 | 0 | 0 | 0 | 0.00% | 0.00% | 0.00% |
| `nonrefseq_RNA_shuffled` | 365 | 0 | 0 | 0 | 0 | 0.00% | 0.00% | 0.00% |

## 2. Arm R — the curve the shipped cascade already has

Negative denominators: 995 as labelled, 731 on the adjudicable tier of `results/plasmid_ambiguity/`. Every rate below is on both.

### Positives: `nonrefseq_dsDNAphage_b1500` (400 asked, 236 called)

| score | AUROC | AUROC clean tier | bootstrap 2.5–97.5% | at <1%: thr / plasmid / clean / recall | at <0.6%: thr / plasmid / clean / recall |
|---|---:|---:|---:|---|---|
| `R1_bits` | 0.7474 | 0.7664 | 0.7205–0.7733 | 399.0 / 0.90% / 0.14% / **7.25%** | 500.0 / 0.50% / 0.00% / **4.50%** |
| `R2_pident` | 0.7388 | 0.7605 | 0.7113–0.7648 | 97.9 / 0.90% / 0.14% / **5.50%** | 99.5 / 0.40% / 0.14% / **3.25%** |
| `R3_bits_per_aln_aa` | 0.7385 | 0.7597 | 0.7111–0.7653 | 1.961 / 0.90% / 0.00% / **4.50%** | 2.0 / 0.50% / 0.00% / **2.50%** |
| `R4_contest_margin` | 0.7488 | 0.7672 | 0.7232–0.7767 | 341.0 / 0.90% / 0.00% / **9.00%** | 494.0 / 0.50% / 0.00% / **3.75%** |

Shipped point: plasmid 10.75% (107), clean tier 7.52%, recall 59.00% (236).

### Positives: `nonrefseq_RNA` (365 asked, 365 called)

| score | AUROC | AUROC clean tier | bootstrap 2.5–97.5% | at <1%: thr / plasmid / clean / recall | at <0.6%: thr / plasmid / clean / recall |
|---|---:|---:|---:|---|---|
| `R1_bits` | 0.9997 | 1.0000 | 0.9993–0.9999 | 431.0 / 0.90% / 0.14% / **98.36%** | 505.0 / 0.50% / 0.00% / **98.36%** |
| `R2_pident` | 0.9939 | 0.9982 | 0.9906–0.9966 | 97.8 / 0.90% / 0.14% / **84.11%** | 99.7 / 0.40% / 0.14% / **81.37%** |
| `R3_bits_per_aln_aa` | 0.9941 | 0.9986 | 0.9911–0.9966 | 1.9444 / 0.90% / 0.00% / **85.21%** | 1.9974 / 0.50% / 0.00% / **77.26%** |
| `R4_contest_margin` | 0.9997 | 1.0000 | 0.9994–0.9999 | 361.0 / 0.90% / 0.00% / **100.00%** | 505.0 / 0.50% / 0.00% / **98.36%** |

Shipped point: plasmid 10.75% (107), clean tier 7.52%, recall 100.00% (365).

### Positives: `timesplit_whole` (934 asked, 910 called)

| score | AUROC | AUROC clean tier | bootstrap 2.5–97.5% | at <1%: thr / plasmid / clean / recall | at <0.6%: thr / plasmid / clean / recall |
|---|---:|---:|---:|---|---|
| `R1_bits` | 0.9808 | 0.9852 | 0.9750–0.9865 | 397.0 / 0.90% / 0.14% / **74.95%** | 501.0 / 0.50% / 0.00% / **70.24%** |
| `R2_pident` | 0.9580 | 0.9765 | 0.9484–0.9674 | 97.6 / 0.90% / 0.14% / **18.52%** | 99.5 / 0.40% / 0.14% / **6.75%** |
| `R3_bits_per_aln_aa` | 0.9564 | 0.9753 | 0.9460–0.9662 | 1.9408 / 0.90% / 0.00% / **7.39%** | 1.9974 / 0.50% / 0.00% / **4.50%** |
| `R4_contest_margin` | 0.9807 | 0.9851 | 0.9745–0.9864 | 339.0 / 0.90% / 0.00% / **77.73%** | 488.0 / 0.50% / 0.00% / **69.81%** |

Shipped point: plasmid 10.75% (107), clean tier 7.52%, recall 97.43% (910).

## 3. Arm T — every tool on one plane, and geNomad's rule ablated

VirSorter2's score table is its CALL table, so its curve exists only above its own --min-score 0.5 preset and its AUROC here is a lower bound. SPEC 12.18 records the same limit for its scored set.

VirSorter2 also writes `max_score = nan` into its own call table: 3 of its rows on `neg_plasmid_b1500`, 45 of its rows on `nonrefseq_dsDNAphage_b1500`. They are scored at +inf because the tool wrote them into the table it calls from, which means its `at <1%` row below is **the unscored rows themselves and not a threshold anyone can set**. Read it as: VirSorter2 cannot be placed below 1% on this unit.

| tool | arm | asked | answered | AUROC | clean tier | at <1% recall | at <0.6% recall |
|---|---|---:|---:|---:|---:|---:|---:|
| `genomad_full_markers` | `nonrefseq_dsDNAphage_b1500` | 400 | 399 | 0.9398 | 0.9597 | 35.00% | 26.50% |
| `genomad_full_markers` | `nonrefseq_RNA` | 365 | 365 | 0.9995 | 0.9999 | 98.90% | 98.90% |
| `genomad_full_markers__marker_component_only` | `nonrefseq_dsDNAphage_b1500` | 400 | 399 | 0.9115 | 0.9308 | 32.75% | 24.00% |
| `genomad_full_markers__marker_component_only` | `nonrefseq_RNA` | 365 | 365 | 0.9964 | 0.9989 | 98.63% | 97.81% |
| `genomad_full_markers__nn_component_only` | `nonrefseq_dsDNAphage_b1500` | 400 | 399 | 0.8456 | 0.8680 | 19.75% | 11.75% |
| `genomad_full_markers__nn_component_only` | `nonrefseq_RNA` | 365 | 365 | 0.9966 | 0.9971 | 95.62% | 90.96% |
| `genomad_reduced_markers` | `nonrefseq_dsDNAphage_b1500` | 400 | 399 | 0.9259 | 0.9428 | 43.25% | 38.00% |
| `genomad_reduced_markers__marker_component_only` | `nonrefseq_dsDNAphage_b1500` | 400 | 399 | 0.8792 | 0.8954 | 33.75% | 28.00% |
| `genomad_reduced_markers__nn_component_only` | `nonrefseq_dsDNAphage_b1500` | 400 | 399 | 0.8456 | 0.8680 | 19.75% | 11.75% |
| `virsorter2` | `nonrefseq_dsDNAphage_b1500` | 400 | 232 | 0.7431 | 0.7477 | 11.25% | 11.25% |

### The tools' own calls, at their own presets

| tool / arm | asked | answered | called | rate | called at score ≥0.5 | rate there |
|---|---:|---:|---:|---:|---:|---:|
| `genomad_full_markers/neg_plasmid_b1500` | 995 | 995 | 9 | 0.90% | — | — |
| `genomad_full_markers/nonrefseq_dsDNAphage_b1500` | 400 | 399 | 87 | 21.75% | — | — |
| `genomad_full_markers/nonrefseq_RNA` | 365 | 365 | 364 | 99.73% | — | — |
| `genomad_full_markers/timesplit_whole` | 934 | 934 | 854 | 91.43% | — | — |
| `genomad_full_markers/neg_plasmid_b1500_shuffled` | 995 | 995 | 0 | 0.00% | — | — |
| `genomad_full_markers/nonrefseq_dsDNAphage_b1500_shuffled` | 399 | 399 | 0 | 0.00% | — | — |
| `genomad_reduced_markers/neg_plasmid_b1500` | 995 | 995 | 6 | 0.60% | — | — |
| `genomad_reduced_markers/nonrefseq_dsDNAphage_b1500` | 400 | 399 | 69 | 17.25% | — | — |
| `virsorter2/neg_plasmid_b1500` | 995 | 115 | 115 | 11.56% | 115 | 11.56% |
| `virsorter2/nonrefseq_dsDNAphage_b1500` | 400 | 232 | 232 | 58.00% | 232 | 58.00% |

### The plane, read at one column of false-call rates

| plasmid rate | `hapax R1_bits` | `hapax R4_contest_margin` | `genomad_full_markers` | `genomad_full_markers__marker_component_only` | `genomad_full_markers__nn_component_only` | `genomad_reduced_markers` | `genomad_reduced_markers__marker_component_only` | `genomad_reduced_markers__nn_component_only` | `virsorter2` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.50% | 3.75% | 3.00% | 24.25% | 21.75% | 11.75% | 38.00% | 26.75% | 11.75% | 11.25% |
| 0.60% | 4.50% | 3.75% | 26.50% | 24.00% | 11.75% | 38.00% | 28.00% | 11.75% | 11.25% |
| 1.00% | 7.25% | 9.00% | 35.00% | 32.75% | 19.75% | 43.25% | 33.75% | 19.75% | 11.25% |
| 2.00% | 15.75% | 18.50% | 48.25% | 44.00% | 26.50% | 50.25% | 48.00% | 26.50% | 11.25% |
| 3.00% | 22.50% | 28.25% | 60.50% | 55.00% | 30.50% | 56.25% | 53.25% | 30.50% | 28.50% |
| 5.00% | 37.50% | 38.50% | 72.75% | 63.25% | 38.00% | 66.75% | 64.00% | 38.00% | 36.00% |
| 7.54% | 47.00% | 50.25% | 79.00% | 74.75% | 45.75% | 72.25% | 65.25% | 45.75% | 46.50% |
| 10.75% | 58.50% | 58.25% | 85.00% | 75.00% | 55.25% | 79.00% | 70.00% | 55.25% | 55.75% |
| 20.00% | 59.00% | 59.00% | 92.25% | 82.00% | 70.50% | 87.75% | 75.25% | 70.50% | 58.00% |
| 38.00% | 59.00% | 59.00% | 97.25% | 94.75% | 88.00% | 96.25% | 87.50% | 88.00% | 58.00% |

Highest recall each curve reaches at any threshold: `hapax R1_bits` 59.00%, `hapax R4_contest_margin` 59.00%, `genomad_full_markers` 99.75%, `genomad_full_markers__marker_component_only` 99.75%, `genomad_full_markers__nn_component_only` 99.75%, `genomad_reduced_markers` 99.75%, `genomad_reduced_markers__marker_component_only` 99.75%, `genomad_reduced_markers__nn_component_only` 99.75%, `virsorter2` 58.00%.

## 4. Arm O — the oracle ceiling, which is not a shippable rule

arm G's declared aggregation grid with geNomad's OWN per-gene marker classes in place of a Pfam-name proxy: an upper bound on any per-gene plasmid-evidence rule, declared unshippable because it makes hapax's specificity a function of the tool it is benchmarked against.

| rule | plasmid after | clean tier after | removed | phage fragment calls lost | RNA calls lost | whole-genome calls lost |
|---|---:|---:|---:|---:|---:|---:|
| `any_plasmid_gene` | 7.14% | 4.10% | 36 | 3 of 236 | 0 | 20 of 910 |
| `plasmid_genes_outnumber_viral` | 7.54% | 4.38% | 32 | 1 of 236 | 0 | 0 of 910 |
| `plasmid_score_sum_exceeds_viral` | 7.34% | 4.24% | 34 | 2 of 236 | 0 | 0 of 910 |
| `a_plasmid_hallmark` | 10.15% | 6.84% | 6 | 0 of 236 | 0 | 0 of 910 |
| `any_plasmid_gene_excluding_the_called_gene` | 8.54% | 5.47% | 22 | 0 of 236 | 0 | 20 of 910 |
| `plasmid_genes_outnumber_viral_excluding_the_called_gene` | 8.54% | 5.47% | 22 | 0 of 236 | 0 | 0 of 910 |
| `plasmid_score_sum_exceeds_viral_excluding_the_called_gene` | 8.54% | 5.47% | 22 | 0 of 236 | 0 | 0 of 910 |
| `a_plasmid_hallmark_excluding_the_called_gene` | 10.55% | 7.39% | 2 | 0 of 236 | 0 | 0 of 910 |

### C4, the positive census: what the oracle actually read

| arm | calls | calls with a resolved marker | genes on those calls | genes whose marker resolved |
|---|---:|---:|---:|---:|
| `neg_plasmid_b1500` | 107 | 80 | 325 | 166 |
| `nonrefseq_dsDNAphage_b1500` | 236 | 221 | 812 | 535 |

### The marker classes on each arm's calls

| arm | `CP` | `CV` | `PC` | `PP` | `PV` | `VC` | `VP` | `VV` | `unmarked` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `neg_plasmid_b1500` | 2 | 1 | 8 | 23 | 17 | 1 | 83 | 31 | 159 |
| `nonrefseq_dsDNAphage_b1500` | 0 | 1 | 0 | 0 | 1 | 14 | 152 | 367 | 277 |

## 5. Arm S — the supervised classifier, on splits grouped by source record

343 calls, 236 of them positive.

| pass | AUROC | clean tier | bootstrap | at <1% recall | at <0.6% recall |
|---|---:|---:|---:|---:|---:|
| `all_features` | 0.7556 | 0.7699 | 0.7295–0.7826 | 18.75% | 6.00% |
| `no_name_derived_features` | 0.7544 | 0.7687 | 0.7276–0.7820 | 17.00% | 14.75% |

### K4, the degeneracy census: a near-constant model reads at the ceiling

| pass | fold | n train | n test | predicted mean | min | max | spread |
|---|---:|---:|---:|---:|---:|---:|---:|
| `all_features` | 0 | 274 | 69 | 0.7152 | 0.2032 | 0.9616 | 0.7584 |
| `all_features` | 1 | 274 | 69 | 0.7033 | 0.3034 | 0.9553 | 0.652 |
| `all_features` | 2 | 274 | 69 | 0.6632 | 0.2926 | 0.9504 | 0.6578 |
| `all_features` | 3 | 275 | 68 | 0.6702 | 0.2713 | 0.9608 | 0.6895 |
| `all_features` | 4 | 275 | 68 | 0.6962 | 0.3471 | 0.9657 | 0.6186 |
| `no_name_derived_features` | 0 | 274 | 69 | 0.7127 | 0.254 | 0.9409 | 0.6869 |
| `no_name_derived_features` | 1 | 274 | 69 | 0.7068 | 0.2233 | 0.9391 | 0.7159 |
| `no_name_derived_features` | 2 | 274 | 69 | 0.6608 | 0.2553 | 0.9408 | 0.6855 |
| `no_name_derived_features` | 3 | 275 | 68 | 0.6856 | 0.397 | 0.9479 | 0.5509 |
| `no_name_derived_features` | 4 | 275 | 68 | 0.6769 | 0.3776 | 0.9459 | 0.5684 |

## 6. What each operating point costs where this project operates

the committed bitscore grid of results/rna_margin/ over the 152-genome divergent panel, read at the bitscore each operating point implies. An UPPER BOUND on the cascade's retention under the same floor, not the cascade's own.

For comparison, the shipped cascade: 142 of 160 (88.8%) at 0.50% of the real background arm, results/distant_range/cascade.json.

| operating point | bitscore | between grid rungs | panel retention | DNA | RNA | that rung's background rate |
|---|---:|---|---:|---:|---:|---:|
| `R1_bits_at_1pct` | 399.0 | [300, 500] | 40.2% | 30.9% | 50.1% | 0.28% |
| `R1_bits_at_0.6pct` | 500.0 | [500, 500] | 32.2% | 23.1% | 41.9% | 0.1% |

## 7. C5 — the fixed-total random null

pool both arms' calls, remove the same TOTAL at random, count how many land on the positive arm (results/mobile_gene_gate/, imported).

| rule | removed on the negative arm | on the positive arm | expected at random | draws at or below the measured cost |
|---|---:|---:|---:|---:|
| `any_plasmid_gene` | 36 | 3 | 26.83 | 0 of 2000 |
| `plasmid_genes_outnumber_viral` | 32 | 1 | 22.71 | 0 of 2000 |
| `plasmid_score_sum_exceeds_viral` | 34 | 2 | 24.77 | 0 of 2000 |
| `a_plasmid_hallmark` | 6 | 0 | 4.13 | 0 of 2000 |
| `any_plasmid_gene_excluding_the_called_gene` | 22 | 0 | 15.14 | 0 of 2000 |
| `plasmid_genes_outnumber_viral_excluding_the_called_gene` | 22 | 0 | 15.14 | 0 of 2000 |
| `plasmid_score_sum_exceeds_viral_excluding_the_called_gene` | 22 | 0 | 15.14 | 0 of 2000 |
| `a_plasmid_hallmark_excluding_the_called_gene` | 2 | 0 | 1.38 | 167 of 2000 |

## 8. Inputs that are committed results of merged pull requests

| input | sha256 |
|---|---|
| `mobile_gene_gate` (results/mobile_gene_gate/mobile_gene_gate_plasmid_s1.json) | `73c1f0ca9056bd79…` |
| `plasmid_ambiguity_tiers` (results/plasmid_ambiguity/tiers.tsv) | `0217004a72a2bade…` |
| `rna_margin bitscore grid` (results/rna_margin/rule.json) | `8f7ea71a624d1a23…` |

Provenance: git `b121b437b063`, dirty `True`, script `aadec0352bdb9c19`, code `dd6a90ece18f06dc`.
