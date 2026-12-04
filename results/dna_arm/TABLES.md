# `results/dna_arm/` — generated tables

Written by `experiments/dna_arm_tables.py` from `dna_arm_s1.json`. Nothing here is typed.

Declaration `experiments/dna_arm.json` sha256 `36ed42316c7049f8…`, panel `experiments/dna_panel.json` sha256 `06982e996d379444…`.

The declaration has been amended since the earlier stages ran, so their manifests hold an earlier hash: `dna_arm_build_s1.json` `1639989ea4783aa1…`, `dna_arm_tiers_s1.json` `1639989ea4783aa1…`. The amendments are dated in the declaration; each says what it corrects and what it cost.


## 1. The panel

40 genomes, 20 DNA and 20 RNA, 1240 ladder rows including the shuffled null.


## 2. The rung axis, as realised amino-acid identity

| rung | median aa identity achieved | sequences with any hit to their own proteins |
|---|---:|---:|
| r00 | 100.0% | 40 |
| r05 | 86.4% | 200 |
| r10 | 72.5% | 200 |
| r20 | 49.8% | 200 |
| r30 | 35.0% | 200 |
| r40 | 27.5% | 197 |

## 3. Retention down the ladder, with the null and the false-call rate

Every row is one tool at one setting. The last two columns are the same setting's shuffled null and its rate on 2,000 real Kraken2-named contigs — an upper bound by name, not a false-call rate.

| run | r00 | r05 | r10 | r20 | r30 | r40 | shuffled | background |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| hapax_none | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 96.5% | 0.0% | 18.10% |
| hapax_self | 100.0% | 98.0% | 99.0% | 98.0% | 97.0% | 90.0% | 0.0% | 18.10% |
| hapax_id90 | 100.0% | 98.0% | 99.0% | 97.5% | 95.5% | 84.5% | 0.0% | *not run* |
| hapax_id70 | 100.0% | 98.0% | 98.5% | 96.0% | 93.0% | 72.5% | 0.0% | *not run* |
| hapax_id50 | 100.0% | 98.0% | 98.5% | 96.0% | 87.0% | 41.0% | 0.0% | 18.05% |
| hapax_id30 | 92.5% | 92.0% | 87.5% | 72.5% | 37.5% | 8.5% | 0.0% | *not run* |
| hapax_none_vsens | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 98.5% | 2.5% | 22.75% |
| hapax_self_vsens | 100.0% | 100.0% | 99.5% | 98.5% | 97.0% | 93.5% | 2.5% | 22.75% |
| genomad_full | 97.5% | 94.5% | 90.5% | 79.0% | 54.0% | 16.5% | 0.5% | 0.10% *(scored 2000)* |
| genomad_full_s75 | 97.5% | 96.0% | 91.5% | 81.5% | 62.5% | 29.5% | 1.0% | 0.15% *(scored 2000)* |
| genomad_full_relaxed | 97.5% | 99.0% | 98.5% | 95.5% | 93.5% | 94.5% | 60.5% | 47.15% *(scored 2000)* |
| genomad_full_s75_relaxed | 97.5% | 99.0% | 98.5% | 95.5% | 93.5% | 94.5% | 60.5% | 45.25% *(scored 2000)* |
| genomad_reduced | 90.0% | 85.0% | 79.5% | 54.0% | 28.0% | 5.5% | 1.0% | 0.10% *(scored 2000)* |
| genomad_reduced_s75 | 90.0% | 90.0% | 82.0% | 60.5% | 32.0% | 9.0% | 1.0% | 0.20% *(scored 2000)* |
| genomad_reduced_relaxed | 95.0% | 98.0% | 95.5% | 89.5% | 90.0% | 94.0% | 60.5% | 58.80% *(scored 2000)* |
| virsorter2_default | 95.0% | n/a | n/a | 63.5% | n/a | n/a | 0.0% | 0.30% *(scored 139)* |
| virsorter2_sensitive | 95.0% | n/a | n/a | 96.5% | n/a | n/a | 91.0% | 7.05% *(scored 141)* |
| jaeger_defaults | 42.5% | 41.0% | 34.5% | 10.0% | 3.5% | 0.0% | 0.0% | 0.15% *(scored 32)* |
| jaeger_relaxed | 37.5% | 28.0% | 25.5% | 3.0% | 0.0% | 0.0% | 0.0% | 2.95% *(scored 762)* |
| jaeger_sensitive | 37.5% | 28.5% | 25.5% | 3.0% | 0.0% | 0.0% | 0.0% | 2.40% *(scored 762)* |

## 4. The split at r20, the declared operating point

The column that matters: `results/bench_matched/` found the aggregate hid a one-sided split, and its DNA side was three genomes.

| run | r20 all | r20 DNA | r20 RNA | shuffled DNA | shuffled RNA | background |
|---|---:|---:|---:|---:|---:|---:|
| hapax_none | 100.0% | 100.0% | 100.0% | 0.0% | 0.0% | 18.10% |
| hapax_self | 98.0% | 100.0% | 96.0% | 0.0% | 0.0% | 18.10% |
| hapax_id90 | 97.5% | 100.0% | 95.0% | 0.0% | 0.0% | *not run* |
| hapax_id70 | 96.0% | 100.0% | 92.0% | 0.0% | 0.0% | *not run* |
| hapax_id50 | 96.0% | 100.0% | 92.0% | 0.0% | 0.0% | 18.05% |
| hapax_id30 | 72.5% | 81.0% | 64.0% | 0.0% | 0.0% | *not run* |
| hapax_none_vsens | 100.0% | 100.0% | 100.0% | 3.0% | 2.0% | 22.75% |
| hapax_self_vsens | 98.5% | 100.0% | 97.0% | 3.0% | 2.0% | 22.75% |
| genomad_full | 79.0% | 74.0% | 84.0% | 0.0% | 1.0% | 0.10% *(scored 2000)* |
| genomad_full_s75 | 81.5% | 77.0% | 86.0% | 1.0% | 1.0% | 0.15% *(scored 2000)* |
| genomad_full_relaxed | 95.5% | 91.0% | 100.0% | 45.0% | 76.0% | 47.15% *(scored 2000)* |
| genomad_full_s75_relaxed | 95.5% | 91.0% | 100.0% | 45.0% | 76.0% | 45.25% *(scored 2000)* |
| genomad_reduced | 54.0% | 64.0% | 44.0% | 1.0% | 1.0% | 0.10% *(scored 2000)* |
| genomad_reduced_s75 | 60.5% | 70.0% | 51.0% | 1.0% | 1.0% | 0.20% *(scored 2000)* |
| genomad_reduced_relaxed | 89.5% | 90.0% | 89.0% | 45.0% | 76.0% | 58.80% *(scored 2000)* |
| virsorter2_default | 63.5% | 89.0% | 38.0% | 0.0% | 0.0% | 0.30% *(scored 139)* |
| virsorter2_sensitive | 96.5% | 99.0% | 94.0% | 92.0% | 90.0% | 7.05% *(scored 141)* |
| jaeger_defaults | 10.0% | 20.0% | 0.0% | 0.0% | 0.0% | 0.15% *(scored 32)* |
| jaeger_relaxed | 3.0% | 6.0% | 0.0% | 0.0% | 0.0% | 2.95% *(scored 762)* |
| jaeger_sensitive | 3.0% | 6.0% | 0.0% | 0.0% | 0.0% | 2.40% *(scored 762)* |

## 5. Which genome each run loses at r20

| genome | type | family | nt | hapax_none | hapax_self | hapax_id90 | hapax_id70 | hapax_id50 | hapax_id30 | hapax_none_vsens | hapax_self_vsens | genomad_full | genomad_full_s75 | genomad_full_relaxed | genomad_full_s75_relaxed | genomad_reduced | genomad_reduced_s75 | genomad_reduced_relaxed | virsorter2_default | virsorter2_sensitive | jaeger_defaults | jaeger_relaxed | jaeger_sensitive |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Influenza A virus (A/Puerto Rico/8 | RNA | Orthomyxoviridae | 1,027 | 100.0% | 100.0% | 80.0% | 20.0% | 20.0% | 0.0% | 100.0% | 100.0% | 0.0% | 0.0% | 100.0% | 100.0% | 0.0% | 0.0% | 100.0% | 0.0% | 20.0% | 0.0% | 0.0% | 0.0% |
| Rotavirus A | RNA | Sedoreoviridae | 1,614 | 100.0% | 20.0% | 20.0% | 20.0% | 20.0% | 0.0% | 100.0% | 40.0% | 40.0% | 40.0% | 100.0% | 100.0% | 0.0% | 0.0% | 100.0% | 0.0% | 60.0% | 0.0% | 0.0% | 0.0% |
| Porcine circovirus 2 | DNA | Circoviridae | 1,768 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 60.0% | 100.0% | 100.0% | 0.0% | 0.0% | 80.0% | 80.0% | 0.0% | 0.0% | 80.0% | 20.0% | 80.0% | 0.0% | 0.0% | 0.0% |
| Escherichia phage MS2 | RNA | Fiersviridae | 3,569 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 40.0% | 100.0% | 100.0% | 60.0% | 80.0% | 100.0% | 100.0% | 60.0% | 80.0% | 100.0% | 80.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Torque teno virus 1 | DNA | Anelloviridae | 3,852 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 40.0% | 40.0% | 100.0% | 100.0% | 40.0% | 40.0% | 100.0% | 80.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| JC polyomavirus | DNA | Polyomaviridae | 5,130 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 40.0% | 100.0% | 100.0% | 80.0% | 80.0% | 100.0% | 100.0% | 80.0% | 80.0% | 100.0% | 100.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Escherichia phage phiX174 | DNA | Eubullaviridae | 5,386 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 0.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 80.0% | 80.0% | 100.0% | 80.0% | 100.0% | 100.0% | 0.0% | 0.0% |
| Human parvovirus B19 | DNA | Parvoviridae | 5,596 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 40.0% | 100.0% | 100.0% | 0.0% | 0.0% | 80.0% | 80.0% | 0.0% | 0.0% | 80.0% | 60.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Pepper mild mottle virus | RNA | Virgaviridae | 6,357 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 80.0% | 80.0% | 100.0% | 100.0% | 80.0% | 80.0% | 100.0% | 60.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Pseudomonas phage phi6 | RNA | Cystoviridae | 6,374 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 80.0% | 100.0% | 100.0% | 60.0% | 60.0% | 100.0% | 100.0% | 40.0% | 60.0% | 80.0% | 80.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Inovirus M13 | DNA | Inoviridae | 6,407 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 0.0% | 100.0% | 100.0% | 0.0% | 40.0% | 60.0% | 60.0% | 0.0% | 0.0% | 40.0% | 100.0% | 100.0% | 20.0% | 0.0% | 0.0% |
| Human astrovirus | RNA | Astroviridae | 6,813 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 20.0% | 20.0% | 60.0% | 40.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Rhinovirus A | RNA | Picornaviridae | 7,152 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 80.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 60.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Hepatitis E virus | RNA | Hepeviridae | 7,176 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 0.0% | 0.0% | 40.0% | 0.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Enterovirus A | RNA | Picornaviridae | 7,413 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 80.0% | 100.0% | 100.0% | 100.0% | 80.0% | 100.0% | 100.0% | 40.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Sapovirus C12 | RNA | Caliciviridae | 7,476 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 0.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 40.0% | 40.0% | 100.0% | 0.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Hepatovirus A | RNA | Picornaviridae | 7,478 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 80.0% | 80.0% | 100.0% | 100.0% | 20.0% | 20.0% | 100.0% | 40.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Norovirus GII | RNA | Caliciviridae | 7,567 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 0.0% | 100.0% | 100.0% | 80.0% | 80.0% | 100.0% | 100.0% | 40.0% | 80.0% | 80.0% | 20.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Norovirus GI | RNA | Caliciviridae | 7,654 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 0.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 80.0% | 100.0% | 100.0% | 20.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Human papillomavirus 16 | DNA | Papillomaviridae | 7,906 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 80.0% | 100.0% | 100.0% | 60.0% | 80.0% | 100.0% | 100.0% | 60.0% | 80.0% | 100.0% | 100.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Hepatitis C virus genotype 1 | RNA | Hepaciviridae | 9,646 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 0.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| dengue virus type 1 | RNA | Flaviviridae | 10,735 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 40.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Chikungunya virus | RNA | Togaviridae | 11,826 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 20.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 20.0% | 40.0% | 80.0% | 60.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Lyssavirus rabies | RNA | Rhabdoviridae | 11,932 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 0.0% | 0.0% | 100.0% | 80.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Measles morbillivirus | RNA | Paramyxoviridae | 15,894 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 60.0% | 60.0% | 80.0% | 80.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Zaire ebolavirus | RNA | Filoviridae | 18,959 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 60.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 0.0% | 0.0% | 60.0% | 20.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Severe acute respiratory syndrome  | RNA | Coronaviridae | 29,903 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 40.0% | 40.0% | 100.0% | 40.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Bacteriophage P2 | DNA | Peduoviridae | 33,593 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 40.0% | 80.0% | 100.0% | 100.0% | 100.0% | 60.0% | 20.0% | 20.0% |
| Human mastadenovirus F | DNA | Adenoviridae | 34,214 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 80.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Escherichia phage T7 | DNA | Autotranscriptaviridae | 39,937 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 80.0% | 0.0% | 0.0% |
| Salmonella phage P22 | DNA | *none declared* | 41,724 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Bacillus phage SPP1 | DNA | Trautnerviridae | 44,010 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 80.0% | 100.0% | 100.0% | 100.0% | 100.0% | 20.0% | 0.0% | 0.0% |
| Escherichia phage Lambda | DNA | Zimmerviridae | 48,502 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 40.0% | 80.0% | 80.0% | 100.0% | 100.0% | 20.0% | 0.0% | 0.0% |
| Escherichia phage P1 | DNA | *none declared* | 94,800 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 20.0% | 100.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Carjivirus communis | DNA | Intestiviridae | 97,065 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% |
| Human alphaherpesvirus 3 | DNA | Orthoherpesviridae | 124,884 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 80.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Human alphaherpesvirus 1 | DNA | Orthoherpesviridae | 152,222 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 80.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Escherichia phage T4 | DNA | Straboviridae | 168,903 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Orthopoxvirus vaccinia | DNA | Poxviridae | 194,711 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 60.0% | 60.0% | 100.0% | 100.0% | 100.0% | 0.0% | 0.0% | 0.0% |
| Paramecium bursaria Chlorella viru | DNA | Phycodnaviridae | 330,611 | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 0.0% | 0.0% | 0.0% |

## 6. What the index holds for each genome

`median_best_other_pident` is the per-genome median, over that genome's proteins, of the best identity to an index protein that is NOT a byte copy of it — the retention a self-removed index could possibly deliver. A per-genome median, not a maximum: a genome's own genes differ by a median 17.4 points (SPEC §2.2) and a maximum reads the most conserved gene and calls it the genome's distance.

| genome | type | family | proteins | verbatim in index | with any other relative | median best other % | distinct subjects |
|---|---|---|---:|---:|---:|---:|---:|
| JC polyomavirus | DNA | Polyomaviridae | 6 | 6 | 6 | 100.0% | 669 |
| Torque teno virus 1 | DNA | Anelloviridae | 3 | 3 | 3 | 100.0% | 179 |
| Bacteriophage P2 | DNA | Peduoviridae | 43 | 43 | 41 | 99.2% | 4019 |
| Escherichia phage T4 | DNA | Straboviridae | 278 | 277 | 277 | 99.1% | 51488 |
| Inovirus M13 | DNA | Inoviridae | 10 | 10 | 9 | 99.1% | 118 |
| Escherichia phage Lambda | DNA | Zimmerviridae | 73 | 72 | 67 | 99.0% | 4835 |
| Orthopoxvirus vaccinia | DNA | Poxviridae | 223 | 222 | 221 | 98.6% | 11059 |
| Escherichia phage P1 | DNA | *none* | 110 | 110 | 102 | 98.5% | 4487 |
| Escherichia phage T7 | DNA | Autotranscriptaviridae | 60 | 60 | 59 | 98.0% | 8904 |
| Salmonella phage P22 | DNA | *none* | 72 | 72 | 71 | 97.9% | 4314 |
| Porcine circovirus 2 | DNA | Circoviridae | 3 | 3 | 3 | 96.1% | 735 |
| Human parvovirus B19 | DNA | Parvoviridae | 6 | 6 | 6 | 93.9% | 435 |
| Carjivirus communis | DNA | Intestiviridae | 80 | 76 | 76 | 90.4% | 2359 |
| Bacillus phage SPP1 | DNA | Trautnerviridae | 97 | 97 | 70 | 87.3% | 3675 |
| Human mastadenovirus F | DNA | Adenoviridae | 34 | 34 | 34 | 82.9% | 2344 |
| Human alphaherpesvirus 1 | DNA | Orthoherpesviridae | 77 | 76 | 77 | 80.2% | 6490 |
| Escherichia phage phiX174 | DNA | Eubullaviridae | 11 | 11 | 10 | 71.7% | 133 |
| Paramecium bursaria Chlorella viru | DNA | Phycodnaviridae | 802 | 787 | 533 | 69.6% | 14705 |
| Human papillomavirus 16 | DNA | Papillomaviridae | 9 | 9 | 9 | 65.3% | 1173 |
| Human alphaherpesvirus 3 | DNA | Orthoherpesviridae | 73 | 73 | 72 | 58.5% | 7521 |
| dengue virus type 1 | RNA | Flaviviridae | 1 | 1 | 1 | 100.0% | 602 |
| Hepatovirus A | RNA | Picornaviridae | 2 | 2 | 2 | 100.0% | 1597 |
| Enterovirus A | RNA | Picornaviridae | 1 | 1 | 1 | 100.0% | 1223 |
| Rhinovirus A | RNA | Picornaviridae | 1 | 1 | 1 | 100.0% | 1296 |
| Human astrovirus | RNA | Astroviridae | 2 | 2 | 2 | 100.0% | 410 |
| Hepatitis C virus genotype 1 | RNA | Hepaciviridae | 2 | 2 | 2 | 100.0% | 359 |
| Sapovirus C12 | RNA | Caliciviridae | 2 | 2 | 2 | 100.0% | 625 |
| Hepatitis E virus | RNA | Hepeviridae | 3 | 3 | 3 | 99.1% | 450 |
| Influenza A virus (A/Puerto Rico/8 | RNA | Orthomyxoviridae | 2 | 2 | 2 | 96.0% | 13 |
| Pseudomonas phage phi6 | RNA | Cystoviridae | 4 | 4 | 4 | 95.3% | 15 |
| Chikungunya virus | RNA | Togaviridae | 2 | 2 | 2 | 91.9% | 532 |
| Pepper mild mottle virus | RNA | Virgaviridae | 4 | 4 | 4 | 90.2% | 596 |
| Severe acute respiratory syndrome  | RNA | Coronaviridae | 12 | 12 | 10 | 85.4% | 825 |
| Lyssavirus rabies | RNA | Rhabdoviridae | 5 | 5 | 5 | 82.2% | 1199 |
| Measles morbillivirus | RNA | Paramyxoviridae | 8 | 8 | 8 | 81.7% | 1374 |
| Zaire ebolavirus | RNA | Filoviridae | 9 | 9 | 9 | 79.5% | 871 |
| Norovirus GI | RNA | Caliciviridae | 3 | 3 | 3 | 71.8% | 906 |
| Norovirus GII | RNA | Caliciviridae | 3 | 3 | 3 | 66.2% | 855 |
| Escherichia phage MS2 | RNA | Fiersviridae | 4 | 4 | 3 | 55.2% | 1370 |
| Rotavirus A | RNA | Sedoreoviridae | 1 | 1 | 1 | 34.5% | 1 |

## 7. geNomad's gene tables at r00, one per marker set


### 7.full. geNomad's own gene table at r00, full marker set

A retention curve cannot tell three failures apart — no genes called, genes with no markers, or markers and the filters discarded the sequence. This is read at r00, where a failure is a property of the tool and not of the ladder. Sorted by markers, so the genomes it has least to work with come first. The two marker sets differ enormously, so each census is labelled with the set it was read on.

| genome | type | nt | genes | with a marker | with a virus hallmark | uscg |
|---|---|---:|---:|---:|---:|---:|
| Influenza A virus (A/Puerto Rico/8 | RNA | 1,027 | 1 | 0 | 0 | 0 |
| dengue virus type 1 | RNA | 10,735 | 1 | 1 | 1 | 0 |
| Hepatovirus A | RNA | 7,478 | 1 | 1 | 1 | 0 |
| Enterovirus A | RNA | 7,413 | 1 | 1 | 1 | 0 |
| Rhinovirus A | RNA | 7,152 | 1 | 1 | 1 | 0 |
| Rotavirus A | RNA | 1,614 | 1 | 1 | 1 | 0 |
| Hepatitis C virus genotype 1 | RNA | 9,646 | 2 | 1 | 1 | 0 |
| Human parvovirus B19 | DNA | 5,596 | 2 | 2 | 2 | 0 |
| Hepatitis E virus | RNA | 7,176 | 2 | 2 | 2 | 0 |
| Chikungunya virus | RNA | 11,826 | 2 | 2 | 1 | 0 |
| Porcine circovirus 2 | DNA | 1,768 | 2 | 2 | 1 | 0 |
| Sapovirus C12 | RNA | 7,476 | 2 | 2 | 2 | 0 |
| Escherichia phage MS2 | RNA | 3,569 | 3 | 3 | 3 | 0 |
| Human astrovirus | RNA | 6,813 | 3 | 3 | 2 | 0 |
| Norovirus GI | RNA | 7,654 | 3 | 3 | 2 | 0 |
| Norovirus GII | RNA | 7,567 | 3 | 3 | 2 | 0 |
| Torque teno virus 1 | DNA | 3,852 | 4 | 3 | 2 | 0 |
| JC polyomavirus | DNA | 5,130 | 4 | 4 | 3 | 0 |
| Pepper mild mottle virus | RNA | 6,357 | 4 | 4 | 3 | 0 |
| Lyssavirus rabies | RNA | 11,932 | 5 | 4 | 3 | 0 |
| Pseudomonas phage phi6 | RNA | 6,374 | 5 | 4 | 2 | 0 |
| Human papillomavirus 16 | DNA | 7,906 | 6 | 6 | 6 | 0 |
| Escherichia phage phiX174 | DNA | 5,386 | 8 | 6 | 2 | 0 |
| Measles morbillivirus | RNA | 15,894 | 8 | 6 | 6 | 0 |
| Inovirus M13 | DNA | 6,407 | 8 | 6 | 2 | 0 |
| Severe acute respiratory syndrome  | RNA | 29,903 | 8 | 6 | 5 | 0 |
| Zaire ebolavirus | RNA | 18,959 | 8 | 8 | 6 | 0 |
| Human mastadenovirus F | DNA | 34,214 | 30 | 30 | 22 | 0 |
| Bacteriophage P2 | DNA | 33,593 | 43 | 37 | 18 | 0 |
| Bacillus phage SPP1 | DNA | 44,010 | 80 | 41 | 13 | 0 |
| Escherichia phage T7 | DNA | 39,937 | 49 | 48 | 25 | 0 |
| Escherichia phage Lambda | DNA | 48,502 | 62 | 54 | 21 | 0 |
| Salmonella phage P22 | DNA | 41,724 | 62 | 58 | 12 | 0 |
| Human alphaherpesvirus 3 | DNA | 124,884 | 71 | 60 | 46 | 0 |
| Human alphaherpesvirus 1 | DNA | 152,222 | 84 | 60 | 47 | 0 |
| Carjivirus communis | DNA | 97,065 | 90 | 73 | 3 | 0 |
| Escherichia phage P1 | DNA | 94,800 | 100 | 74 | 5 | 0 |
| Orthopoxvirus vaccinia | DNA | 194,711 | 206 | 131 | 104 | 0 |
| Paramecium bursaria Chlorella viru | DNA | 330,611 | 382 | 142 | 25 | 0 |
| Escherichia phage T4 | DNA | 168,903 | 265 | 248 | 84 | 0 |

### 7.full_s7.5. geNomad's own gene table at r00, full_s7.5 marker set

A retention curve cannot tell three failures apart — no genes called, genes with no markers, or markers and the filters discarded the sequence. This is read at r00, where a failure is a property of the tool and not of the ladder. Sorted by markers, so the genomes it has least to work with come first. The two marker sets differ enormously, so each census is labelled with the set it was read on.

| genome | type | nt | genes | with a marker | with a virus hallmark | uscg |
|---|---|---:|---:|---:|---:|---:|
| Influenza A virus (A/Puerto Rico/8 | RNA | 1,027 | 1 | 0 | 0 | 0 |
| dengue virus type 1 | RNA | 10,735 | 1 | 1 | 1 | 0 |
| Hepatovirus A | RNA | 7,478 | 1 | 1 | 1 | 0 |
| Enterovirus A | RNA | 7,413 | 1 | 1 | 1 | 0 |
| Rhinovirus A | RNA | 7,152 | 1 | 1 | 1 | 0 |
| Rotavirus A | RNA | 1,614 | 1 | 1 | 1 | 0 |
| Hepatitis C virus genotype 1 | RNA | 9,646 | 2 | 1 | 1 | 0 |
| Human parvovirus B19 | DNA | 5,596 | 2 | 2 | 2 | 0 |
| Hepatitis E virus | RNA | 7,176 | 2 | 2 | 2 | 0 |
| Chikungunya virus | RNA | 11,826 | 2 | 2 | 1 | 0 |
| Porcine circovirus 2 | DNA | 1,768 | 2 | 2 | 1 | 0 |
| Sapovirus C12 | RNA | 7,476 | 2 | 2 | 2 | 0 |
| Escherichia phage MS2 | RNA | 3,569 | 3 | 3 | 3 | 0 |
| Human astrovirus | RNA | 6,813 | 3 | 3 | 2 | 0 |
| Norovirus GI | RNA | 7,654 | 3 | 3 | 2 | 0 |
| Norovirus GII | RNA | 7,567 | 3 | 3 | 2 | 0 |
| Torque teno virus 1 | DNA | 3,852 | 4 | 3 | 2 | 0 |
| JC polyomavirus | DNA | 5,130 | 4 | 4 | 3 | 0 |
| Pepper mild mottle virus | RNA | 6,357 | 4 | 4 | 3 | 0 |
| Lyssavirus rabies | RNA | 11,932 | 5 | 4 | 3 | 0 |
| Pseudomonas phage phi6 | RNA | 6,374 | 5 | 4 | 2 | 0 |
| Human papillomavirus 16 | DNA | 7,906 | 6 | 6 | 6 | 0 |
| Escherichia phage phiX174 | DNA | 5,386 | 8 | 6 | 2 | 0 |
| Measles morbillivirus | RNA | 15,894 | 8 | 6 | 6 | 0 |
| Inovirus M13 | DNA | 6,407 | 8 | 6 | 2 | 0 |
| Severe acute respiratory syndrome  | RNA | 29,903 | 8 | 6 | 5 | 0 |
| Zaire ebolavirus | RNA | 18,959 | 8 | 8 | 6 | 0 |
| Human mastadenovirus F | DNA | 34,214 | 30 | 30 | 22 | 0 |
| Bacteriophage P2 | DNA | 33,593 | 43 | 38 | 18 | 0 |
| Bacillus phage SPP1 | DNA | 44,010 | 80 | 45 | 14 | 0 |
| Escherichia phage T7 | DNA | 39,937 | 49 | 48 | 25 | 0 |
| Escherichia phage Lambda | DNA | 48,502 | 62 | 55 | 21 | 0 |
| Salmonella phage P22 | DNA | 41,724 | 62 | 59 | 12 | 0 |
| Human alphaherpesvirus 3 | DNA | 124,884 | 71 | 60 | 46 | 0 |
| Human alphaherpesvirus 1 | DNA | 152,222 | 84 | 64 | 48 | 0 |
| Carjivirus communis | DNA | 97,065 | 90 | 74 | 4 | 0 |
| Escherichia phage P1 | DNA | 94,800 | 100 | 77 | 6 | 0 |
| Orthopoxvirus vaccinia | DNA | 194,711 | 206 | 138 | 107 | 0 |
| Paramecium bursaria Chlorella viru | DNA | 330,611 | 382 | 160 | 29 | 0 |
| Escherichia phage T4 | DNA | 168,903 | 265 | 252 | 85 | 0 |

### 7.reduced. geNomad's own gene table at r00, reduced marker set

A retention curve cannot tell three failures apart — no genes called, genes with no markers, or markers and the filters discarded the sequence. This is read at r00, where a failure is a property of the tool and not of the ladder. Sorted by markers, so the genomes it has least to work with come first. The two marker sets differ enormously, so each census is labelled with the set it was read on.

| genome | type | nt | genes | with a marker | with a virus hallmark | uscg |
|---|---|---:|---:|---:|---:|---:|
| Influenza A virus (A/Puerto Rico/8 | RNA | 1,027 | 1 | 0 | 0 | 0 |
| Rotavirus A | RNA | 1,614 | 1 | 0 | 0 | 0 |
| Inovirus M13 | DNA | 6,407 | 8 | 0 | 0 | 0 |
| dengue virus type 1 | RNA | 10,735 | 1 | 1 | 1 | 0 |
| Hepatovirus A | RNA | 7,478 | 1 | 1 | 1 | 0 |
| Enterovirus A | RNA | 7,413 | 1 | 1 | 1 | 0 |
| Rhinovirus A | RNA | 7,152 | 1 | 1 | 1 | 0 |
| Hepatitis E virus | RNA | 7,176 | 2 | 1 | 1 | 0 |
| Hepatitis C virus genotype 1 | RNA | 9,646 | 2 | 1 | 1 | 0 |
| Chikungunya virus | RNA | 11,826 | 2 | 1 | 1 | 0 |
| Porcine circovirus 2 | DNA | 1,768 | 2 | 1 | 0 | 0 |
| Sapovirus C12 | RNA | 7,476 | 2 | 1 | 1 | 0 |
| Human astrovirus | RNA | 6,813 | 3 | 1 | 1 | 0 |
| Measles morbillivirus | RNA | 15,894 | 8 | 1 | 1 | 0 |
| Zaire ebolavirus | RNA | 18,959 | 8 | 1 | 1 | 0 |
| Severe acute respiratory syndrome  | RNA | 29,903 | 8 | 1 | 1 | 0 |
| Human parvovirus B19 | DNA | 5,596 | 2 | 2 | 2 | 0 |
| Norovirus GI | RNA | 7,654 | 3 | 2 | 2 | 0 |
| Norovirus GII | RNA | 7,567 | 3 | 2 | 2 | 0 |
| Torque teno virus 1 | DNA | 3,852 | 4 | 2 | 1 | 0 |
| Pepper mild mottle virus | RNA | 6,357 | 4 | 2 | 1 | 0 |
| Lyssavirus rabies | RNA | 11,932 | 5 | 2 | 2 | 0 |
| Pseudomonas phage phi6 | RNA | 6,374 | 5 | 2 | 2 | 0 |
| Escherichia phage MS2 | RNA | 3,569 | 3 | 3 | 3 | 0 |
| Escherichia phage phiX174 | DNA | 5,386 | 8 | 3 | 1 | 0 |
| JC polyomavirus | DNA | 5,130 | 4 | 4 | 3 | 0 |
| Human papillomavirus 16 | DNA | 7,906 | 6 | 6 | 6 | 0 |
| Orthopoxvirus vaccinia | DNA | 194,711 | 206 | 14 | 10 | 0 |
| Human mastadenovirus F | DNA | 34,214 | 30 | 15 | 11 | 0 |
| Bacillus phage SPP1 | DNA | 44,010 | 80 | 22 | 13 | 0 |
| Escherichia phage P1 | DNA | 94,800 | 100 | 22 | 6 | 0 |
| Bacteriophage P2 | DNA | 33,593 | 43 | 24 | 13 | 0 |
| Human alphaherpesvirus 1 | DNA | 152,222 | 84 | 25 | 16 | 0 |
| Human alphaherpesvirus 3 | DNA | 124,884 | 71 | 27 | 20 | 0 |
| Escherichia phage T7 | DNA | 39,937 | 49 | 31 | 17 | 0 |
| Escherichia phage Lambda | DNA | 48,502 | 62 | 33 | 17 | 0 |
| Salmonella phage P22 | DNA | 41,724 | 62 | 37 | 8 | 0 |
| Carjivirus communis | DNA | 97,065 | 90 | 46 | 3 | 0 |
| Paramecium bursaria Chlorella viru | DNA | 330,611 | 382 | 96 | 17 | 0 |
| Escherichia phage T4 | DNA | 168,903 | 265 | 102 | 40 | 0 |

## 8. The genome-level cue, at each rung it was read at

`best` is the production rule: one HSP at or above the floor. `subjects2` needs two or more DISTINCT index proteins. `coverage` needs the union of HSP query intervals to cover at least 5% of the sequence. The shuffled null is of the SAME rule, because a rule that lowers its floor and keeps its retention has only moved the threshold.


**At r20, on the full index.**

| rule | floor | retained | DNA | RNA | shuffled |
|---|---:|---:|---:|---:|---:|
| best | 20 | 100.0% | 100.0% | 100.0% | 6.5% |
| coverage | 20 | 95.0% | 90.0% | 100.0% | 0.5% |
| subjects2 | 20 | 98.0% | 100.0% | 96.0% | 1.5% |
| best | 30 | 100.0% | 100.0% | 100.0% | 6.5% |
| coverage | 30 | 95.0% | 90.0% | 100.0% | 0.5% |
| subjects2 | 30 | 98.0% | 100.0% | 96.0% | 1.5% |
| best | 40 | 100.0% | 100.0% | 100.0% | 1.0% |
| coverage | 40 | 95.0% | 90.0% | 100.0% | 0.0% |
| subjects2 | 40 | 98.0% | 100.0% | 96.0% | 0.0% |
| best | 50 | 100.0% | 100.0% | 100.0% | 0.0% |
| coverage | 50 | 95.0% | 90.0% | 100.0% | 0.0% |
| subjects2 | 50 | 98.0% | 100.0% | 96.0% | 0.0% |

**At r40, on the full index.**

| rule | floor | retained | DNA | RNA | shuffled |
|---|---:|---:|---:|---:|---:|
| best | 20 | 99.0% | 100.0% | 98.0% | 6.5% |
| coverage | 20 | 91.0% | 84.0% | 98.0% | 0.5% |
| subjects2 | 20 | 95.0% | 98.0% | 92.0% | 1.5% |
| best | 30 | 99.0% | 100.0% | 98.0% | 6.5% |
| coverage | 30 | 91.0% | 84.0% | 98.0% | 0.5% |
| subjects2 | 30 | 95.0% | 98.0% | 92.0% | 1.5% |
| best | 40 | 98.0% | 99.0% | 97.0% | 1.0% |
| coverage | 40 | 90.0% | 83.0% | 97.0% | 0.0% |
| subjects2 | 40 | 93.5% | 97.0% | 90.0% | 0.0% |
| best | 50 | 96.5% | 98.0% | 95.0% | 0.0% |
| coverage | 50 | 88.5% | 82.0% | 95.0% | 0.0% |
| subjects2 | 50 | 92.5% | 97.0% | 88.0% | 0.0% |
