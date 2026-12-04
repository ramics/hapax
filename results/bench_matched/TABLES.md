# Generated tables

Every table here is written by `experiments/bench_matched_tables.py` from the committed manifests. Nothing in it is typed.

## 1. What the run reports, per arm, before and after

| arm | contigs asked | reported viral, before | reported viral, after | of those, hidden by the one-row-per-contig rule | median identity | median coverage |
|---|---:|---:|---:|---:|---:|---:|
| `all` | 45,180 | 0 | **5,804** | 4,850 | 41.1% | 0.8045 |
| `identified` | 20,738 | 0 | **5,804** | 4,850 | 41.1% | 0.8045 |
| `pile_redefined` | 11,491 | 0 | **0** | 0 | — | — |
| `ge1500` | 1,416 | 0 | **401** | 310 | 34.4% | 0.4238 |
| `short1500` | 1,500 | 0 | **178** | 138 | 43.2% | 0.8189 |
| `background_rrna` | 10,906 | 0 | **27** | 23 | 34.1% | 0.8195 |
| `background_taxonomic` | 7,046 | 0 | **1,234** | 1,162 | 40.2% | 0.8223 |

## 2. The distance the calls sit at

| band (SPEC 5.1) | contigs |
|---|---:|
| reference or near-reference | 52 |
| divergent strain of the named taxon | 38 |
| same genus or thereabouts | 144 |
| family-level or looser - the subject is a nearest neighbour, not an identification | 2,902 |
| below any band a name survives | 2,668 |

## 3. False-call rate on real non-viral sequence from the same water

| run | arm | asked | calls | rate | of what it was willing to score |
|---|---|---:|---:|---:|---:|
| hapax, reported viral calls (bitscore 50, no coverage floor) | `background_rrna` | 10,906 | 27 | 0.25% | all of it |
| hapax, reported viral calls (bitscore 50, no coverage floor) | `background_taxonomic` | 7,046 | 1,235 | 17.53% | all of it |
| geNomad 1.9, reduced 42,098-marker set | `background_rrna` | 10,906 | 0 | 0.00% | 0.00% of 10,906 |
| geNomad 1.9, reduced 42,098-marker set | `background_taxonomic` | 7,046 | 11 | 0.16% | 0.16% of 7,046 |
| Jaeger 1.26.5, defaults (--fsize 2048) | `background_rrna` | 10,906 | 4 | 0.04% | 3.12% of 128 |
| Jaeger 1.26.5, defaults (--fsize 2048) | `background_taxonomic` | 7,046 | 6 | 0.09% | 4.76% of 126 |
| Jaeger 1.26.5, --fsize 500 --stride 400 --min-len 500 | `background_rrna` | 10,906 | 166 | 1.52% | 3.11% of 5,338 |
| Jaeger 1.26.5, --fsize 500 --stride 400 --min-len 500 | `background_taxonomic` | 7,046 | 245 | 3.48% | 8.76% of 2,797 |
| VirSorter2 2.2.2, all five groups, --min-score 0.5 | `background_rrna_ge1500` | 363 | 0 | 0.00% | 0.00% of 103 |
| VirSorter2 2.2.2, all five groups, --min-score 0.5 | `background_taxonomic_ge1500` | 269 | 12 | 4.46% | 7.27% of 165 |

## 4. The Kraken2 arm, split by lineage

| | the protein route calls it viral | the protein route is silent |
|---|---:|---:|
| **Kraken2 places it inside Viruses** | 9 | 0 |
| **Kraken2 places it outside Viruses** | 1,225 | 5,812 |

False-call rate on the contigs Kraken2 placed outside Viruses: **17.4%**, over 293,438 viral taxids.

## 5. The divergence ladder, every tool, nine rungs

| run | r00 | r05 | r10 | r20 | r30 | r40 | r50 | r60 | r70 | shuffled |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| hapax, reported viral calls (bitscore 50, no coverage floor) | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 91.7% | 26.7% | 0.0% | 0.0% | 0.0% |
| the same, with the ladder genomes' proteins held out of the index | 100.0% | 93.3% | 96.7% | 93.3% | 91.7% | 76.7% | 20.0% | 0.0% | 0.0% | 0.0% |
| geNomad 1.9, reduced 42,098-marker set | 83.3% | 80.0% | 80.0% | 50.0% | 21.7% | 10.0% | 3.3% | 1.7% | 6.7% | 0.0% |
| Jaeger 1.26.5, --fsize 500 --stride 400 --min-len 500 | 33.3% | 21.7% | 16.7% | 8.3% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% |
| Jaeger 1.26.5, defaults (--fsize 2048) | 33.3% | 36.7% | 28.3% | 16.7% | 11.7% | 0.0% | 0.0% | 0.0% | 1.7% | 0.0% |
| VirSorter2 2.2.2, all five groups, --min-score 0.5 | 83.3% | 81.7% | 80.0% | 45.0% | 25.0% | 6.7% | 0.0% | 0.0% | 0.0% | 0.0% |

Split by the panel's nucleic-acid type — **9 RNA genomes and 3 DNA** (`experiments/panel_genomes.json`), so the aggregate above weights each tool by how well this panel matches its training. Reported, not corrected for: reweighting would invent a composition nobody measured.

| run | type | r00 | r05 | r10 | r20 | r30 | r40 | r50 | r60 | r70 | shuffled |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| hapax, reported viral calls (bitscore 50, no coverage floor) | RNA | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 88.9% | 20.0% | 0.0% | 0.0% | 0.0% |
| hapax, reported viral calls (bitscore 50, no coverage floor) | DNA | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 46.7% | 0.0% | 0.0% | 0.0% |
| the same, with the ladder genomes' proteins held out of the index | RNA | 100.0% | 91.1% | 95.6% | 91.1% | 88.9% | 68.9% | 15.6% | 0.0% | 0.0% | 0.0% |
| the same, with the ladder genomes' proteins held out of the index | DNA | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 33.3% | 0.0% | 0.0% | 0.0% |
| geNomad 1.9, reduced 42,098-marker set | RNA | 77.8% | 73.3% | 73.3% | 35.6% | 4.4% | 4.4% | 2.2% | 2.2% | 8.9% | 0.0% |
| geNomad 1.9, reduced 42,098-marker set | DNA | 100.0% | 100.0% | 100.0% | 93.3% | 73.3% | 26.7% | 6.7% | 0.0% | 0.0% | 0.0% |
| Jaeger 1.26.5, --fsize 500 --stride 400 --min-len 500 | RNA | 22.2% | 6.7% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% |
| Jaeger 1.26.5, --fsize 500 --stride 400 --min-len 500 | DNA | 66.7% | 66.7% | 66.7% | 33.3% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% |
| Jaeger 1.26.5, defaults (--fsize 2048) | RNA | 22.2% | 26.7% | 15.6% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 2.2% | 0.0% |
| Jaeger 1.26.5, defaults (--fsize 2048) | DNA | 66.7% | 66.7% | 66.7% | 66.7% | 46.7% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% |
| VirSorter2 2.2.2, all five groups, --min-score 0.5 | RNA | 77.8% | 75.6% | 73.3% | 31.1% | 4.4% | 2.2% | 0.0% | 0.0% | 0.0% | 0.0% |
| VirSorter2 2.2.2, all five groups, --min-score 0.5 | DNA | 100.0% | 100.0% | 100.0% | 86.7% | 86.7% | 20.0% | 0.0% | 0.0% | 0.0% | 0.0% |

## 6. What each rung's substitution rate achieved in amino-acid identity

| rung | median amino-acid identity achieved | min | max | rung sequences with any hit to their own proteins |
|---|---:|---:|---:|---:|
| r00 | 100.0% | 96.7% | 100.0% | 12 of 60 |
| r05 | 86.9% | 69.8% | 91.1% | 60 of 60 |
| r10 | 72.3% | 64.7% | 82.4% | 60 of 60 |
| r20 | 50.4% | 41.8% | 62.7% | 60 of 60 |
| r30 | 35.0% | 27.5% | 51.4% | 60 of 60 |
| r40 | 27.3% | 21.2% | 45.4% | 57 of 60 |
| r50 | 27.6% | 21.4% | 34.2% | 23 of 60 |
| r60 | — | — | — | 0 of 60 |
| r70 | — | — | — | 0 of 60 |
| shuffled | — | — | — | 0 of 60 |

## 7. Matched specificity: hapax read at each competitor's own false-call rate

| competitor and arm | its false-call rate | the hapax point that matches it | hapax's rate there | hapax r20 | hapax r30 | hapax r40 | the competitor's r20 / r30 / r40 |
|---|---:|---|---:|---:|---:|---:|---|
| genomad on `background_rrna` | 0.00% | **no point on the grid reaches it** | — | — | — | — | — |
| genomad on `background_taxonomic` | 0.16% | **no point on the grid reaches it** | — | — | — | — | — |
| jaeger_defaults on `background_rrna` | 0.04% | bitscore 80, coverage 0.9 | 0.02% | 0.0% | 0.0% | 0.0% | 16.7% / 11.7% / 0.0% |
| jaeger_defaults on `background_taxonomic` | 0.09% | **no point on the grid reaches it** | — | — | — | — | — |
| jaeger_relaxed on `background_rrna` | 1.52% | bitscore 40, coverage 0.0 | 0.25% | 100.0% | 100.0% | 95.0% | 8.3% / 0.0% / 0.0% |
| jaeger_relaxed on `background_taxonomic` | 3.48% | **no point on the grid reaches it** | — | — | — | — | — |
| virsorter2 on `background_rrna_ge1500` | 0.00% | **no shared denominator — match declined** | — | — | — | — | — |
| virsorter2 on `background_taxonomic_ge1500` | 4.46% | **no shared denominator — match declined** | — | — | — | — | — |

## 8. hapax's own sweep at bitscore 50

| coverage floor | `background_rrna` | `background_taxonomic` | r20 | r30 | r40 | r50 |
|---:|---:|---:|---:|---:|---:|---:|
| 0.0 (production) | 0.25% | 17.53% | 100.0% | 100.0% | 91.7% | 26.7% |
| 0.1 | 0.24% | 17.49% | 93.3% | 93.3% | 73.3% | 6.7% |
| 0.2 | 0.23% | 17.17% | 81.7% | 80.0% | 51.7% | 5.0% |
| 0.3 | 0.23% | 16.61% | 71.7% | 68.3% | 36.7% | 1.7% |
| 0.4 | 0.21% | 15.60% | 56.7% | 60.0% | 28.3% | 0.0% |
| 0.5 | 0.20% | 14.35% | 45.0% | 41.7% | 20.0% | 0.0% |
| 0.6 | 0.19% | 12.96% | 40.0% | 38.3% | 10.0% | 0.0% |
| 0.7 | 0.17% | 11.18% | 26.7% | 20.0% | 3.3% | 0.0% |
| 0.8 | 0.13% | 9.14% | 13.3% | 10.0% | 1.7% | 0.0% |
| 0.9 | 0.06% | 6.26% | 0.0% | 0.0% | 0.0% | 0.0% |

## 9. The viral share of the explained sequence

| arm | cellular index | contigs with a significant hit to either index | with a share | share quartiles | share > 0.9 | share < 0.1 | viral only, no cellular hit |
|---|---|---:|---:|---|---:|---:|---:|
| `background_rrna` | `sprot`, as declared | 728 | 728 | 0.000 / 0.000 / 0.000 | 2 | 701 | 2 |
| `background_rrna` | `sprot_nonviral`, **control** | 731 | 731 | 0.000 / 0.000 / 0.000 | 2 | 704 | 2 |
| `background_taxonomic` | `sprot`, as declared | 4,528 | 4,528 | 0.000 / 0.000 / 0.387 | 20 | 3,247 | 20 |
| `background_taxonomic` | `sprot_nonviral`, **control** | 4,527 | 4,527 | 0.000 / 0.000 / 0.387 | 31 | 3,246 | 31 |
| `library` | `sprot`, as declared | 22,969 | 22,969 | 0.000 / 0.000 / 0.342 | 463 | 16,848 | 463 |
| `library` | `sprot_nonviral`, **control** | 22,971 | 22,971 | 0.000 / 0.000 / 0.342 | 722 | 16,850 | 722 |
| `panel` | `sprot`, as declared | 323 | 323 | 0.477 / 0.500 / 0.501 | 30 | 0 | 18 |
| `panel` | `sprot_nonviral`, **control** | 323 | 323 | 1.000 / 1.000 / 1.000 | 323 | 0 | 314 |

---

```json
{
  "arms": "/home/user/wk/arms_out/viral_call_arms_s1.json",
  "generator": {
    "code_sha256": "8116ba81ee4aa03d",
    "git_sha": "451d6706f8caf1dd0519f8283c67777c0a35acd7-dirty",
    "git_sha_source": "repo",
    "modules_sha256": {
      "experiments/provenance.py": "392798d6f6b2b2f4"
    },
    "script_sha256": "45cf1857cf7d2c59",
    "tree_dirty": true
  },
  "matched": "/home/user/wk/ms/matched_specificity_s1.json",
  "share": "/home/user/wk/share/viral_share_s1.json",
  "share_controlled": "/home/user/wk/share_controlled/viral_share_s1.json"
}
```
