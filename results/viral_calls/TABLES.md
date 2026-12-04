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

## 4. The Kraken2 arm, split by lineage

| | the protein route calls it viral | the protein route is silent |
|---|---:|---:|
| **Kraken2 places it inside Viruses** | 9 | 0 |
| **Kraken2 places it outside Viruses** | 1,225 | 5,812 |

False-call rate on the contigs Kraken2 placed outside Viruses: **17.4%**, over 293,438 viral taxids.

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
