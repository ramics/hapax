# The archaeal acquisition arm: 9,963 proteins, +1 genome shipped, +3 held out, 0 false calls

Pre-declared in [`experiments/archaeal_gap.json`](../../experiments/archaeal_gap.json),
written and committed before any search here ran. Numbers generated into
[`TABLES.md`](TABLES.md) from this directory's own files by
`experiments/archaeal_gap_tables.py`. One 4-vCPU 15 GB container, **$0 spend**, about
2.5 hours wall clock.

## 1. The question, and why it is an acquisition question

`results/dna_gap/` separated hapax's DNA deficit in the distant range into two causes and
named what was left: of six remaining DNA misses at 20–30% identity, **three have no
relative the search reaches at all**, and two of those three are archaeal — Lokiarchaeia
viruses VerdaV1 and SkuldV3. That is a data problem, not a rule or a gate, and the only way
to test it is to go and get the data.

The gap, measured against ICTV VMR MSL41 before anything was fetched: hapax's protein tier
is `viral.1.protein.faa.gz` and nothing else, and **36 of the 82 ICTV archaeal-host virus
families have zero proteins in it**. 16 of the 160 `results/distant_range/` panel genomes
are in archaeal-host families — 10% of the panel, and 4 of its 18 misses at `id35`.

## 2. What was added

82 archaeal-host families plus the two unplaced archaeal-virus taxa, fetched from NCBI
protein. **33,785 proteins came back and 23,822 of them were already in the index** — 8,913
by accession and 14,909 by byte-identical sequence, because a RefSeq `YP_` entry is derived
from an INSDC record and fetching a family returns both.

**So the addition is 9,963 proteins, not the ~20,700 the GenBank-minus-RefSeq count
suggests.** The naive difference between "29,334 GenBank proteins in these families" and
"8,660 RefSeq ones" overcounts the real addition by a factor of two, and the only way to
know that is to fetch and deduplicate. The index goes 722,823 → **732,786 proteins
(+1.38%)**, 2.4 MB of FASTA. 49 of the 82 families are represented in what was added;
3,412 of the 9,963 are unplaced at family rank, which means they stay in every
family-held-out index and make that holdout remove *less* than it claims — the direction
that flatters hapax, recorded rather than corrected, exactly as `distant_range.py` records
the same thing for the release's own unplaced records.

## 3. The design, and the two checks it had to pass

One search against the union index at `--max-target-seqs 0`; the **baseline arm is the same
search with the added subjects' rows discarded**. That is the hit-filter mechanism the
identity tiers already use, and running the baseline as a second search would have been
both twice the compute and *less* matched — the committed `results/distant_range/` numbers
come from another container, and a provenance change forces a re-run, so quoting them as the
baseline is what this repo's own convention forbids. Comparing against them anyway would
have been actively misleading: on the same panel this campaign's `id25` cell differs from
the committed one by seven genomes in one direction and two in the other, purely from search
settings.

**Check 1, the leak census, is the acceptance gate and it passed.** The hazard was measured
in advance: for 14 of the 16 archaeal panel genomes, GenBank holds a near-equal count of
non-RefSeq proteins, which are the INSDC originals of the same proteins — 942 RefSeq against
922 non-RefSeq across the 16. A naive addition reinserts a 100%-identity relative of every
panel genome under a different accession and every holdout silently stops being one, while
the arm reads ~100% and looks like a triumph. It does not happen here, for a reason that is
in the existing code rather than in anything added: `distant_range.self_subjects` finds a
genome's own proteins **by identity, not by accession**. Measured: the identity tiers read
**0.0% near-exact on both arms**, and `self` reads **30.62% on both** — the same figure
`results/distant_range/` published, so the census reproduces as well as passes.

**Check 1b, the cost that check did find.** The ICTV **family holdout gets leakier**, 5.0%
→ **6.25%** (8 → 10 of 160 genomes keep a near-identical relative deposited outside their own
family). So the family-holdout column below is mildly flattered by the addition and that is
part of what the +3 there means.

**Check 2, filter against a real rebuild, passed everywhere.** A RefSeq-only DIAMOND
database was built for real, the panel searched against it again, and the calls compared
genome by genome with the filtered union table: **agreement at `none` and at every tier**
(`verify_arm.json`, `agree_everywhere: true`). Without that the arm filter would be false
silently and in the direction that flatters the addition — a pre-existing relative a
truncated union search dropped in favour of an added one would read as a recovery when the
baseline index had it all along.

**One provenance hole opened during the run and was closed by re-running, not documented.**
`archaeal_gap.py` gained its `verify` subcommand after the `split` step had already run, so
`split_manifest.json` carried a `script_sha256` of a file that no longer existed — the exact
state CLAUDE.md calls unresolved provenance. `split` was re-run with the committed code:
all nine hit tables are byte-identical (md5) and the manifest now names the committed hash.
Every manifest in this directory therefore carries a hash of a file in this commit.

Three further reproductions fell out of staging, none of them planned: the panel declaration
regenerates byte-identically from a byte-identical RefSeq release (gbff `c2a2f2cb`, fna
`7db0872d`), and the null and background manifests match the committed ones exactly.

## 4. The result

Shipped cascade, `all` / archaeal / DNA / RNA, full table in [`TABLES.md`](TABLES.md) §2:

| tier | all | archaeal (n=16) | non-archaeal (n=144) | DNA | RNA |
|---|---|---|---|---|---|
| `self` | 150 → **151** | 14 → **15** | 136 → 136 | 75 → **76** | 75 → 75 |
| `id50` | 146 → **147** | 14 → **15** | 132 → 132 | 71 → **72** | 75 → 75 |
| `id35` | 142 → **143** | 12 → **13** | 130 → 130 | 69 → **70** | 73 → 73 |
| `id25` | 111 → 111 | 7 → 7 | 104 → 104 | 57 → 57 | 54 → 54 |
| `family_holdout` | 133 → **136** | 12 → **15** | 121 → 121 | 67 → **70** | 66 → 66 |

**Every gain is archaeal and every gain is DNA. The non-archaeal and RNA columns move by
zero genomes at every tier.** Prediction P5 confirmed as stated.

At the **bare protein tier**, which is where an index change should show first, archaeal
misses fall 3 → **1** at `id35` (both Lokiarchaeia viruses recovered), 6 → **5** at `id25`
(Haloarcula californiae tailed virus 2), and 2 → **1** on the family holdout.

## 5. Four predictions held and the fifth is the finding

- **P1 held.** Both Lokiarchaeia viruses are recovered at `id35` by the bare search. The
  acquisition case named by `results/dna_gap/` is real.
- **P2 held.** *Clavavirus yamagawaense* is recovered by nothing, at any tier, in either
  arm. It is missed at `self` too, and by geNomad, VirSorter2 and Jaeger alike. There is
  nothing out there for it.
- **P4 held, as strongly as it can.** The real non-viral background rate is **unchanged to
  the resolution of both denominators at every tier**: 10/2000 = 0.50% and 6/269 = 2.2305%
  at `id35`, identical in both arms. The shuffled null reads **0 on 5 seeds in both arms**,
  against the same search finding hundreds of thousands of HSPs on the real genomes, so the
  null can fail and does not. A 1.38% wider viral index is free on specificity here.
- **P5 held.** Zero RNA genomes move, at any tier.
- **P3 FAILED, and it is the most interesting thing in this run.** The declaration predicted
  *Methanocaldococcus fervens* tailed virus 1 could not be reached by any index content,
  because `results/dna_gap/` established that the bare search already calls it and hapax's
  own gates kill it. It **is** recovered — at `self`, `id50` and the family holdout — and the
  mechanism is not distance. The addition gave the region contest a **different viral
  subject for the same region**, and that subject wins a contest the old one lost. So the
  gates are not an absolute barrier: they are a barrier *given the subject the index
  offered*. This is the same structure as the trap `results/dna_gap/` hit from the other
  side, where `survivors` turned out to hold one entry per surviving HSP rather than per
  region, so a fallback could reach another index protein over the same region.
- **P6 failed in the same direction and for the same reason.** It predicted nothing at
  `none` and `self`, on the argument that an index adds only *distant* relatives and the
  tiers strip close ones. The `self` and `id50` gains are exactly the P3 genome: an
  alternative subject, not a nearer one.

## 6. What the gates still cost, and it is still charged to DNA

At `id35` the bare search recovers **two** archaeal genomes and the shipped cascade keeps
**one**. SkuldV3 is found by the search and then **dropped by the region contest** — not by
the subject witness. At `id25` the bare tier recovers one genome and the shipped cascade
keeps **none**. So of the four bare-tier archaeal recoveries across tiers, the gates pass
two. `results/dna_gap/`'s headline stands unchanged and is reinforced from a new direction:
**the DNA deficit in the distant range is substantially hapax's own specificity rule, and
acquisition reaches only the part the rule lets through.**

## 7. What this does not claim

- **Nothing here scores novelty with a search.** A retention figure says whether the tool
  *recognises* a genome at a distance. Searching only ever removes background.
- **No statement about hosts.** `results/distant_range/` says it makes none; this adds a
  host-derived column over that panel to choose material and still claims nothing about what
  any record infects, or about human risk.
- **n = 16 on every archaeal cell**, with the removal instrument's ±1-genome jitter. No
  significance claim is made over 16 genomes and none should be read into a +1.
- **Competitors are not re-run** and are unchanged by any of this. Enlarging hapax's index
  **widens** the asymmetry declared in `experiments/public_benchmarks.json`: hapax's column
  was already a lower bound against their upper bounds, and it is now a less-lower one. The
  `id35` DNA 20–30% cell where hapax sits behind geNomad, VirSorter2 and Jaeger is not closed
  by this: the recovered genomes are one apiece and the cell's gap was never only about
  content.
- **No metagenomic source was added.** IMG/VR v5 / MetaVR answers this container with 403
  and needs a JGI account, and it is metagenomic, so it overlaps both this project's
  wastewater queries and geNomad's own markers. The Asgard virome deposit
  (`10.1186/s40168-026-02481-y`) is a figshare share link with no stated data licence under a
  CC BY-NC-ND article. Both are deferred by name rather than quietly omitted.
- **Nothing was added to the cellular comparator**, and that is a declared kill rather than
  an omission: Swiss-Prot already holds 19,926 archaeal proteins (3.46% of 576,073 reviewed),
  and SPEC §11.25 prices comparator width at ~10 points of retention per point of false-call
  rate.
- **Not a reproduction of itself.** One pass, one seed per search (DIAMOND is deterministic
  given its index), five seeds on the null. The NCBI counts are a 2026-12-05 snapshot and
  will drift.

## 8. Reproducing it

```
python3 experiments/archaeal_addition.py --vmr VMR_MSL41.v1.20260729.xlsx \
    --index-faa viral.1.protein.faa.gz --out $W
python3 experiments/archaeal_gap.py familymap --gpff viral.1.protein.gpff.gz \
    --addition-family $W/archaeal_addition_family.json --out $W/protein_family.json
cat viral.faa $W/archaeal_addition.faa > $W/db/union.faa   # then diamond makedb
# every arm: diamond blastx --max-target-seqs 0 --evalue 10 --sensitive against union,
# and against sprot_nonviral; panel CDS: blastp --max-target-seqs 0 --evalue 1e-3
#   --very-sensitive
python3 experiments/archaeal_gap.py split --hits ... \
    --added-accessions $W/archaeal_addition_accessions.txt --out $W/refseq_only_hits
python3 experiments/distant_range.py distance|hapax|cascade ...   # once per arm
python3 experiments/archaeal_gap.py verify ...
python3 experiments/archaeal_gap.py compare --refseq-only ... --union ... --vmr ...
python3 experiments/archaeal_gap_tables.py
```

The operating points, in one place: viral call is best bitscore ≥ 50
(`classify_contigs.py`'s); the region contest and subject witness at their production
points; background reported at both denominators because they disagree; the leak census at
≥95% identity over ≥50 aligned aa.
