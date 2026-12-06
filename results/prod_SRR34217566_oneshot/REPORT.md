# Every arm from one command: SRR34217566 re-run with the ladder, the nulls and the panel

Municipal wastewater, Szeged, Hungary, collected 2024, RNA, 11,589,124 pairs (PRJNA1282049),
2 x 151 nt. Five seeds of 200,000 pairs each, one instance, one command.

The November pass over this library (`results/prod_SRR34217566/`) reached a finished report
and stated four of its arms as absences: the spiked divergence ladder, the cross-plant panel,
the shuffled arm of the significance floor, and the calibration of three per-read fields. Imo
asked why those were not run. The four had four different causes, and PR #66 removed three of
them; this pass is the first exercise of that work end to end, and the question it answers is
whether the documented command now runs every arm a library can supply.

```
conda env create -f environment.yml && pip install .
hapax fetch-db --all
hapax run --config run.toml --seed N --report
```

Five launches were needed. Four refused before producing a report, each for a different
reason, and the refusals are the first result below because every one of them would have
fired on any library.

*One water on one date. The same plant eight months apart moves its identifiable fraction
from 22.7% to 40.7% (`results/dna_rna_pair/`), so nothing here is a statement about Szeged.*

## What refused, four times

An instance spends 35 to 70 minutes on the install, the five reference sets and the reads
before `hapax run` preflights anything, so a fault in the glue costs about $0.40 to find. The
test suite was green at 395 tests through the first three.

### A refused measurement and a missing value were treated as one thing

`experiments/trim_from_prefix.py` would not name this library's mate-2 trim: the 5' soft-clip
mode is 0 in all five seeds and holds 21.4 to 21.9% of anchored reads against a floor of 25%,
and mate 1's mode is 0 as well. The refusal is correct, and the reason it gives is itself the
finding, since a mode at the top of a flat histogram is what a library with no non-template
prefix looks like. November's pass was launched with `--trim-r2 0` stated on the command line,
which means the value was established and lived only in one launch's argv.

The value is now in `experiments/libraries.json` with those five numbers, the floor it missed
and the direction of the test's bias as its basis, and a measurement that names no trim reads
that accession's own committed entry. An accession with no entry still refuses. Where both
exist the measurement wins and the difference is recorded rather than averaged, which is how
Berlin's measured 14 and its map-back 16 already sit side by side.

### Two statements of one stage's requirements disagreed

`driver.SAMPLE_SPECIFIC` lists the flags `hapax` must always pass because the script's default
for them is one specific sample's file. PR #66 made `--cross-sample-ref` optional in both the
stage method and the script, and left it in the table, so every run of the ladder refused at
seed 1. The copy that fires is the table, not the method whose comment explains the change.

Fixed in the table, with a test that compares the two on the argv the method really builds for
a default run.

### One refused connection ended a pass

`hapax fetch-db --all` reported `Connection refused` from EBI on `Pfam-A.hmm.gz`, after the
install and the other five reference sets had succeeded. A reference set is fetched from a
public archive whose availability is nobody's to guarantee, so a refused or dropped connection
is now retried at 5, 20 and 60 seconds, while an HTTP status is reported at once because that
is the archive answering.

### The ladder asked the registry for a stride nobody committed

`experiments/spike_holdout.py` resolves `block` through `library_facts` like every other
script, and the calibration stage was not passed one. This library's stride is measured from
its own read count and is deliberately absent from the registry, so the ladder refused the run
on exactly the libraries production is for. The cascade and the linkage stage pass the stride;
this was the third site and the one that did not.

Two guards now hold it: the stage's argv must carry `--block` and `--library`, and any stage
whose script resolves the stride through `library_facts` must pass one.

### The gate that should have caught all four

Before the fifth launch the stage was preflighted locally on the argv the driver really
builds, with stub files, which takes seconds and needs no instance. The first attempt at that
gate stubbed out `Run.call` and passed, because `Run.call` is what appends `--library`: without
it the script read Berlin's facts. The gate only works with the real call path and a stage list
in place, and that is what it now does in `tests/test_hapax_stages.py`.

## The cascade reproduced, to the digit

| quantity | this pass | November (`results/prod_SRR34217566/`) |
|---|---|---|
| union removed | 94.10 (92.40-96.54) | 94.10 (92.40-96.54) |
| residue | 5.90 (3.46-7.60) | 5.90 (3.46-7.60) |
| tier 3, unplaceable reads | 3.05 (2.11-3.74) | 3.05 (2.11-3.74) |

Five seeds, percentages of read pairs, spread is the observed range. The code between the two
passes is not the same: the driver moved into the package (PR #65), the stage registry gained
the ladder, and the trim now resolves through the registry. The numbers agreeing to the digit
is the second reproduction this repo can claim, and the first that crosses a refactor of the
driver.

## The contig split in this pass saw one protein index

`run_s*/contig_identification.json` records `protein_dbs: ["viral"]` and `index_bytes` for
`viral` alone, from a run whose configuration declared the viral release and Swiss-Prot. PR #69
fixed the cause, in `src/hapax/prepare.py` and `experiments/classify_contigs.py`, and merged to
main after this pass had started, so the pass ran without it. The contig-level numbers in
`TABLES.md` (`identified_frac` 0.4590, the 24,442-contig unidentified pile and anything derived
from it) therefore undercount identification and inflate the pile;
[`../redefine_pile/`](../redefine_pile/REPORT.md) measures the size of that error on this same
assembly, and 52.99% of the pile is identifiable by the index that was not handed over. **The
corrected figures are in [`../contig_fates/`](../contig_fates/REPORT.md)**: 33,689 contigs
named, 74.57% of the assembly and 78.75% of its bases, and an 11,491-contig pile. Read those
in place of this pass's contig split, which is left as the run wrote it.

The read-level cascade and the ladder are unaffected: both received the declared pair, and
`removed_by_tier` in each seed carries `prot_viral` and `prot_sprot` separately. So the
reproduction above, the ladder rungs and the field calibration stand as written, while the
contig split is a figure from a known-defective operating point and is read that way until a
pass after PR #69 replaces it. The generated tables now print the indexes the stage recorded
beside the split, so a reader does not have to open the JSON to see which they were.

## What the ladder measures

Three genomes out of the RefSeq viral release, one record per organism, each cut into windows
and mapped against this run's own assembly so that a candidate already resident in the water
is rejected. Two of five candidates were rejected that way. The spike is simulated at this
library's own 151 nt mates and its Q-implied error rates, which are an upper bound
conservative by about 2.6x where that has been checked, so the spike is noisier than the real
reads and the bias costs recognition.

| divergence | NC_001477.1 | NC_027632.1 | NC_042068.1 |
|---|---|---|---|
| 0% | 100.00 | 100.00 | 100.00 |
| 5% | 99.20 (98.45-99.90) | 97.75 (96.15-99.50) | 99.31 (98.85-99.75) |
| 10% | 96.13 (94.75-96.95) | 74.33 (69.80-81.60) | 95.75 (95.05-96.40) |
| 20% | 67.34 (56.60-74.55) | 43.02 (36.40-50.70) | 71.15 (64.15-76.50) |
| 30% | 13.67 (10.95-15.50) | 3.36 (0.45-6.60) | 16.37 (12.20-20.60) |

Removal is by this run's own tier 1: the same Kraken2 databases, the same protein indexes and
this sample's own contigs as the cascade above, which is what makes the curve a statement about
this pass rather than about an index set chosen elsewhere.

The columns are three separate ladders and averaging them would hide the result. At 10%
divergence one genome is removed at 74.3% while the other two are at 95.8 and 96.1, a spread
of more than 20 points, so a single-genome ladder would have reported one of those three
numbers as the tool's sensitivity. Three genomes were spiked for that reason, and the spread
between them is wider at every rung than the spread between seeds.

Cross-sample recurrence of the spiked material is recorded as not measured. It needs
assemblies of other samples from the same works, which no reference release can supply, and it
is excluded from tier 1 by construction, so the sensitivity curve above is unaffected.

## What the field calibration shows

Every per-read field now carries a null and a known-positive arm, and the null comes from
`experiments/shuffle_control.py` with a census beside it: 2,000 pairs offered, 2,000 shuffled,
none dropped, no mate that the walk could not take and none that came back unchanged.

| field | residue | shuffled null | subtracted reads |
|---|---|---|---|
| gc | 0.4970 (0.4885-0.5073) | none exists | 0.5086 (0.5061-0.5117) |
| entropy3 | 0.8985 (0.8978-0.8990) | 0.9088 (0.9081-0.9097) | 0.9146 (0.9122-0.9170) |
| longest_orf_aa | 79.42 (78.27-80.97) | 69.98 (68.60-71.71) | 70.50 (70.06-71.29) |
| frame_identifiable_frac | 0.1571 (0.1425-0.1720) | 0.0971 (0.0900-0.1105) | 0.0652 (0.0585-0.0775) |
| kmer16_duplicate_frac | 0.0012 (0.0007-0.0020) | 0.0000 | 0.0028 (0.0019-0.0033) |

`gc` has no null, which is not the same as an uninformative one: a composition-matched shuffle
permutes bases and cannot change GC, so its comparator is the subtracted pile alone. On the
November page all three of these read "cannot discriminate here", and two of the three reasons
were missing arms rather than measurements that failed to separate.

The two search fields are where the new arm pays. Their hit fraction with no significance
floor is 0.9841 on the residue against 0.9856 on the shuffled null: at that operating point
the field reads the same on sequence carrying no information as on the water.

| field | arm | bitscore >= 30 | >= 40 | >= 50 |
|---|---|---|---|---|
| closest_viral | residue | 20.80 (19.05-22.70) | 1.05 (0.50-1.40) | 0.00 |
| closest_viral | shuffled null | 16.35 (14.90-17.65) | 0.00 | 0.00 |
| closest_sprot | residue | 37.46 (34.90-40.70) | 9.01 (7.70-11.00) | 0.03 (0.00-0.10) |
| closest_sprot | shuffled null | 22.27 (20.55-24.05) | 0.01 (0.00-0.05) | 0.00 |

The floor sits between 30 and 40. Below it the null holds four fifths of the residue's rate
and a hit means close to nothing; at 40 the null is 0.00% on both indexes while the residue
holds 1.05% against the viral release and 9.01% against Swiss-Prot. This is the same quantity
whose unfloored version was published by this project once before and withdrawn, and it is now
drawn on the page with the null arm beside it at every setting.

## What is still absent, with the reason each absence carries

- **Recovery against a depositor truth panel.** No depositor-assembled genome set exists for
  this water, and nothing in the tool can create one. This is the one absence a run can never
  fill, and it stays stated.
- **The cross-plant saturation curve.** The stage resolved the panel (cp3, 536 rows, 32
  plants, 530 subjects at the fixed depth), declined the paired per-plant reading by name
  because no library from this plant is in the panel, and built 121,090 contig query windows.
  The 530-library scan is a separate launch for every library, so the curve is not an output
  of this pass. November's entry refused the whole stage for a stratum it needs for half the
  question.
- **Four per-read fields** (`cross_sample`, `rfam`, `crispr`, `pfam`), each recorded as not
  searched with the flag that excluded it, because their reference data is not staged by this
  template.

## What reading the tables found

The run was green; the tables were not finished.

**Three arms ran and no table printed them.** `experiments/report_prod.py` predates the ladder,
the field arms and the cross-plant stage, so a pass that produced all three generated a tables
file that ended tidily without mentioning any of them. The per-seed page drew them, which is
how the gap stayed invisible. Three sections added, each aggregated over the five seeds with
the observed range, each reading the committed per-seed JSON.

**The two fields the work was for printed as dashes.** A search field reports a hit fraction
and a composition field a distribution, and the first version of the field table read only the
second spelling. The row now carries the arm it found and says in its label that an unfloored
hit fraction is not discrimination.

**A spread over seeds cannot come from the first seed that exists.** The generator's file
finder answers "is this input anywhere", which is right for a file written once per run and
wrong for the per-seed arms. A separate reader loads each seed's copy and names the seeds that
have none.

**The registry held 150 nt where the file reads 151.** ENA's arithmetic gives 300.19 bases per
pair, which is the mean and sits below the mode because some reads are shorter. The ladder
simulates at the measured 151, so the registry and the run were two statements of one
quantity; the entry now carries the measured mode with the arithmetic beside it.

**The panel's rules named the library they were written on.** One rule read "SRR23973193 is
absent from panel.tsv by construction" in a run of SRR34217566. The rule is now stated as the
check the stage performs, with the run's own answer beside it, and the library the panel was
built against named as that.

## Cost and wall clock

| launch | outcome | wall | cost |
|---|---|---|---|
| i-0f98ea3dc78873c39 | refused at the trim | 37 min | $0.33 |
| i-01df8f28142d5b29a | refused at the ladder's cross-sample flag | 58 min | $0.52 |
| i-05d2a4dd8a5e393d1 | EBI refused one connection | 18 min | $0.16 |
| i-071cdd6c10a3bbc77 | ladder asked for a stride nobody committed | 61 min | $0.55 |
| i-0b6c1ca1a19e01219 | five seeds, every stage green | 8 h 34 min | $4.61 |

About $6.16 in total, on demand, `r6i.2xlarge` at $0.504 an hour with a 300 GB volume. The
finished pass spent 81.6 to 85.8 minutes per seed, of which the ladder is 949.8 to 987.4
seconds and the per-read report 1,614 to 1,644 seconds. Each cost above is instance time at
that rate plus the volume's share of it. November's pass over the same library
cost $3.82 without the ladder.

## Provenance

One git SHA across all five seeds, `22bba0792ed1e6eb08b13f3903db4abb8f476fa6`, clean tree, four
stage manifests per seed each carrying its own script hash. The run configuration, the fetch
manifest, the pip freeze and the five per-seed directories are in this directory as the
instance wrote them, with intermediate work directories excluded. Databases: Kraken2
`k2_viral_20261022`, `k2_standard_08_GB_20261022`, `k2_pluspf_08_GB_20261022`,
`k2_pluspf_16_GB_20261022`; DIAMOND 2.1.10; MEGAHIT 1.2.9; minimap2 2.31; SRA toolkit 3.1.1.

`TABLES.md` beside this file is generated by `experiments/report_prod.py` from the committed
files in this directory. Every number above is read from it.
