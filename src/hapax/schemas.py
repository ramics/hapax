"""A schema per stage output, so a present-but-empty file is not a filled section.

WHY SCHEMAS AND NOT JUST FILE EXISTENCE. The failure this is built against is not a
missing file; it is a file that is there and says nothing. `load()` returns None for an
absent file and the page prints "absent", which is at least visible. The worse case is the
one the first production pass over an untouched library produced: a page that rendered,
looked finished, and was a column of dashes, because the four fields the table read live
under a different key. Existence cannot catch that and a schema can.

WHAT EACH SCHEMA REQUIRES. The keys the REPORT reads, and nothing else. A schema that
described a stage's whole output would fail whenever a stage grew a field, which trains
people to loosen schemas; a schema that names what the page needs fails only when the page
would have drawn nothing. So these are contracts between a stage and the report, not
descriptions of the stages.

Each also requires its own non-emptiness where emptiness is the failure: a `counts` of
`{}` and a `subjects` of `[]` are both a section with no content, and both have happened.
An explicit census of nothing found is a different thing and is allowed, because "no
significant hits" has to be recordable - an empty table and a search that never ran look
identical, and conflating them cost a withdrawn claim. Where a stage can legitimately
measure nothing, the schema requires the field that SAYS so.
"""
from __future__ import annotations

NONEMPTY_OBJECT = {"type": "object", "minProperties": 1}
NONEMPTY_ARRAY = {"type": "array", "minItems": 1}

#: schema name (as declared on a registry Output) -> JSON Schema, Draft 2020-12.
SCHEMAS: dict[str, dict] = {
    "tiers": {
        "type": "object",
        "required": ["pairs", "tiers", "curve", "residue_pairs"],
        "properties": {"pairs": {"type": "integer", "minimum": 1},
                       "tiers": NONEMPTY_OBJECT,
                       # The cascade sweep's own measured points. The table that read a
                       # column of dashes was reading tiers[name] for fields that live
                       # here, so the contract names both.
                       "curve": {"type": ["object", "array"]}},
    },
    "cascade": {"type": "object", "required": ["pairs"],
                "properties": {"pairs": {"type": "integer", "minimum": 1}}},
    "residue_rows": {"type": "object"},
    "contigs": {"type": "object"},
    "reads": {"type": "object"},
    "tier_table": {
        "type": "object",
        "required": ["pairs", "operating_point", "breakdown", "curve",
                     "interval_method"],
        "properties": {"breakdown": {"type": ["object", "array"]},
                       # Every number ships with its operating point, so a tier table
                       # without one is not readable and must not render.
                       "operating_point": NONEMPTY_OBJECT,
                       "interval_method": {"type": "string", "minLength": 1}},
    },
    "layers": {
        "type": "object",
        "required": ["counts", "totals", "rule", "against_known_positive"],
        "properties": {"counts": NONEMPTY_OBJECT,
                       # A layer's fields measured only on the residue cannot be compared
                       # against the known pile, and its zero there is an absence rather
                       # than a result. The comparison arm is therefore required, not
                       # optional.
                       "against_known_positive": {"type": ["object", "array"]},
                       "rule": {"type": ["object", "string", "array"]}},
    },
    "layer_rows": {"type": "object"},
    "fields": {
        "type": "object",
        "required": ["pairs_scored", "fields"],
        "properties": {"pairs_scored": {"type": "integer", "minimum": 1},
                       "fields": {"type": ["object", "array"]}},
    },
    "linkage": {
        "type": "object",
        "required": ["result", "parameters", "pairs_used"],
        "properties": {"pairs_used": {"type": "integer", "minimum": 1},
                       "result": NONEMPTY_OBJECT},
    },
    "census": {
        "type": "object",
        # `classes` and `result` are the census itself; `bias` is the direction of the
        # bias, which every number here ships with or is unreadable.
        "required": ["classes", "result", "bias"],
        "properties": {"classes": {"type": ["object", "array"]}},
    },
    "strains": {
        "type": "object",
        # `state` is what makes a zero readable: "searched and found nothing" is a
        # legitimate state and is not the same as not having searched, so `subjects` may
        # be empty and `state` may not be missing.
        "required": ["state", "searched", "subjects", "significance_evalue"],
        "properties": {"state": {"type": "string", "minLength": 1},
                       "subjects": {"type": "array"},
                       "significance_evalue": {"type": ["number", "string"]}},
    },
    "divergent": {"type": "object"},
    "shortlist": {"type": "object"},
    # The three required fields are the census, not the calls. An empty call list, a run
    # whose indexes were all cellular, and a stage that never ran produce the same empty
    # table, so a payload that cannot say which of the three it is fails the contract.
    "viral_calls": {
        "type": "object",
        "required": ["contigs_called_viral", "contigs_identified",
                     "no_viral_index_in_this_table"],
        "properties": {"contigs_called_viral": {"type": "integer", "minimum": 0},
                       "contigs_identified": {"type": "integer", "minimum": 0},
                       "no_viral_index_in_this_table": {"type": "boolean"},
                       "indexes_a_call_could_come_from": {"type": "array"}},
    },
    "crossplant": {"type": "object"},
    "profile": {"type": "object", "minProperties": 1},
    "taxa": {"type": "object", "minProperties": 1},
    "ranking": {
        "type": "object",
        "required": ["unit", "formula", "piles", "blind_to"],
        # `blind_to` is required because the ranking is blind to anything present once,
        # measured, and a ranking that does not say what it cannot see reads as complete.
        "properties": {"piles": {"type": ["object", "array"]},
                       "unit": {"type": "string", "minLength": 1},
                       "blind_to": {"type": ["object", "array", "string"]}},
    },
    "workup": {"type": "object", "minProperties": 1},
    "architecture": {"type": "object", "minProperties": 1},
    "families": {
        "type": "object",
        # `census`, `controls`, `bias` and `operating_points` are all four required, and
        # each for its own reason in CLAUDE.md. A placement share without its operating
        # point is unreadable, because the gathering cutoff and an E-value floor are not
        # close together. A field without its null does not say what it reads on sequence
        # carrying no information, and a null is not a bias statement: the shuffled arm
        # cannot say what the path reads on REAL sequence for the wrong reason, which is
        # what the non-viral arm and the `bias` block are for. `census` may describe a
        # pile where nothing was placed - that is a legitimate measurement - so what is
        # required is the census itself, not a non-zero count in it.
        "required": ["census", "controls", "bias", "operating_points", "atlas",
                     "pairwise_reference", "families", "orfs"],
        "properties": {
            # ZERO GENES ASKED IS A MEASUREMENT, AND REQUIRING ONE WAS A BUG THE
            # END-TO-END FIXTURE CAUGHT. The comment above this schema already said what
            # the rule is - what is required is the census, not a non-zero count in it -
            # and the line below it required `minimum: 1` anyway. The fixture's
            # unidentified pile holds contigs with no open reading frame long enough to
            # score at the stage's residue floor, which is a true statement about a pile
            # of short contigs and an operating point of the stage. With the minimum at 1
            # the report refused the whole page over it, and a reader of their own water
            # would have been told a section was missing when what was missing was a gene
            # over 60 residues. So the keys the panel reads are required and the counts
            # may be zero; a stage that genuinely did not run has no file at all, which
            # is the case the optional declaration already covers.
            "census": {"type": "object",
                       "required": ["orfs_asked", "placed", "unplaced", "evidence",
                                    "profile_share_at_gathering",
                                    "profile_share_at_evalue"],
                       "properties": {"orfs_asked": {"type": "integer", "minimum": 0},
                                      "placed": {"type": "integer", "minimum": 0},
                                      "unplaced": {"type": "integer", "minimum": 0}}},
            "controls": NONEMPTY_OBJECT,
            "bias": NONEMPTY_OBJECT,
            "operating_points": NONEMPTY_OBJECT,
            # The atlas identity, because "hits no family" always means "no family in
            # this atlas" and a run whose page does not carry which atlas it consulted
            # cannot be compared with another one.
            "atlas": {"type": "object", "required": ["sha256_16", "engine"]},
            "pairwise_reference": {"type": "object",
                                   "required": ["sequences", "engine"]},
            "families": {"type": "array"},
            "orfs": {"type": "array"},
        },
    },
    "structures": {
        "type": "object",
        # `null`, `threshold`, `threshold_from` and `placed_by_length_band` are all
        # required, each for a rule in CLAUDE.md. A count without its null does not say
        # what the path reads on sequence carrying no information. A bit threshold without
        # the run that fitted it is a number nobody can check, and this one was fitted in
        # another repository, which makes the provenance field the only link. And the
        # count has a direction of bias - a bit score grows with alignable length, so the
        # threshold is a length filter - so the per-band breakdown is required rather than
        # optional: a single fraction here averages a 1.2% band and a 42.7% band.
        # Zero placed is a legitimate measurement, so what is required is the field and
        # never a non-zero value in it.
        "required": ["genes_asked", "placed", "null", "threshold", "threshold_from",
                     "placed_by_length_band", "library", "search",
                     "translator_bound", "not_a_novelty_score"],
        "properties": {
            "genes_asked": {"type": "integer", "minimum": 0},
            "placed": {"type": "integer", "minimum": 0},
            # `transports` is the field that says whether the imported threshold holds on
            # THIS population, and `reads` is what a page prints beside the count. Both
            # are required because an imported operating point has been measured to fail:
            # cognate fitted one for an amino-acid profile on a benchmark and 28.1% of
            # shuffled ORFs placed at it.
            "null": {"type": "object",
                     "required": ["run", "orfs_scored", "orfs_placed", "transports",
                                  "reads"],
                     "properties": {"orfs_scored": {"type": "integer", "minimum": 0},
                                    "orfs_placed": {"type": "integer", "minimum": 0}}},
            "threshold": {"type": "number"},
            "threshold_from": {"type": "string", "minLength": 20},
            "placed_by_length_band": {"type": "object"},
            "library": {"type": "object", "required": ["source"]},
            "search": {"type": "object", "required": ["superfamilies", "filters"]},
        },
    },
    # Same reasoning as `family_calls`: a TSV, checked for existence, whose contract is
    # one row per gene asked and is asserted in tests/test_structure_sort.py.
    "structure_calls": {},
    # The per-ORF call table is a TSV, so the report checks that it is not empty rather
    # than validating it: the contract it has to meet is one row per ORF asked, which is
    # a property of how it was built and is asserted in tests/test_family_sort.py.
    "family_calls": {},
    # The shuffled arm's own rows, same TSV shape and same reason for not being validated
    # here. It is declared separately rather than reusing `family_calls` because the two
    # files are different findings: one is the measurement, the other is the control every
    # per-length-band bar in the summary is read from, and a report that could not tell
    # them apart could render the control's numbers as the result's.
    "family_null_calls": {},
    "names": {"type": "object", "required": ["names"],
              # `names` may be empty: a run whose subjects are all unnamed in the source
              # FASTA has nothing to map, and that is a measured absence rather than a
              # missing file. The key has to be there, so the page can tell the two apart.
              "properties": {"names": {"type": "object"}}},
    "calibration": {"type": "object"},
    "panel": {"type": "object"},
    "report": {},            # the page is HTML; its check is the render check
    "render_check": {
        "type": "object",
        "required": ["top"],
        "properties": {"top": NONEMPTY_ARRAY},
    },
}


class SchemaError(Exception):
    """A stage output that does not meet its contract with the report."""


def validate(schema_name: str, data) -> list[str]:
    """Problems with `data` under the named schema. Empty means it meets the contract.

    Returns rather than raises, because the caller collects every problem across a run
    and prints them together: a build that stops at the first absence makes the next one
    invisible, and the point of this pass is one list of what the report cannot draw.
    """
    if schema_name not in SCHEMAS:
        raise SchemaError(
            f"no schema named {schema_name!r}. A stage output with no schema is an output "
            f"nothing checks, which is how a page came to render a column of dashes.")
    schema = SCHEMAS[schema_name]
    if not schema:
        return []
    import jsonschema

    validator = jsonschema.Draft202012Validator(schema)
    return [f"{'/'.join(str(p) for p in e.absolute_path) or '(root)'}: {e.message}"
            for e in sorted(validator.iter_errors(data), key=lambda e: e.path)]
