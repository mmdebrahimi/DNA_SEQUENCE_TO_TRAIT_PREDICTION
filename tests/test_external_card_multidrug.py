"""The external roll-up must never render an artifact it cannot read as a blank cell.

Three shapes share the `external-validation-v1` schema string and the
`wiki/external_validation_*.json` namespace: single-cell (top-level `drug`), multi-drug
with TIERED per-drug blocks (Oxford), and multi-drug with UNTIERED flat blocks (Sci234).
`build_cell` reads a single top-level `drug`, so both multi-drug shapes used to render as
ONE cell with drug=None / strict={} / binary=None -- a blank row indistinguishable from a
scored external cell, emitted with exit 0 and a "1 cells" success line.
"""
import json
import pathlib

import pytest

from scripts.build_external_validation_report import (
    UnrenderableArtifact,
    build_cell,
    expand_multidrug,
)

OXFORD = pathlib.Path("wiki/external_validation_oxford_2026-06-15.json")


def test_single_cell_artifact_passes_through_unchanged():
    art = {"drug": "ciprofloxacin", "cohort": "x", "strict": {"sens": 0.9}}
    assert expand_multidrug(art) == [art]


def test_tiered_multidrug_expands_one_cell_per_drug_in_producer_order():
    art = {"cohort": "x", "organism": "E", "drugs": {
        "cipro": {"strict": {"sens": 0.9}, "binary": {"sens": 0.8}},
        "cef": {"strict": {"sens": 0.5}},
    }}
    got = expand_multidrug(art)
    assert [g["drug"] for g in got] == ["cipro", "cef"]      # producer order, not sorted
    assert got[0]["cohort"] == "x" and got[0]["organism"] == "E"   # shared fields carried
    assert got[0]["binary"] == {"sens": 0.8} and got[1]["binary"] is None
    assert "drugs" not in got[0]


def test_neither_key_is_refused_not_blank_filled():
    with pytest.raises(UnrenderableArtifact, match="neither a top-level 'drug' nor a 'drugs'"):
        expand_multidrug({"cohort": "x", "_path": "a.json"})


def test_both_keys_is_refused_as_ambiguous():
    with pytest.raises(UnrenderableArtifact, match="ambiguous"):
        expand_multidrug({"drug": "cipro", "drugs": {"cipro": {}}, "_path": "b.json"})


def test_untiered_block_is_refused_and_names_the_producer_side_fix():
    """A flat block must NOT be filed under a tier it never claimed."""
    art = {"cohort": "sci", "_path": "c.json",
           "drugs": {"cipro": {"n_scored": 231, "sens": 1.0, "spec": 0.984}}}
    with pytest.raises(UnrenderableArtifact) as e:
        expand_multidrug(art)
    msg = str(e.value)
    assert "UNTIERED" in msg and "PRODUCER-SIDE" in msg
    assert "n_scored" in msg and "sens" in msg          # names what it found


def test_the_old_path_really_did_emit_a_blank_cell():
    """Non-vacuity: without expansion, build_cell yields a scored-looking blank."""
    art = {"cohort": "x", "drugs": {"cipro": {"binary": {"sens": 0.935, "n_scored": 2841}}}}
    blank = build_cell(art, None)
    assert blank["drug"] is None and blank["strict"] == {} and blank["binary"] is None, (
        "if this fails the guard is pointless -- build_cell already reads multi-drug"
    )


@pytest.mark.skipif(not OXFORD.exists(), reason="Oxford artifact absent")
def test_the_real_oxford_artifact_expands_to_its_three_drugs_with_real_numbers():
    cells = [build_cell(a, None) for a in
             expand_multidrug(json.loads(OXFORD.read_text(encoding="utf-8")))]
    assert [c["drug"] for c in cells] == ["ciprofloxacin", "ceftriaxone", "gentamicin"]
    assert all(c["binary"] and c["binary"].get("n_scored", 0) > 2800 for c in cells)
    assert cells[0]["binary"]["sens"] == 0.935      # the committed figure, not a placeholder


# --------------------------------------------------------------------------- #
# A FLAT per-drug block renders only when the artifact DECLARES its tier.
# --------------------------------------------------------------------------- #
from scripts.build_external_validation_report import _declared_tier  # noqa: E402

SCI234 = pathlib.Path("wiki/external_validation_sci234_2026-06-16.json")
FLAT = {"cipro": {"n_scored": 231, "sens": 1.0, "spec": 0.984}}


def test_declared_tier_reads_the_first_token_of_primary_metric():
    assert _declared_tier({"primary_metric":
                           "binary (clean measured MIC; strict/relaxed over-exclude)"}) == "binary"
    assert _declared_tier({"primary_metric": "strict"}) == "strict"


def test_an_unrecognised_declaration_is_not_a_licence():
    """Non-vacuity: only the closed enum licenses rendering."""
    for pm in ("accuracy (whatever)", "", "  ", "BINARY-ISH", None, 7, {"a": 1}):
        assert _declared_tier({"primary_metric": pm}) is None, pm
    assert _declared_tier({}) is None


def test_flat_blocks_render_into_the_DECLARED_tier():
    got = expand_multidrug({"cohort": "sci", "primary_metric": "binary (...)", "drugs": FLAT})
    assert len(got) == 1 and got[0]["drug"] == "cipro"
    assert got[0]["binary"] == FLAT["cipro"]          # landed in the declared tier
    assert got[0]["strict"] == {} and got[0]["relaxed"] == {}


def test_flat_blocks_WITHOUT_a_declaration_still_refuse():
    """Regression guard: the declaration is the only route, not a bypass."""
    with pytest.raises(UnrenderableArtifact, match="UNTIERED"):
        expand_multidrug({"cohort": "sci", "drugs": FLAT, "_path": "x.json"})
    with pytest.raises(UnrenderableArtifact, match="UNTIERED"):
        expand_multidrug({"cohort": "sci", "primary_metric": "accuracy",
                          "drugs": FLAT, "_path": "y.json"})


@pytest.mark.skipif(not SCI234.exists(), reason="sci234 artifact absent")
def test_the_real_sci234_artifact_now_renders_its_three_drugs():
    art = json.loads(SCI234.read_text(encoding="utf-8"))
    assert _declared_tier(art) == "binary", "the derived declaration must be present"
    cells = [build_cell(a, None) for a in expand_multidrug(art)]
    assert [c["drug"] for c in cells] == ["ciprofloxacin", "gentamicin", "ceftriaxone"]
    assert cells[0]["binary"]["n_scored"] == 231 and cells[0]["binary"]["sens"] == 1.0
