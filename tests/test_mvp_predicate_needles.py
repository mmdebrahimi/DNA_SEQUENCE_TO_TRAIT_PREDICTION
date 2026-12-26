"""Tests for `scripts/mvp_predicate_needles.py`.

The load-bearing property is the REFUSAL. A deriver that falls back to a plausible guess when
it cannot read a verdict would redefine an acceptance bar while the diff looked cosmetic, so
most of what follows pins the ways it must decline rather than the ways it must succeed.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location(
    "mvp_predicate_needles", _ROOT / "scripts" / "mvp_predicate_needles.py"
)
mpn = importlib.util.module_from_spec(_SPEC)
# Register BEFORE exec: `dataclasses` resolves a field's annotations via
# `sys.modules[cls.__module__]`, so an unregistered module makes @dataclass raise
# AttributeError on `str | None` at import time.
sys.modules[_SPEC.name] = mpn
_SPEC.loader.exec_module(mpn)


NEWLINE = chr(10)
BACKTICK = chr(96)


def _crit(kind, arg, text=""):
    return SimpleNamespace(kind=kind, arg=arg, text=text)


def _verdict_criteria(rel="wiki/fake_verdict.json"):
    return [
        _crit("file-exists", "`scripts/thing.py`", "The script exists"),
        _crit("file-exists", "`" + rel + "`", "A verdict artifact exists"),
        _crit("project-state-row", "Action Log row whose outcome names the verdict",
              "The verdict is recorded here"),
    ]


def _write_verdict(tmp_path, value, rel="wiki/fake_verdict.json", key="verdict"):
    p = tmp_path / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps({key: value}), encoding="utf-8")
    return p


# --------------------------------------------------------------------------- standalone counting


def test_a_token_inside_a_longer_word_is_not_standalone():
    total, alone = mpn.standalone_occurrences("the verdict is WEAKEST of all", "WEAK")
    assert total == 1
    assert alone == 0


def test_a_token_with_non_word_neighbours_is_standalone():
    total, alone = mpn.standalone_occurrences("verdict NO_GAIN, measured", "NO_GAIN")
    assert (total, alone) == (1, 1)


def test_an_underscore_counts_as_a_word_character():
    # NO_GAIN must not be satisfied by NO_GAIN_PENDING; `_` is the usual way these tokens extend.
    total, alone = mpn.standalone_occurrences("state NO_GAIN_PENDING here", "NO_GAIN")
    assert (total, alone) == (1, 0)


# --------------------------------------------------------------------------- candidate choice


def test_a_clean_token_uses_the_bare_form():
    needle, cand, occ = mpn.choose_candidate("the verdict NO_GAIN stands", "NO_GAIN")
    assert (needle, cand, occ) == ("NO_GAIN", "bare-token", 1)


def test_an_ambiguous_token_is_extended_using_the_verdict_prefix():
    text = "it is a WEAKEST case; **VERDICT WEAK by the frozen median rule"
    needle, cand, occ = mpn.choose_candidate(text, "WEAK")
    assert needle == "VERDICT WEAK"
    assert cand == "verdict-prefixed"
    assert occ == 1


def test_a_needle_carrying_a_backtick_is_not_round_trip_safe():
    assert mpn.is_round_trip_safe("NO_GAIN")
    assert mpn.is_round_trip_safe("VERDICT WEAK")
    assert mpn.is_round_trip_safe("null_clean=true")
    assert not mpn.is_round_trip_safe("`WEAK`")
    assert not mpn.is_round_trip_safe("WEAK`")


def test_the_backticked_form_is_never_chosen_even_when_it_would_disambiguate():
    """The backticked form IS unambiguous, and is still rejected -- it does not survive the
    parser, so the cell would not say what the predicate tests."""
    text = "a WEAKEST case; the frozen verdict `WEAK`, and the paired CI"
    assert text.count("`WEAK`") == 1, "the backticked form is present and unambiguous here"
    needle, cand, _ = mpn.choose_candidate(text, "WEAK")
    assert needle is None, "no VERDICT-prefixed form here, and backticks are refused"
    assert cand is None


def test_the_ambiguity_branch_rejects_what_a_naive_substring_check_accepts():
    """Non-vacuity: a plain `token in text` is True here, and that is exactly the bug."""
    text = "the result was WEAKEST overall"
    assert "WEAK" in text  # the naive check a predicate would perform
    needle, cand, _ = mpn.choose_candidate(text, "WEAK")
    assert needle is None, "an ambiguous token with no backticked form must REFUSE"
    assert cand is None


def test_a_token_absent_from_the_ledger_refuses():
    needle, _, occ = mpn.choose_candidate("nothing relevant here", "NO_GAIN")
    assert needle is None
    assert occ == 0


# --------------------------------------------------------------------------- prose literals


def test_a_prose_literal_is_used_verbatim_without_touching_any_artifact(tmp_path):
    c = _crit("project-state-row",
              "Action Log row recording `null_clean=true` from the gate artifact")
    n = mpn.derive_for_predicate(
        ledger_name="x.md", ledger_text="outcome: null_clean=true measured", criterion=c,
        criteria=[c], root=tmp_path, index=5,
    )
    assert n.status == "derived"
    assert n.needle == "null_clean=true"
    assert n.source == "prose-literal"
    assert n.verdict_artifact is None, "the literal path must not consult a verdict artifact"


def test_a_prose_literal_absent_from_the_ledger_refuses(tmp_path):
    c = _crit("project-state-row",
              "Action Log row recording `null_clean=true` from the gate artifact")
    n = mpn.derive_for_predicate(
        ledger_name="x.md", ledger_text="no such string", criterion=c, criteria=[c],
        root=tmp_path, index=5,
    )
    assert n.status == "refused"
    assert "0 times" in n.reason


def test_two_prose_literals_refuse_rather_than_pick_one(tmp_path):
    c = _crit("project-state-row", "Action Log row recording `a=1` and `b=2`")
    n = mpn.derive_for_predicate(
        ledger_name="x.md", ledger_text="a=1 b=2", criterion=c, criteria=[c],
        root=tmp_path, index=5,
    )
    assert n.status == "refused"
    assert "human call" in n.reason


# --------------------------------------------------------------------------- verdict artifacts


def test_a_verdict_is_read_from_the_table_row_and_not_from_the_prose(tmp_path):
    _write_verdict(tmp_path, "NO_GAIN")
    cs = _verdict_criteria()
    # The ledger text mentions a DIFFERENT wiki json; the deriver must ignore it.
    text = "see wiki/some_other_thing.json for context. outcome: NO_GAIN confirmed."
    n = mpn.derive_for_predicate(
        ledger_name="x.md", ledger_text=text, criterion=cs[2], criteria=cs,
        root=tmp_path, index=4,
    )
    assert n.status == "derived"
    assert n.verdict_artifact == "wiki/fake_verdict.json"
    assert n.needle == "NO_GAIN"


def test_an_absent_verdict_artifact_refuses_and_never_guesses(tmp_path):
    cs = _verdict_criteria()  # nothing written to disk
    n = mpn.derive_for_predicate(
        ledger_name="x.md", ledger_text="outcome: SOMETHING", criterion=cs[2], criteria=cs,
        root=tmp_path, index=4,
    )
    assert n.status == "refused"
    assert n.needle is None
    assert n.reason.startswith("verdict artifact absent")


def test_headline_verdict_is_accepted_as_a_verdict_key(tmp_path):
    _write_verdict(tmp_path, "SATURATED", key="headline_verdict")
    cs = _verdict_criteria()
    n = mpn.derive_for_predicate(
        ledger_name="x.md", ledger_text="outcome: SATURATED", criterion=cs[2], criteria=cs,
        root=tmp_path, index=4,
    )
    assert n.status == "derived"
    assert n.verdict_value == "SATURATED"


def test_an_artifact_with_no_verdict_key_refuses(tmp_path):
    _write_verdict(tmp_path, "x", key="unrelated_field")
    cs = _verdict_criteria()
    n = mpn.derive_for_predicate(
        ledger_name="x.md", ledger_text="outcome", criterion=cs[2], criteria=cs,
        root=tmp_path, index=4,
    )
    assert n.status == "refused"
    assert "no verdict/headline_verdict/reading key" in n.reason


def test_no_wiki_json_criterion_refuses(tmp_path):
    cs = [_crit("file-exists", "`scripts/only.py`"),
          _crit("project-state-row", "Action Log row whose outcome names the verdict")]
    n = mpn.derive_for_predicate(
        ledger_name="x.md", ledger_text="outcome", criterion=cs[1], criteria=cs,
        root=tmp_path, index=4,
    )
    assert n.status == "refused"
    assert "no file-exists wiki/*.json criterion" in n.reason


def test_two_wiki_json_criteria_disambiguate_by_the_word_verdict(tmp_path):
    _write_verdict(tmp_path, "NO_GAIN", rel="wiki/b.json")
    cs = [
        _crit("file-exists", "`wiki/a.json`", "An acceptance bar exists"),
        _crit("file-exists", "`wiki/b.json`", "A verdict artifact exists"),
        _crit("project-state-row", "Action Log row whose outcome names the verdict"),
    ]
    n = mpn.derive_for_predicate(
        ledger_name="x.md", ledger_text="outcome NO_GAIN", criterion=cs[2], criteria=cs,
        root=tmp_path, index=4,
    )
    assert n.status == "derived"
    assert n.verdict_artifact == "wiki/b.json"


def test_two_wiki_json_criteria_neither_naming_verdict_refuses(tmp_path):
    cs = [
        _crit("file-exists", "`wiki/a.json`", "A bar exists"),
        _crit("file-exists", "`wiki/b.json`", "A result exists"),
        _crit("project-state-row", "Action Log row whose outcome names the verdict"),
    ]
    n = mpn.derive_for_predicate(
        ledger_name="x.md", ledger_text="outcome", criterion=cs[2], criteria=cs,
        root=tmp_path, index=4,
    )
    assert n.status == "refused"
    assert "none uniquely says 'verdict'" in n.reason


# --------------------------------------------------------------------------- the real ledgers


def _soraya_available():
    try:
        mpn.scan(_ROOT)
    except ImportError:
        return False
    return True


@pytest.mark.skipif(not _soraya_available(),
                    reason="the soraya toolkit (mvp_criteria) is not on this host")
def test_the_committed_ledgers_derive_eight_needles_and_refuse_exactly_one():
    needles = mpn.scan(_ROOT)
    rep = mpn.report(needles)
    assert rep["n_prose_predicates"] == 9
    assert rep["n_derived"] == 8
    assert rep["n_refused"] == 1
    assert rep["n_refused_unexpected"] == 0, "every refusal must be an absent artifact, not a defect"
    refused = [n for n in needles if n.status == "refused"]
    assert refused[0].ledger.startswith("glm-self-distillation")
    assert refused[0].verdict_artifact == "wiki/glm_self_distillation_verdict.json"


@pytest.mark.skipif(not _soraya_available(),
                    reason="the soraya toolkit (mvp_criteria) is not on this host")
def test_the_learned_representation_needle_is_widened_because_weak_is_ambiguous():
    """The one case where the ambiguity rule changes the answer on real data."""
    needles = {(n.ledger, n.criterion_index): n for n in mpn.scan(_ROOT)}
    n = needles[("glm-learned-representation-2026-10-07.md", 4)]
    assert n.verdict_value == "WEAK"
    assert n.needle == "VERDICT WEAK", "a bare WEAK would also match WEAKEST"
    assert n.candidate_used == "verdict-prefixed"
    # Deliberately >= rather than == : the occurrence count is a property of a MUTABLE ledger, and
    # pinning it would make any future Action Log row fail this test. Unambiguity is asserted by
    # `candidate_used`, which is the property that matters.
    assert n.occurrences >= 1


@pytest.mark.skipif(not _soraya_available(),
                    reason="the soraya toolkit (mvp_criteria) is not on this host")
def test_every_derived_needle_survives_the_real_parser_round_trip():
    """The invariant, checked against the ACTUAL parser rather than a reimplementation.

    A needle is only useful if the predicate cell that holds it parses back to the same
    string. This also documents the trap it guards: a backtick-delimited needle does NOT.
    """
    sys.path.insert(0, mpn._SORAYA_SCRIPTS)
    import mvp_criteria as mc

    def recovered(needle):
        rows = [
            "## MVP Criteria",
            "",
            "| # | Criterion | Kind | Predicate |",
            "|---|---|---|---|",
            "| 1 | x | project-state-row | "
            + BACKTICK + "project_state/x.md:" + needle + BACKTICK + " |",
            "",
            "## Next",
        ]
        cs = mc.parse_mvp_criteria(NEWLINE.join(rows))
        assert len(cs) == 1
        return cs[0].arg.partition(":")[2]

    derived = [n for n in mpn.scan(_ROOT) if n.status == "derived"]
    assert len(derived) == 8, "guard against a vacuous loop"
    for n in derived:
        assert recovered(n.needle) == n.needle, (
            f"{n.ledger} c{n.criterion_index}: {n.needle!r} was mangled by the parser"
        )

    # The trap, pinned: a backtick-delimited needle loses its closing backtick, so the
    # cell would not say what the predicate tests.
    mangled = recovered(BACKTICK + "WEAK" + BACKTICK)
    assert mangled == BACKTICK + "WEAK"
    assert mangled != BACKTICK + "WEAK" + BACKTICK


@pytest.mark.skipif(not _soraya_available(),
                    reason="the soraya toolkit (mvp_criteria) is not on this host")
def test_verify_exits_zero_because_the_only_refusal_is_expected():
    assert mpn.main(["--root", str(_ROOT), "--json", "--verify"]) == 0
