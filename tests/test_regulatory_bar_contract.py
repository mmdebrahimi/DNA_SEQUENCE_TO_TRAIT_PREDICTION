"""The acceptance bar is DATA that names code surfaces, and nothing checked the tie.

`wiki/regulatory_activity_acceptance_bar.json` was frozen on 2026-11-26 and, measured on
2026-11-28, NO code or test read it: a grep for `regulatory_activity_acceptance_bar` across
`tests/`, `scripts/` and `dna_decode/` returned nothing. Meanwhile the baseline-panel membership
list existed in THREE places that agreed only by coincidence -- the bar's `panel_order`, the
`members` tuple local to `regulatory_baselines.panel_is_complete`, and a third literal in
`tests/test_regulatory_baselines.py`.

Why that lands on the bar's FIRST check specifically. `check_order` row 1 is
`["panel_complete", "INDETERMINATE_PANEL_INCOMPLETE"]`. Add a sixth baseline to `panel_order`
and `panel_is_complete` still returns True on the five it knows, so the bar's opening gate
silently UNDER-fires: a panel the bar considers incomplete grades as complete. That is the same
bar-versus-grader drift shape as the `frame_verdict` defect (9 outcomes against a bar naming 8),
reproduced in a newer bar before it has scored anything.

These tests assert the RELATIONSHIP, never a snapshot of either side. Adding a baseline to both
the bar and the code keeps them green; adding it to only one turns them red. Nothing here writes
to the bar, and nothing re-states the five member names -- restating them would be a fourth copy,
and it would pass while the drift it exists to catch went unnoticed.
See [[feedback_pin_the_source_when_the_defect_is_duplication]].
"""
from __future__ import annotations

import importlib
import json
from pathlib import Path

import pytest

from dna_decode.eval.regulatory_baselines import panel_is_complete

BAR_PATH = Path(__file__).resolve().parents[1] / "wiki" / "regulatory_activity_acceptance_bar.json"

# NO expected-panel-SIZE constant here, deliberately. An earlier draft pinned the count at 5, which
# contradicted this module's own contract: a LEGITIMATE joint change -- a sixth baseline added to
# both the bar and the code -- would have turned it red, and it was a snapshot of another lane's
# file, the very shape this repo keeps retracting (see the `n_joined == 23064` conversion). The
# checks below loop over the LIVE `panel_order`, so a new member is covered automatically and no
# count needs maintaining.


def _bar():
    if not BAR_PATH.exists():  # pragma: no cover - the bar is tracked
        pytest.skip("acceptance bar absent at {}".format(BAR_PATH))
    return json.loads(BAR_PATH.read_text(encoding="utf-8"))


def _declared_members_the_code_does_not_require(panel):
    """Names in `panel_order` whose omission still leaves `panel_is_complete` True.

    Each such name is a member the bar declares and the grader never checks, so
    `INDETERMINATE_PANEL_INCOMPLETE` cannot fire for it. Pure function of the list passed in, so
    it can be run against a simulated panel to show the guard fires.
    """
    unenforced = []
    for omitted in panel:
        record = {name: object() for name in panel if name != omitted}
        if panel_is_complete(record):
            unenforced.append(omitted)
    return unenforced


def test_the_bar_parses_and_declares_a_panel_order():
    """Precondition. A bar that stopped carrying `panel_order` would silently void every tie
    below, so this failing is the difference between a broken pin and a passing vacuous one."""
    bar = _bar()
    assert bar["schema"] == "regulatory-activity-acceptance-bar-v1"
    panel = bar["panel_order"]
    assert isinstance(panel, list) and panel, "panel_order must be a non-empty list"
    assert len(set(panel)) == len(panel), "panel_order has duplicate members: {}".format(panel)


def test_a_record_holding_every_member_the_BAR_declares_is_complete_to_the_CODE():
    """Catches drift where the CODE starts requiring a member the bar does not declare.

    The grader would then refuse a panel that satisfies the frozen bar, firing
    INDETERMINATE_PANEL_INCOMPLETE on a run which actually met it -- the over-fire direction.
    """
    panel = _bar()["panel_order"]
    record = {name: object() for name in panel}
    assert panel_is_complete(record), (
        "panel_is_complete() refused a record holding every member the frozen bar declares in "
        "panel_order ({}). The code requires something the bar does not name, so the bar's first "
        "check refuses runs that satisfy it.".format(panel)
    )


def test_every_member_the_BAR_declares_is_actually_REQUIRED_by_the_CODE():
    """Catches drift where the BAR declares a member the code never checks -- the under-fire.

    This is the direction that matters for a bar nothing reads: a sixth name added to
    `panel_order` alone leaves `panel_is_complete` returning True on five, so
    `INDETERMINATE_PANEL_INCOMPLETE` never fires and the bar's opening gate is decorative.
    """
    panel = _bar()["panel_order"]
    unenforced = _declared_members_the_code_does_not_require(panel)
    assert not unenforced, (
        "panel_is_complete() accepts a record missing {}, which the frozen bar declares in "
        "panel_order. The bar's first check (panel_complete -> INDETERMINATE_PANEL_INCOMPLETE) "
        "cannot fire for those members, so an incomplete panel grades as complete."
        .format(unenforced)
    )


def test_the_under_fire_check_is_NON_VACUOUS_against_a_simulated_sixth_baseline():
    """Show the guard FIRES. A check that cannot reject anything is not a control.

    Simulates the exact drift in memory -- a sixth name appended to `panel_order` with nothing
    added to the code -- and asserts the helper reports it. The real bar file is never written
    to; only a list copy is extended.
    """
    panel = list(_bar()["panel_order"])
    invented = "__simulated_sixth_baseline__"
    assert invented not in panel

    assert _declared_members_the_code_does_not_require(panel) == [], (
        "precondition: the real panel should have no unenforced members here"
    )
    unenforced = _declared_members_the_code_does_not_require(panel + [invented])
    assert invented in unenforced, (
        "the under-fire check did NOT flag a baseline declared only in the bar, so it cannot "
        "detect the drift it exists for. Guard is vacuous."
    )


def test_the_bar_names_a_primary_measurement_FUNCTION_that_actually_RESOLVES():
    """The bar names `dna_decode.eval.regulatory_metric.regulatory_association` as its primary
    measurement, and nothing imported it -- so a rename would leave the frozen bar pointing at a
    dead symbol while every test stayed green."""
    dotted = _bar()["primary_measurement"]["function"]
    module_path, _, attr = dotted.rpartition(".")
    module = importlib.import_module(module_path)
    assert hasattr(module, attr), (
        "the frozen bar names {!r} as its primary measurement, but {!r} does not exist in {!r}. "
        "The bar points at a symbol that no longer resolves.".format(dotted, attr, module_path)
    )
    assert callable(getattr(module, attr)), "{} resolved but is not callable".format(dotted)


def test_every_outcome_the_CHECK_ORDER_can_return_is_a_DECLARED_outcome():
    """The `frame_verdict` defect, pinned here before this bar has scored anything.

    That grader could return a 9th verdict against a bar naming 8 outcomes, so a real run could
    land on a verdict the bar gave no reading for. This bar's last `check_order` row maps to a
    PAIR of outcomes, so the mapping is flattened before comparison.
    """
    bar = _bar()
    declared = set(bar["outcomes"])
    reachable = set()
    for _check, result in bar["check_order"]:
        reachable.update([result] if isinstance(result, str) else result)

    assert reachable <= declared, (
        "check_order can return {}, which `outcomes` does not declare. The grader could return a "
        "verdict the frozen bar gives no reading for."
        .format(sorted(reachable - declared))
    )
    assert declared <= reachable, (
        "`outcomes` declares {}, which no check_order row can return. An unreachable outcome is "
        "either dead or a check is missing.".format(sorted(declared - reachable))
    )


# ---------------------------------------------------------------- direction declarations (2026-12-05)
#
# The fourth member of the vacuous-comparison family. The three guards above and in the baselines
# module cover COMPLETENESS (is every declared member present), MEMBERSHIP (is the primary one of its
# own baselines) and REACHABILITY (is a present member inert). All three are orthogonal to DIRECTION:
# a member can be present, reachable, distinct from the primary, and still point the wrong way.

def test_every_member_the_BAR_declares_carries_a_DIRECTION_declaration():
    """A new panel member cannot ship without saying which way it is supposed to point.

    Keyed off the BAR's `panel_order` rather than the code's `PANEL_MEMBERS`, so the guard compares
    two INDEPENDENTLY maintained lists. Keying it off the code's own tuple would compare the
    declaration table against the list it was written beside, and would pass however many members the
    bar had gained.
    """
    from dna_decode.eval.panel_direction import assert_declarations_cover
    from dna_decode.eval.regulatory_baselines import MEMBER_DIRECTIONS, RETIRED_PANEL_MEMBERS

    bar = json.loads(BAR_PATH.read_text(encoding="utf-8"))
    # `retired` is passed from the CODE's tuple while `members` comes from the BAR, so the two
    # lists stay independently maintained -- the whole point of keying this off the bar. A member
    # retired from the panel keeps its declaration (the 2026-12-06 retirement rests on its measured
    # verdict), and a declaration for a name in neither set is still caught.
    assert_declarations_cover(tuple(bar["panel_order"]), MEMBER_DIRECTIONS,
                              retired=RETIRED_PANEL_MEMBERS)


def test_NO_panel_member_is_RANDOMIZED__the_fifth_gate_TRIPWIRE():
    """DECISION 1 (2026-12-06) ANSWERED NO: the direction verdict is NOT a gating check. This is
    what shipped instead, and it exists to make that answer EXPIRE rather than persist by default.

    The reasoning it encodes. A gate on direction could only ever fire on a RANDOMIZED member --
    a deterministic fit has nothing to redraw, so `classify_member_direction` returns
    NOT_RANDOMIZED_DECLARATION_ONLY for it. After `locus_label_shuffled` was retired from
    `panel_order` on 2026-12-06 every remaining member is deterministic, so a fifth gating check
    would have been DEAD VOCABULARY on the day it shipped -- and it would have cost an edit to
    `check_order`, whose `frozen_before` is "any human regulatory-activity model score". Spending
    the single most consequential edit available on this bar to add a check that cannot fire is the
    worst available trade.

    This repo has refused exactly this shape once before and the precedent is cited two files over:
    the `doubt_layer` renderer was deliberately NOT written because no cell could trigger it, and a
    tripwire shipped in its place. `CONDITIONAL_PANEL_MEMBERS` in `regulatory_baselines` carries the
    same note. Don't ship speculative output; make its absence detectable when it starts mattering.

    So this test goes RED the moment the panel gains a randomized member -- which is the first
    moment there is anything to answer the gating question ABOUT. Answer it then, with a real member
    in hand, instead of now on a single historical case.

    It reads the BAR for membership and the CODE for randomization, so the two stay independent.
    """
    from dna_decode.eval.regulatory_baselines import MEMBER_DIRECTIONS

    bar = json.loads(BAR_PATH.read_text(encoding="utf-8"))
    randomized = [name for name in bar["panel_order"]
                  if getattr(MEMBER_DIRECTIONS.get(name), "randomized", False)]
    assert not randomized, (
        "panel_order has gained a RANDOMIZED member: {}. Decision 1 of 2026-12-06 answered NO to a "
        "fifth gating check ONLY because no panel member could trigger one, which made the gate "
        "dead vocabulary. That premise no longer holds, so the question is live again: should the "
        "direction verdict become a gating check in check_order? Answer it deliberately -- do not "
        "silence this test. Note that check_order's frozen_before is 'any human "
        "regulatory-activity model score', so the amendment window is closed once a predictor has "
        "been scored.".format(randomized)
    )


def test_the_fifth_gate_TRIPWIRE_is_NON_VACUOUS():
    """The tripwire must fire on a randomized panel member, and must NOT fire on a retired one.

    The second half is the part worth testing. `locus_label_shuffled` is retired from the panel and
    its declaration is KEPT (randomized=True) because the retirement rests on its measured verdict.
    A tripwire that scanned the declaration TABLE instead of the PANEL would therefore be red right
    now, for a member that gates nothing -- so it would have been silenced on day one and would
    never have fired for a real reason.
    """
    from dna_decode.eval.regulatory_baselines import MEMBER_DIRECTIONS, RETIRED_PANEL_MEMBERS

    bar = json.loads(BAR_PATH.read_text(encoding="utf-8"))

    # The retained retired declaration IS randomized, and is NOT in the panel. Both halves asserted,
    # so this stays a real control rather than a tautology if the declaration is ever dropped.
    assert MEMBER_DIRECTIONS["locus_label_shuffled"].randomized is True
    assert "locus_label_shuffled" not in bar["panel_order"]
    assert "locus_label_shuffled" in RETIRED_PANEL_MEMBERS

    # Simulate the panel gaining it back: the tripwire's predicate must now flag it.
    grown = list(bar["panel_order"]) + ["locus_label_shuffled"]
    flagged = [n for n in grown
               if getattr(MEMBER_DIRECTIONS.get(n), "randomized", False)]
    assert flagged == ["locus_label_shuffled"], flagged


def test_the_direction_declaration_guard_is_NON_VACUOUS():
    """Simulate a bar that gained a seventh member: the guard must name it."""
    from dna_decode.eval.panel_direction import DirectionError, assert_declarations_cover
    from dna_decode.eval.regulatory_baselines import MEMBER_DIRECTIONS

    bar = json.loads(BAR_PATH.read_text(encoding="utf-8"))
    grown = tuple(bar["panel_order"]) + ("gc_dinucleotide",)
    with pytest.raises(DirectionError) as exc:
        assert_declarations_cover(grown, MEMBER_DIRECTIONS)
    assert "gc_dinucleotide" in str(exc.value)


def test_the_panel_orientation_is_a_DECLARED_orientation():
    from dna_decode.eval.panel_direction import ORIENTATIONS
    from dna_decode.eval.regulatory_baselines import PANEL_ORIENTATION

    assert PANEL_ORIENTATION in ORIENTATIONS


def test_the_direction_defect_KIND_is_not_folded_into_the_reachability_mapping():
    """Reachability and direction are different questions; one mapping must not answer both.

    `UNREACHABLE_MEMBERS` drives `panel_reachability`. Adding a direction `kind` to it would make a
    function named for reachability return a direction answer -- the same conflation that made
    `panel_is_complete` answer a different question and silently void a drift guard.
    """
    from dna_decode.eval.regulatory_baselines import (
        DIRECTION_KIND_ANTI_CORRELATED,
        UNREACHABLE_MEMBERS,
    )

    kinds = {v["kind"] for v in UNREACHABLE_MEMBERS.values()}
    assert kinds, "guard is vacuous if the mapping is empty"
    assert DIRECTION_KIND_ANTI_CORRELATED not in kinds


def test_the_null_member_declares_BOTH_references_and_the_baselines_declare_NEITHER():
    """Only a randomized member is measurable, so only it may name references.

    A baseline that named references would invite a concentration verdict on a deterministic fit,
    which is a measurement claim about something that was never redrawn.
    """
    from dna_decode.eval.regulatory_baselines import MEMBER_DIRECTIONS

    randomized = {n for n, d in MEMBER_DIRECTIONS.items() if d.randomized}
    assert randomized == {"locus_label_shuffled"}, (
        "exactly one regulatory member is seeded; if this changed, the measured arm changed too")
    for name, decl in MEMBER_DIRECTIONS.items():
        if decl.randomized:
            assert decl.expected_reference and decl.forbidden_reference
        else:
            assert decl.expected_reference is None and decl.forbidden_reference is None, (
                "%s is deterministic but names a reference" % name)


# -------------------------------------------- the disclosure the airtightness probe renders (Step 5)
#
# Nothing tested `panel_direction_disclosure` in EITHER branch, and its measured branch had never
# run: the only probe run before the artifact reached v2 reported `not_yet_measured` for the member,
# so the branch that produces the actual finding was unexercised.

def _disclosure():
    import importlib.util

    root = BAR_PATH.resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "_airtight", root / "scripts" / "regulatory_scorer_airtightness_probe.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.panel_direction_disclosure(json.loads(BAR_PATH.read_text(encoding="utf-8")))


def test_the_disclosure_reports_the_MEASURED_verdict_for_the_seeded_member():
    from dna_decode.eval.panel_direction import INVERTED_CONCENTRATES_ON_FORBIDDEN

    d = _disclosure()
    m = d["members"]["locus_label_shuffled"]
    assert m["measurable"] is True
    assert m["verdict"] == INVERTED_CONCENTRATES_ON_FORBIDDEN, (
        "the measured branch must read the committed artifact; `not_yet_measured` here means the "
        "artifact is absent or still at schema v1")
    assert m["is_a_problem"] is True
    assert m["sds_from_forbidden"] < m["sds_from_expected"]
    assert m["side_check"]["sits_on_worse_side_of_primary"] is False


def test_the_disclosure_reports_the_deterministic_members_as_DECLARATION_ONLY():
    from dna_decode.eval.panel_direction import NOT_RANDOMIZED_DECLARATION_ONLY

    d = _disclosure()
    for name in ("gc_content", "kmer_ridge"):
        m = d["members"][name]
        assert m["measurable"] is False
        assert m["verdict"] == NOT_RANDOMIZED_DECLARATION_ONLY
        assert "is_a_problem" not in m, (
            "a declaration is not a measurement, so it must not carry a measured-problem flag")


def test_the_disclosure_degrades_to_not_yet_measured_rather_than_DROPPING_the_member(tmp_path,
                                                                                    monkeypatch):
    """Offline-safe: with no artifact the block must still render, and must not read as clean.

    A dropped member looks identical to a member with nothing wrong, which is the failure this whole
    arm is about. Exercised by pointing the probe's ROOT at an empty directory.
    """
    import importlib.util

    root = BAR_PATH.resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "_airtight_offline", root / "scripts" / "regulatory_scorer_airtightness_probe.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    monkeypatch.setattr(mod, "ROOT", tmp_path)

    d = mod.panel_direction_disclosure(json.loads(BAR_PATH.read_text(encoding="utf-8")))
    m = d["members"]["locus_label_shuffled"]
    assert m["verdict"] == "not_yet_measured"
    assert m["measurable"] is True, "it is still measurable; only the artifact is missing"
    assert "is_a_problem" not in m
    assert "absence" in m["why"] or "absent" in m["why"]


def test_the_disclosure_declares_itself_a_DISCLOSURE_and_names_the_frozen_constraint():
    d = _disclosure()
    assert "DISCLOSURE ONLY" in d["scope"]
    assert "frozen" in d["scope"]
    # Panel PLUS retired-but-measurable members (2026-12-06). Keying this to `panel_order` alone
    # would have let the retirement of a MEASURED member silently delete its own disclosure.
    from dna_decode.eval.regulatory_baselines import MEMBER_DIRECTIONS, RETIRED_PANEL_MEMBERS
    panel = json.loads(BAR_PATH.read_text(encoding="utf-8"))["panel_order"]
    expected = set(panel) | {
        n for n in RETIRED_PANEL_MEMBERS
        if n not in panel and getattr(MEMBER_DIRECTIONS.get(n), "randomized", False)
    }
    assert set(d["members"]) == expected, (d["members"].keys(), expected)
    for name in expected - set(panel):
        assert d["members"][name]["retired_from_panel"] is True
        assert "gates_nothing" in d["members"][name], (
            "a retired member must say it gates nothing, or a reader may read it as a threshold")


# ------------------------------------------- the disclosure's UNDECLARED and DEGRADED branches
#
# `_disclosure()` above exercises the happy path on the canonical bar. Three branches of
# `panel_direction_disclosure` had no test at all, and each of them is a path where a reader could
# mistake "nothing was measured" for "nothing is wrong" -- the failure this whole arm exists for.

def _airtight():
    """Load the probe module by path. Same mechanism as `_disclosure`, reusable by name."""
    import importlib.util

    root = BAR_PATH.resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "_airtight_mod", root / "scripts" / "regulatory_scorer_airtightness_probe.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _bar_dict():
    return json.loads(BAR_PATH.read_text(encoding="utf-8"))


def test_the_disclosure_reports_an_UNDECLARED_member_rather_than_OMITTING_it():
    """A bar that grew a member the code has never heard of must still render that member.

    The contract test above turns red in that situation, but this probe runs independently of the
    suite; omitting the unknown member would make its report read as complete.
    """
    bar = _bar_dict()
    bar["panel_order"] = list(bar["panel_order"]) + ["gc_dinucleotide"]

    d = _airtight().panel_direction_disclosure(bar)
    entry = d["members"]["gc_dinucleotide"]
    assert entry["status"] == "UNDECLARED"
    assert "verdict" not in entry and "is_a_problem" not in entry, (
        "an undeclared member has no direction answer, so it must not carry one")
    # The declared members are unaffected by the unknown one.
    assert d["members"]["locus_label_shuffled"]["verdict"] != "UNDECLARED"


def test_a_CORRUPT_measured_artifact_degrades_rather_than_raising(tmp_path, monkeypatch):
    """Unparseable JSON on disk must not propagate out of a disclosure.

    The `except (OSError, ValueError)` arm had no test. Pinning the VERDICT only, deliberately: the
    `why` text on this branch says the artifact is "absent", which is not true when it is present and
    corrupt. That wording is reported as an observation, not corrected here -- editing a producer's
    prose is not a test's business.
    """
    mod = _airtight()
    monkeypatch.setattr(mod, "ROOT", tmp_path)
    (tmp_path / "wiki").mkdir()
    (tmp_path / "wiki" / "regulatory_control_direction_2026-12-05.json").write_text(
        "{ this is not json", encoding="utf-8")

    m = mod.panel_direction_disclosure(_bar_dict())["members"]["locus_label_shuffled"]
    assert m["verdict"] == "not_yet_measured"
    assert m["measurable"] is True
    assert "is_a_problem" not in m, "an unmeasured member must not read as measured-and-clean"


def test_an_artifact_at_schema_v1_degrades_rather_than_reading_as_MEASURED(tmp_path, monkeypatch):
    """The case the offline test's docstring names but never exercised.

    A v1 artifact is present and parses; it simply carries no `direction_verdict`, because the
    classifier was not wired in when it was written. That must degrade exactly like absence.
    """
    mod = _airtight()
    monkeypatch.setattr(mod, "ROOT", tmp_path)
    (tmp_path / "wiki").mkdir()
    (tmp_path / "wiki" / "regulatory_control_direction_2026-12-05.json").write_text(
        json.dumps({"schema": "regulatory-control-direction-v1",
                    "observed": {"pooled": 0.29, "conditioned_true_grouping": 0.28}}),
        encoding="utf-8")

    m = mod.panel_direction_disclosure(_bar_dict())["members"]["locus_label_shuffled"]
    assert m["verdict"] == "not_yet_measured"
    assert "is_a_problem" not in m


# --------------------------------------------- the augment-only guard, SHOWN TO FIRE on each state
#
# `main()` refuses if computing the disclosure moved any of four pieces of shared state. The commit
# that added it records that the FIRST form of this guard -- comparing the scorer's verdicts before
# and after -- was vacuous under both injections its own comment names, and that it was replaced
# rather than documented. Nothing committed then showed the REPLACEMENT firing, which leaves the
# same question open one level down: a guard is only a guard once it has been seen to reject.
#
# See [[feedback_a_guard_must_be_shown_to_fire]].

WATCHED_SHARED_STATE = ("bar", "UNREACHABLE_MEMBERS", "MEMBER_DIRECTIONS", "PANEL_MEMBERS")


@pytest.mark.parametrize("target", WATCHED_SHARED_STATE)
def test_the_augment_only_guard_FIRES_on_each_piece_of_state_it_watches(target, monkeypatch):
    """One stand-in disclosure per watched name; `main()` must REFUSE and NAME the one that moved."""
    from dna_decode.eval import regulatory_baselines as baselines

    mod = _airtight()
    # The guard is independent of the scorer cases, and stubbing them keeps the injection hermetic.
    monkeypatch.setattr(mod, "run", lambda bar: [])

    def mutating_disclosure(bar):
        if target == "bar":
            bar["panel_order"] = list(bar["panel_order"])[:-1]
        else:
            current = getattr(baselines, target)
            grown = (tuple(current) + ("injected_member",) if isinstance(current, tuple)
                     else {**current, "injected_member": {"kind": "x", "reason": "y"}})
            # Via monkeypatch so the rebind is undone whether or not the guard fires.
            monkeypatch.setattr(baselines, target, grown)
        return {"members": {}}

    monkeypatch.setattr(mod, "panel_direction_disclosure", mutating_disclosure)

    with pytest.raises(SystemExit) as exc:
        mod.main([])
    assert "REFUSED" in str(exc.value)
    assert target in str(exc.value), (
        "the refusal must name WHICH state moved; got %r" % str(exc.value))


def test_the_guard_does_NOT_fire_on_the_real_disclosure_and_the_probe_stays_read_only(tmp_path):
    """The negative control, and the other half of 'augment-only'.

    Without this, every assertion above is satisfied by a guard that fires unconditionally. It also
    checks the probe leaves `UNREACHABLE_MEMBERS` as it found it -- `run()` reassigns that mapping
    per case, so a probe that failed to restore it would quietly change how its neighbours in this
    suite grade.
    """
    from dna_decode.eval import regulatory_baselines as baselines

    before = dict(baselines.UNREACHABLE_MEMBERS)
    out = tmp_path / "airtightness.json"          # never the repo
    assert _airtight().main(["--out", str(out)]) == 0

    assert dict(baselines.UNREACHABLE_MEMBERS) == before
    report = json.loads(out.read_text(encoding="utf-8"))
    # Panel PLUS retired-but-measurable (2026-12-06), same reason as the disclosure test above:
    # the retirement of a MEASURED member must not delete its own disclosure.
    from dna_decode.eval.regulatory_baselines import MEMBER_DIRECTIONS, RETIRED_PANEL_MEMBERS
    _panel = _bar_dict()["panel_order"]
    _expected = set(_panel) | {
        n for n in RETIRED_PANEL_MEMBERS
        if n not in _panel and getattr(MEMBER_DIRECTIONS.get(n), "randomized", False)
    }
    assert set(report["panel_direction"]["members"]) == _expected

# --------------------------------------- the consumer RESOLVES the artifact instead of pinning a date
#
# The dated filename `regulatory_control_direction_2026-12-05.json` was hardcoded in the producer AND
# in the disclosure. `wiki/` holds roughly 200 dated JSON artifacts, so re-running a probe under a new
# date is routine in this repo -- after which the disclosure would have reported `not_yet_measured`
# forever, and (after the reason-tracking fix) with a confident, correct-sounding explanation, which
# is worse than a bare absence. These pin the resolution.

def _verdict_record(pooled=0.29, member_centre=0.2905):
    """A minimal artifact carrying a readable direction verdict."""
    return {
        "schema": "regulatory-control-direction-v3",
        "observed": {"pooled": pooled, "conditioned_true_grouping": 0.28},
        "direction_verdict": {
            "member_locus_label_shuffled": {
                "verdict": "INVERTED_CONCENTRATES_ON_FORBIDDEN",
                "concentration": "on_forbidden",
                "centre": member_centre,
            },
        },
    }


def test_the_disclosure_finds_an_artifact_under_a_DATE_IT_WAS_NEVER_TOLD(tmp_path, monkeypatch):
    """The regression. A future-dated artifact must be read, not reported as absent."""
    mod = _airtight()
    monkeypatch.setattr(mod, "ROOT", tmp_path)
    (tmp_path / "wiki").mkdir()
    (tmp_path / "wiki" / "regulatory_control_direction_2027-04-19.json").write_text(
        json.dumps(_verdict_record()), encoding="utf-8")

    d = mod.panel_direction_disclosure(_bar_dict())
    m = d["members"]["locus_label_shuffled"]
    assert m["verdict"] == "INVERTED_CONCENTRATES_ON_FORBIDDEN", (
        "a date the code was never told about must still resolve; this is the whole defect")
    assert d["artifact"]["read"] == "regulatory_control_direction_2027-04-19.json"


def test_the_disclosure_reads_the_NEWEST_when_several_dates_are_present(tmp_path, monkeypatch):
    """Artifacts accrue here rather than being replaced, so newest-wins must be the rule.

    The two records carry deliberately DIFFERENT centres, so reading the wrong one cannot pass by
    coincidence -- a same-value fixture would make this test green under either resolution.
    """
    mod = _airtight()
    monkeypatch.setattr(mod, "ROOT", tmp_path)
    (tmp_path / "wiki").mkdir()
    (tmp_path / "wiki" / "regulatory_control_direction_2026-12-05.json").write_text(
        json.dumps(_verdict_record(member_centre=0.1111)), encoding="utf-8")
    (tmp_path / "wiki" / "regulatory_control_direction_2026-12-31.json").write_text(
        json.dumps(_verdict_record(member_centre=0.9999)), encoding="utf-8")

    d = mod.panel_direction_disclosure(_bar_dict())
    assert d["artifact"]["read"] == "regulatory_control_direction_2026-12-31.json"
    assert d["artifact"]["n_matching_found"] == 2


def test_the_disclosure_REPORTS_which_artifact_it_read(tmp_path, monkeypatch):
    """A verdict whose provenance is invisible cannot be audited against the right producer run."""
    mod = _airtight()
    monkeypatch.setattr(mod, "ROOT", tmp_path)
    (tmp_path / "wiki").mkdir()
    d = mod.panel_direction_disclosure(_bar_dict())
    assert d["artifact"]["read"] is None, "nothing present, so nothing claimed as read"
    assert d["artifact"]["n_matching_found"] == 0
    assert d["members"]["locus_label_shuffled"]["verdict"] == "not_yet_measured"


def test_ROOT_is_read_at_CALL_time_so_the_fixture_is_not_silently_ignored(tmp_path, monkeypatch):
    """A module-level constant would make every test above pass against the REAL wiki/ directory.

    That is the failure mode worth pinning: the tests would be green, the monkeypatch would do
    nothing, and the committed artifact would be answering for the fixture. Asserting on the count
    proves the patched root is what was globbed.
    """
    mod = _airtight()
    monkeypatch.setattr(mod, "ROOT", tmp_path)
    (tmp_path / "wiki").mkdir()
    d = mod.panel_direction_disclosure(_bar_dict())
    assert d["artifact"]["n_matching_found"] == 0, (
        "the real wiki/ holds at least one matching artifact, so a non-zero count here means ROOT "
        "was resolved before the patch and these tests are measuring the wrong directory")


def test_the_disclosure_surfaces_CONCENTRATION_not_only_the_verdict(tmp_path, monkeypatch):
    """`on_neither` and `between` are both AMBIGUOUS and are DIFFERENT findings.

    A disclosure showing only the verdict would collapse them, which is the distinction the field was
    added to carry.
    """
    mod = _airtight()
    monkeypatch.setattr(mod, "ROOT", tmp_path)
    (tmp_path / "wiki").mkdir()
    (tmp_path / "wiki" / "regulatory_control_direction_2026-12-06.json").write_text(
        json.dumps(_verdict_record()), encoding="utf-8")

    m = mod.panel_direction_disclosure(_bar_dict())["members"]["locus_label_shuffled"]
    assert m["concentration"] == "on_forbidden"
