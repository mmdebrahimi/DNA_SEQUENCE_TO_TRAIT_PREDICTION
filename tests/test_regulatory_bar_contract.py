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

#: The count this pin is written against. Growing the panel should be a deliberate act that
#: updates this number, not something that silently widens a loop and leaves the new member
#: unchecked.
EXPECTED_PANEL_SIZE = 5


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
    assert len(panel) == EXPECTED_PANEL_SIZE, (
        "panel_order now declares {} members ({}) but this pin is written against {}. Changing "
        "the declared panel is an acceptance-bar change: update EXPECTED_PANEL_SIZE deliberately, "
        "having confirmed panel_is_complete requires the new member."
        .format(len(panel), panel, EXPECTED_PANEL_SIZE)
    )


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
