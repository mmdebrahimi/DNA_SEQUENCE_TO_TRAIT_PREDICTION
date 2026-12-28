"""CLAUDE.md is auto-loaded EVERY session and EVERY compaction. Its size is a running cost, not a detail.

WHY THIS EXISTS (measured 2026-09-29). CLAUDE.md grew 41k -> 116k -> 277k chars since June (6.7x) and now
costs **~68,665 tokens on every single session load** -- ~80k once the parent CLAUDE.md and the
cross-project MEMORY.md are counted, which is ~40% of a 200k window gone before any work starts. That is
self-defeating: the document written to PREVENT rework is the main consumer of the window whose exhaustion
CAUSES the rework.

WHAT THIS TEST IS, AND IS NOT. It is a **growth ceiling**, not a diet. It does NOT claim the file has been
shrunk -- it pins today's size as a CEILING so the next addition is a DELIBERATE choice (raise the number,
on the record) instead of silent drift. `scripts/claude_md_weight.py` already reports that 39 bullets /
26,718 words (72% of the file) are PROVABLY stored elsewhere in wiki/, so the diet is available; this
guard just stops the trend while it is pending.

Pinned in WORDS, not tokens: words are deterministic, a token estimate depends on a tokenizer.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
CLAUDE_MD = ROOT / "CLAUDE.md"

# Measured 2026-09-29: 34,758 words after the first proof-of-format compression (was 36,861 / ~68,665 tok).
# LOWERED with that gain -- leaving a ceiling sized for the pre-diet file would silently stop guarding.
# Headroom is deliberately THIN (~2%). A thick allowance is how 41k became 277k.
#
# RAISED 2026-10-08: 35_400 -> 35_460, on the record exactly as this guard's docstring prescribes.
# Cost: a 60-word pointer recording that GLM families G-A and G-C closed as valid negatives, which exists
# to stop a future session re-proposing a conv encoder or re-running self-distillation (the paragraph it
# attaches to says self-distillation is "forbidden until a learned representation lands", and leaving
# that unqualified now reads as an open invitation). Derivations are NOT in CLAUDE.md -- they are in two
# wiki memos the pointer names.
#
# THE SIGNAL WORTH ACTING ON: the file arrived at this edit with **12 words of headroom**, so the ceiling
# is now binding on ordinary findings rather than on drift, and every future addition will face the same
# choice. `scripts/claude_md_weight.py` reports **43 bullets / 24,892 words (70% of the file) PROVABLY
# stored elsewhere in wiki/**, so the diet is available and is a USER AUTHORITY call (NEXT.md fork 5),
# not something to take unilaterally. Prefer compressing a candidate bullet over raising this number
# again.
#
# NOT RAISED 2026-10-12, and the attempt is recorded because the refusal is the useful part. A /documentation
# pass wanted a ~100-word pointer recording the 2026-10-11 `encoder-pyramid` arm (a THIRD GLM encoder arm
# that also failed to separate from GC, with the declared 4-decade arm SUBSTRATE-GATED by arithmetic rather
# than merely unrun). The file had **8 words of headroom**, so the addition needed this number moved. It was
# moved to 35_553, the file then exceeded THAT too, and the second raise is where the mechanism broke: a
# ceiling that moves whenever it binds is not a ceiling. Both the raise and the addition were REVERTED.
# Paying for it by compressing instead is the preferred route above -- but it is explicitly a USER AUTHORITY
# call (NEXT.md item 6, which escalated this exact situation on 2026-10-08: "compressing other sessions'
# bullets is a scope decision, which is why it is still here rather than done"), so an executor cannot take
# it. The pointer's content is NOT lost: it lives in `wiki/glm_pyramid_arm_2026-10-11.md`, in NEXT.md item 8,
# in `project_state/glm-learned-representation-2026-10-07.md`, and in `tests/test_glm_encoder.py`.
#
# NOT RAISED 2026-10-23 either, and this is the FOURTH consecutive decline (2026-10-20, 10-21, 10-23).
# The file arrived at **1 word of headroom**. What was declined is different in kind from the three
# before it: the content is a RESULT, not a process note -- the promcalc decomposition arm closed
# `NO_GAIN` (9 dG components 0.3925 vs the single `max_tx` scalar 0.3968, paired -0.0043, 2/10 seeds)
# **while both beat the GC baseline by ~+0.08, 10/10 seeds, CI excluding zero**. That second clause is
# precisely an anti-over-compression rail of the sort the orientation-error section exists to carry,
# since "thermodynamics doesn't help" is the wrong reading and this repo has paid three months for
# exactly that class of compression once already. It still does not justify moving this number: a
# ceiling that moves whenever it binds is not a ceiling (see the 2026-10-12 entry, where the second
# raise is where the mechanism broke). The pass instead made the only CLAUDE.md edit an executor can
# still make -- a **word-neutral** factual correction, `GENERator-1.2B-prokaryote` ->
# `GENERator-v2-prokaryote-1.2b-base`, reducing three live spellings of one pinned model id to the one
# the code actually loads at five sites. The declined pointer's content is in `CHANGELOG.md`,
# `LESSONS_LEARNED.md` (2026-10-23), `TODOS.md` and `wiki/promcalc_decomposition_arm_2026-10-23.json`.
# LOWERED 2026-12-02: 35_460 -> 34_000, after a legitimate diet -- which is the direction this
# guard's own second test prescribes ("if a legitimate diet lands, LOWER both constants"), not the
# raise the block above declines. The file had SIX words of headroom and was therefore blocking its
# own corrections: a known-stale claim could not be fixed without first editing this number. Four
# COMPLETED-arc bullets moved to `wiki/arcs/` byte-verbatim via the pattern already used for
# `salmserovar_o_axis_arc.md` + `prospective_lock_v1_arc.md`, each replaced by a pointer that carries
# its live rules forward: the serovar wet-lab + threshold arc (1,826w -> 358w), the genome-map v1
# build arc (948 -> 293), the HIV-1 cell arc (1,057 -> 344), the FAITHFUL_TO_TOOL backlog arc
# (582 -> 353). 35,454 -> 32,389 words, 3,065 saved, and `scripts/claude_md_weight.py` had certified
# all four as provably stored elsewhere before anything moved.
# WHY 34_000 AND NOT 32_400: a ceiling with zero headroom makes every correction require a ceiling
# edit, which is friction on fixing WRONG statements -- the exact failure the diet was for. 1,611
# words of room lets the pending corrections land while staying far under the 4,000-word slack bar,
# so the guard keeps guarding. Leaving it at 35_460 would also have passed (slack 3,071), and that is
# precisely what the second test's docstring warns against.
# DELIBERATELY NOT COMPRESSED, both on judgment: the M. tuberculosis cell bullet (1,937w, the single
# largest) carries roughly eight live rules rather than narrative, so a faithful pointer would be
# long and dropping one is a real risk; and the zero-shot-variant-scorer closed negative (1,167w) had
# its headline RE-SCOPED once already because an over-compressed version misled a session for three
# months. Compressing that one again is the recorded hazard itself.
WORD_CEILING = 34_000
MEASURED_AT_WRITE = 32_389


def _weight_module():
    spec = importlib.util.spec_from_file_location("cmw", ROOT / "scripts" / "claude_md_weight.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _words(text: str) -> int:
    return len(text.split())


def test_claude_md_stays_under_the_growth_ceiling():
    """The ceiling converts silent growth into a deliberate edit of THIS number."""
    words = _words(CLAUDE_MD.read_text(encoding="utf-8"))
    assert words <= WORD_CEILING, (
        f"CLAUDE.md is {words:,} words, over the {WORD_CEILING:,} ceiling. This file loads on EVERY "
        f"session and EVERY compaction, so growth is a recurring context cost.\n"
        f"Before raising the ceiling, run `PYTHONIOENCODING=utf-8 uv run python "
        f"scripts/claude_md_weight.py` -- it lists the bullets that are PROVABLY stored elsewhere in "
        f"wiki/ and can be compressed to a pointer instead. Raising this number is a real decision; "
        f"make it on purpose.")


def test_the_ceiling_is_not_vacuously_slack():
    """A ceiling far above the real size cannot detect anything. Pin that the headroom stays thin.

    If a legitimate diet lands, LOWER both constants -- do not leave a ceiling sized for the old file,
    or the guard silently stops guarding.
    """
    words = _words(CLAUDE_MD.read_text(encoding="utf-8"))
    slack = WORD_CEILING - words
    assert slack <= 4_000, (
        f"ceiling has {slack:,} words of slack over the live file ({words:,}). That is too loose to "
        f"detect drift -- lower WORD_CEILING to roughly the current size.")


def test_every_cited_artifact_in_claude_md_actually_resolves():
    """A pointer into wiki/ is the compression mechanism. A pointer that does not resolve is worse than
    the prose it replaced -- it reads as provenance and delivers nothing."""
    mod = _weight_module()
    text = CLAUDE_MD.read_text(encoding="utf-8")
    missing: list[str] = []
    for bullet in mod.bullets(text):
        info = mod.analyse(bullet)
        for cited in info.get("cited", ()) or ():
            if not mod.resolves(cited):
                missing.append(cited)
    assert not missing, f"{len(missing)} cited path(s) in CLAUDE.md do not resolve: {sorted(set(missing))[:8]}"


def test_the_bullets_that_are_the_ONLY_copy_are_identified_and_not_silently_compressible():
    """The safety rail on any future diet: some bullets cite nothing, so CLAUDE.md is the only place that
    knowledge exists. Those must never be compressed to a pointer. This test asserts the weight tool can
    still tell them apart -- if it ever reports zero, the diet has lost its guard rail."""
    mod = _weight_module()
    text = CLAUDE_MD.read_text(encoding="utf-8")
    long_no_store = [
        b for b in mod.bullets(text)
        if (info := mod.analyse(b))["words"] >= mod.LONG_BULLET_WORDS and not info.get("stored")
    ]
    assert long_no_store, (
        "the weight tool reports NO long-uncited bullets. Either the file changed shape or `analyse` "
        "broke; either way a diet driven by it would treat single-copy knowledge as compressible.")


@pytest.mark.parametrize("path", ["NEXT.md"])
def test_the_transient_store_stays_transient(path: str):
    """NEXT.md is documented as transient ('prune it, don't grow it'). It is not auto-loaded, so this is a
    soft bound -- but the same growth mechanism applies, and it is the file most likely to accrete."""
    words = _words((ROOT / path).read_text(encoding="utf-8"))
    assert words <= 9_000, (
        f"{path} is {words:,} words. It is declared transient; prune resolved items rather than growing it.")


def test_the_ceilings_live_in_the_package_and_agree_with_this_test():
    """The tier-0 check owns these numbers; this test enforces them. Drift between the two would mean
    the push-time guard and the suite disagree about what "over" is, so pin equality rather than
    restating the constants in two places and hoping.

    They live in the PACKAGE and not here because the package ships on PyPI and tests/ does not -- a
    check that imported its ceiling from a test file would break in an installed wheel.
    """
    from dna_decode.rules.checks import CLAUDE_MD_WORD_CEILING, NEXT_MD_WORD_CEILING
    assert CLAUDE_MD_WORD_CEILING == WORD_CEILING, (
        f"the tier-0 check enforces {CLAUDE_MD_WORD_CEILING:,} for CLAUDE.md while this test enforces "
        f"{WORD_CEILING:,}. One of them moved; the push-time guard is the one that fires, so reconcile "
        f"deliberately rather than letting the suite and the gate disagree.")
    assert NEXT_MD_WORD_CEILING == 9_000, (
        f"the tier-0 check enforces {NEXT_MD_WORD_CEILING:,} for NEXT.md; this test's assert uses 9,000.")
