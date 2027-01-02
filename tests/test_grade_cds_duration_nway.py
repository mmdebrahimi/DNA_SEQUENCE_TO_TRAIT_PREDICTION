"""Guards for `scripts/grade_cds_duration_nway.py` -- the n != 5 duration/base grader.

Two defects are pinned here, both found 2026-12-19 while preparing to grade a base-vs-l3 contrast
with the same script that had only ever graded l3-vs-l1.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_GRADER = _ROOT / "scripts" / "grade_cds_duration_nway.py"


def _grader():
    spec = importlib.util.spec_from_file_location("_dur_grader", _GRADER)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_signed_rank_passes_method_exact_rather_than_trusting_scipys_auto_switch():
    """scipy's `auto` silently becomes the NORMAL APPROXIMATION above n=50.

    Measured on scipy 1.17.1: auto and exact agree at n=23/45/46/50 and diverge at n=51 and n=68.
    This grader is generic over --minuend/--subtrahend and any seed count, and the amended standard
    names an EXACT test -- so leaving the choice to scipy means a large pooled run would quietly
    change which test ran while the output field still read `signed_rank_p_one_sided`.
    """
    stats = pytest.importorskip("scipy.stats")
    src = _GRADER.read_text(encoding="utf-8")
    assert 'method="exact"' in src, (
        "signed_rank_p must pass method='exact'; scipy's auto switches to the normal approximation "
        "above n=50 and the field name would not change"
    )

    # Non-vacuity: the switch is REAL on this scipy, so the pin is guarding something.
    import numpy as np
    d = list(np.random.default_rng(7).normal(4.5, 4.48, 51))
    auto = stats.wilcoxon(d, alternative="greater", zero_method="wilcox").pvalue
    exact = stats.wilcoxon(d, alternative="greater", zero_method="wilcox", method="exact").pvalue
    assert abs(auto - exact) > 1e-12, (
        "auto and exact agree at n=51 on this scipy, so this guard is dormant -- re-measure before "
        "trusting it (it was a 30x difference on scipy 1.17.1)"
    )
    # And the function itself returns the exact value.
    assert _grader().signed_rank_p(d) == pytest.approx(exact, rel=1e-12)


def test_the_direction_and_scope_prose_is_derived_from_the_arm_labels_not_hardcoded():
    """These two strings were hardcoded to l3-vs-l1 ("longer training is BETTER").

    The script already accepted --minuend/--subtrahend, so a base-vs-l3 invocation would have
    shipped a confident sentence about training DURATION for a contrast with no duration axis, and
    would have repeated the duration run's "says nothing about whether either beats NO training"
    caveat about the very contrast that DOES answer it. The standard is sign-blind, so this prose
    is the only thing that says which way the result points -- it has to name the real arms.
    """
    m = _grader()

    # The duration pair must not claim to settle the untrained question.
    dur = m._scope("l3_88287", "l1_6792")
    assert "NEITHER is the untrained arm" in dur and "l3_88287" in dur and "l1_6792" in dur

    # The base pair must say the opposite, and must name the trained arm it is scoped to.
    base = m._scope("base", "l3_88287")
    assert "DOES speak to whether training beats no training" in base
    assert "l3_88287" in base, "the scope must name which checkpoint base was compared against"
    assert "l1_6792" not in base, "the base scope must not mention an arm that is not in the contrast"

    # Direction follows the sign for whichever pair, and never asserts "longer training".
    assert m._direction("base", "l3_88287", +2.0).startswith("base is BETTER")
    assert m._direction("base", "l3_88287", -2.0).startswith("l3_88287 is BETTER")
    assert m._direction("base", "l3_88287", 0) == "exactly zero"
    for mean in (+2.0, -2.0):
        assert "longer training" not in m._direction("base", "l3_88287", mean), (
            "the hardcoded duration wording must not reappear on a pair with no duration axis"
        )


def _equiv_grid(arm_a: str, arm_b: str, diffs, null=0.9977, ceiling=0.6226):
    """A grid whose arm_a-minus-arm_b percent-closed differences are exactly `diffs`.

    Shared null/ceiling per seed is the real geometry (both are bit-identical functions of corpus,
    natural_set and seed), so the difference is a pure model term scaled by the shared denominator.
    """
    denom = null - ceiling
    base_model = 0.95
    grid = {}
    for k, d in enumerate(diffs):
        seed = 101 + k
        other = base_model + d * denom / 100.0
        for arm, model in ((arm_a, base_model), (arm_b, other)):
            grid["%s|cds|%d" % (arm, seed)] = {
                "codon": {"null": null, "ceiling": ceiling, "model": model}}
    return grid, [101 + k for k in range(len(diffs))]


def test_the_equivalence_verdict_names_training_not_duration_on_a_base_pair():
    """THIRD instance of the hardcoded-duration-narrative defect, found by review 2026-12-19.

    DIRECTION and the scope sentence were derived from the arms earlier the same day; the
    equivalence VERDICT stayed hardcoded to "DURATION", so a base pair landing inside the bound
    returned DURATION_BUYS_NOTHING for a contrast with no duration axis. Not a remote branch --
    equivalence is arguably the LIKELIEST outcome for base-vs-l3, because the open question IS
    whether the trained arm is distinguishable from the untrained one.

    This asserts the VERDICT FIELD from `contrast()`, not the helper, so reverting the call site
    fails it. An earlier version of this test called `_equiv_label` directly and passed with the
    call site reverted -- vacuous, and caught by running exactly that revert.
    """
    g = _grader()
    # Straddle zero so the t-test does NOT clear; stay far inside +/-3.00 so equivalence DOES hold.
    diffs = [0.5, -0.4, 0.3, -0.6, 0.2, -0.1, 0.4, -0.3]

    grid, seeds = _equiv_grid("base", "l3_88287", diffs)
    out = g.contrast(grid, "base", grid, "l3_88287", seeds)
    assert out["WITHIN_EQUIVALENCE_BOUND"] is True, out["points"]["ci95"]
    assert out["clears_t_in_both_units"] is False, "test fixture must not clear the t-test"
    for field in ("VERDICT_LITERAL_RULE", "VERDICT_AMENDED_RULE"):
        v = out[field]
        assert "BUYS_NOTHING" in v, (field, v)
        assert "TRAINING" in v and "DURATION" not in v, (field, v)

    # The duration pair must KEEP the published string -- a fix that moved it would silently
    # rewrite an already-published verdict.
    dgrid, dseeds = _equiv_grid("l3_88287", "l1_6792", diffs)
    dout = g.contrast(dgrid, "l3_88287", dgrid, "l1_6792", dseeds)
    assert dout["VERDICT_AMENDED_RULE"] == "DURATION_BUYS_NOTHING_within_the_equivalence_bound", \
        dout["VERDICT_AMENDED_RULE"]


def test_a_real_effect_inside_the_bound_is_not_labelled_buys_nothing():
    """AMENDMENT 12 defines REAL_BUT_WITHIN_THE_EQUIVALENCE_BOUND by the two CONFIDENCE INTERVALS
    alone -- "excludes zero in both units AND lies entirely within +/-3.00 points / +/-0.0135 gap" --
    and says in the same entry that "filing it under BUYS_NOTHING denies a measured effect".

    The implementation additionally required the robustness companion, so a contrast whose CI
    excluded zero in BOTH units while signed-rank failed fell through to the bare equivalence branch
    and was labelled BUYS_NOTHING: the exact outcome the bar names as wrong. Found by independent
    review 2026-12-19; this is that review's counterexample, which it derived by arithmetic alone.

    33 differences at -0.001 .. -0.033 and 12 at +1.001 .. +1.012. The positives take ranks 34..45,
    so W+ = 474 against a null centre of n(n+1)/4 = 517.5 and the greater tail fails, while the mean
    sits at +0.25593 with a CI comfortably clear of zero and far inside the bound.
    """
    g = _grader()
    null, ceiling = 0.9977, 0.4977          # denom 0.5 -> gap diff is exactly -0.005 x point diff
    denom = null - ceiling
    diffs = [-0.001 * (k + 1) for k in range(33)] + [1.001 + 0.001 * k for k in range(12)]
    assert len(diffs) == 45

    grid = {}
    for k, d in enumerate(diffs):
        seed = 101 + k
        grid["base|cds|%d" % seed] = {
            "codon": {"null": null, "ceiling": ceiling, "model": 0.95}}
        grid["l3_88287|cds|%d" % seed] = {
            "codon": {"null": null, "ceiling": ceiling, "model": 0.95 + d * denom / 100.0}}
    seeds = [101 + k for k in range(45)]

    out = g.contrast(grid, "base", grid, "l3_88287", seeds)

    # The fixture must actually BE the ambiguous configuration, or the test proves nothing.
    lo, hi = out["points"]["ci95"]
    assert lo > 0 and hi > 0, ("points CI must exclude zero", out["points"]["ci95"])
    glo, ghi = out["gap"]["ci95"]
    assert glo < 0 and ghi < 0, ("gap CI must exclude zero", out["gap"]["ci95"])
    assert out["WITHIN_EQUIVALENCE_BOUND"] is True
    assert out["clears_t_in_both_units"] is True
    assert out["robustness_amended_signed_rank"] is False, "signed-rank must FAIL here"

    for field in ("VERDICT_LITERAL_RULE", "VERDICT_AMENDED_RULE"):
        v = out[field]
        assert v == "REAL_BUT_WITHIN_THE_EQUIVALENCE_BOUND", (field, v)
        assert "BUYS_NOTHING" not in v, (field, v)


# --------------------------------------------------------------------------------------
# 2026-12-20: three more defects, found while making a base-vs-l3 grade actually reachable.
# Every fixture below is SYNTHETIC. No real n=45 base cell value is read or asserted on --
# those cells are ungraded and no reporting spec is frozen, so a test that embedded one
# would be reading the result before the bar that governs it exists.
# --------------------------------------------------------------------------------------

def _cell(model, null=0.9977, ceiling=0.6226):
    one = {"null": null, "ceiling": ceiling,
           "ceiling_values": [0.44, 0.42, 0.53, 0.52, 0.49],
           "uniform": 0.999, "model": model}
    return {"kmer": dict(one), "both": dict(one), "codon": dict(one)}


def _write_grid(path, arm, seeds, model):
    import json
    path.write_text(json.dumps(
        {"record": "synthetic", "grid": {f"{arm}|cds|{s}": _cell(model) for s in seeds}}),
        encoding="utf-8")
    return str(path)


_FRESH_45 = [23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103,
             107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191,
             193, 197, 199, 211, 223, 227, 229, 233, 239, 241]


def test_pooled_block_refuses_a_contrast_it_cannot_express(tmp_path, capsys):
    """The pooled block hardcodes the 'finetuned' arm of each pooled file and subtracts
    pooled_l1 from pooled_l3. It never consults --minuend/--subtrahend, so for any other
    requested contrast it folded a figure computed from two UNRELATED arms into
    SECONDARY_pooled under the requested contrast's heading.

    Measured 2026-12-20 against the pre-fix script at git HEAD: a `base minus l3_88287`
    invocation over a synthetic fresh grid, with two real committed grids supplied as the
    pooled pair, exited 0 and reported SECONDARY_pooled n_seeds=10 points.mean=14.8014344 --
    a number derived from neither requested arm.
    """
    g = _grader()
    fresh = tmp_path / "fresh.json"
    import json
    json_grid = {f"base|cds|{s}": _cell(0.95) for s in _FRESH_45}
    json_grid.update({f"l3_88287|cds|{s}": _cell(0.96) for s in _FRESH_45})
    fresh.write_text(json.dumps({"record": "synthetic", "grid": json_grid}), encoding="utf-8")
    pooled = _write_grid(tmp_path / "pooled.json", "finetuned", [7, 11, 13, 17, 19], 0.9)

    with pytest.raises(SystemExit) as e:
        g.main(["--fresh", str(fresh), "--minuend", "base", "--subtrahend", "l3_88287",
                "--pooled-l1", pooled, "--pooled-l3", pooled])
    msg = str(e.value)
    assert "REFUSE" in msg and "cannot express the requested contrast" in msg


def test_pooled_block_still_runs_for_the_contrast_it_does_express(tmp_path):
    """Outcome-neutrality: the refusal must not fire on the default duration contrast."""
    g = _grader()
    import json
    fresh = tmp_path / "fresh.json"
    grid = {f"l3_88287|cds|{s}": _cell(0.96) for s in _FRESH_45}
    grid.update({f"l1_6792|cds|{s}": _cell(0.95) for s in _FRESH_45})
    grid.update({f"l3_88287|cds|{s}": _cell(0.96) for s in (7, 11, 13, 17, 19)})
    grid.update({f"l1_6792|cds|{s}": _cell(0.95) for s in (7, 11, 13, 17, 19)})
    fresh.write_text(json.dumps({"record": "synthetic", "grid": grid}), encoding="utf-8")
    pooled = _write_grid(tmp_path / "pooled.json", "finetuned", [7, 11, 13, 17, 19], 0.9)
    assert g.main(["--fresh", str(fresh), "--pooled-l1", pooled, "--pooled-l3", pooled]) == 0


def test_subtrahend_may_come_from_its_own_grid(tmp_path):
    """contrast() always took two grids; only main() passed one twice. The two arms of a real
    contrast were produced by different runs and live in different files -- and keeping them
    in SEPARATE files means their keys are never combined, so a same-named cell cannot be
    overwritten invisibly. That is why this is a second-grid argument and not a merge."""
    g = _grader()
    base = _write_grid(tmp_path / "b.json", "base", _FRESH_45, 0.957)
    l3 = _write_grid(tmp_path / "l3.json", "l3_88287", _FRESH_45, 0.962)
    assert g.main(["--fresh", base, "--fresh-subtrahend", l3,
                   "--minuend", "base", "--subtrahend", "l3_88287"]) == 0


def test_seed_coverage_refusal_NAMES_the_missing_seeds(tmp_path):
    """A count is not a diagnosis. l3 covers the published reconcile seed and a base run does
    not, so the refusal must say WHICH seed differs rather than '45 vs 46'."""
    g = _grader()
    base = _write_grid(tmp_path / "b.json", "base", _FRESH_45, 0.957)
    l3 = _write_grid(tmp_path / "l3.json", "l3_88287", _FRESH_45 + [11], 0.962)
    with pytest.raises(SystemExit) as e:
        g.main(["--fresh", base, "--fresh-subtrahend", l3,
                "--minuend", "base", "--subtrahend", "l3_88287"])
    msg = str(e.value)
    assert "Only in l3_88287: [11]" in msg, msg


def test_declared_seed_drop_makes_the_contrast_pairable(tmp_path):
    g = _grader()
    base = _write_grid(tmp_path / "b.json", "base", _FRESH_45, 0.957)
    l3 = _write_grid(tmp_path / "l3.json", "l3_88287", _FRESH_45 + [11], 0.962)
    assert g.main(["--fresh", base, "--fresh-subtrahend", l3,
                   "--minuend", "base", "--subtrahend", "l3_88287",
                   "--drop-seed", "11",
                   "--drop-reason", "published reconcile pin, absent from the base run"]) == 0


def test_dropping_a_seed_without_a_reason_is_refused(tmp_path):
    """A dropped seed with no recorded reason is indistinguishable from a lost one."""
    g = _grader()
    base = _write_grid(tmp_path / "b.json", "base", _FRESH_45, 0.957)
    l3 = _write_grid(tmp_path / "l3.json", "l3_88287", _FRESH_45 + [11], 0.962)
    with pytest.raises(SystemExit):
        g.main(["--fresh", base, "--fresh-subtrahend", l3,
                "--minuend", "base", "--subtrahend", "l3_88287", "--drop-seed", "11"])

def test_stdout_names_the_DIRECTION_so_a_sign_blind_verdict_cannot_be_misread(tmp_path):
    """A clearing verdict says nothing about WHICH ARM won, and stdout used to show only labels.

    The field has been in the --out JSON since 2026-12-19; this pins that a TERMINAL reader sees it
    too. Non-vacuous by construction: the same assertion is made for BOTH signs, so a hardcoded
    sentence favouring either arm fails one of the two halves.
    """
    import subprocess, sys, json as _j
    def grid(seeds, arm, model):
        return {"grid": {"%s|cds|%d" % (arm, s): {m: {"null": 0.90, "ceiling": 0.60,
                "ceiling_values": [0.60] * 5, "uniform": 0.99, "model": model}
                for m in ("kmer", "both", "codon")} for s in seeds}}
    seeds = [11] + [s for s in range(23, 220) if all(s % d for d in range(2, s)) ][:45]
    for base_model, l3_model, winner, loser in ((0.70, 0.78, "base", "l3_88287"),
                                                (0.78, 0.70, "l3_88287", "base")):
        a = tmp_path / ("a_%s.json" % winner)
        b = tmp_path / ("b_%s.json" % winner)
        a.write_text(_j.dumps(grid(seeds, "l3_88287", l3_model)), encoding="utf-8")
        b.write_text(_j.dumps(grid(seeds, "base", base_model)), encoding="utf-8")
        r = subprocess.run([sys.executable, "scripts/grade_cds_duration_nway.py",
                           "--fresh", str(a), "--fresh-subtrahend", str(b),
                           "--minuend", "l3_88287", "--subtrahend", "base"],
                          capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        assert "DIRECTION" in r.stdout, "stdout must name the direction: %r" % r.stdout
        line = [x for x in r.stdout.splitlines() if "DIRECTION" in x][0]
        assert ("%s is BETTER" % winner) in line, line
        assert ("%s is BETTER" % loser) not in line, line
