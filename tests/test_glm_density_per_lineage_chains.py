"""Tests for Check 3 (per-lineage chains) -- the discriminating test for the mixture mechanism.

Every test here is PURE: no torch, no genome reads, no model. That is deliberate and not merely
convenient -- the scoring path holds a model, this repo's standing rule is that the suite must not run
while a torch job does, and a test file that needs the model could not be run alongside its own
measurement.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import glm_density_per_lineage_chains as m  # noqa: E402


class TestFrozenReadingIsReadNotRestated:
    def test_the_branches_come_from_the_frozen_file(self):
        """The script must READ its grading branches, so its wording cannot drift from the rule."""
        fr = m.frozen_reading()
        assert set(fr) == {"MIXTURE_EFFECT_STANDS", "MIXTURE_EFFECT_FAILS"}

    def test_the_frozen_file_still_declares_it_was_frozen_first(self):
        rr = json.loads(m.READING_RULE.read_text(encoding="utf-8"))
        assert "FROZEN BEFORE ANY VALUE WAS READ" in rr["status"]


class TestGradeMapsIntervalsOntoTheFrozenBranches:
    def test_ci_excluding_zero_from_above_is_FAILS(self):
        v, why = m.grade(0.0120, 0.0300, 0.0210)
        assert v == "MIXTURE_EFFECT_FAILS"
        assert "excludes zero from ABOVE" in why

    def test_ci_excluding_zero_from_below_is_STANDS_and_says_the_model_loses(self):
        v, why = m.grade(-0.0300, -0.0120, -0.0210)
        assert v == "MIXTURE_EFFECT_STANDS"
        assert "LOSES" in why

    def test_ci_straddling_zero_is_STANDS_but_NOT_called_a_measured_negative(self):
        """The frozen branch is 'near zero OR negative', so a straddling CI belongs to STANDS.

        The reading must say so explicitly: reporting a null result as a measured negative is the
        over-claim this project refused when it declined to quote +0.0122 on a CI including zero.
        """
        v, why = m.grade(-0.0203, 0.0009, -0.0096)
        assert v == "MIXTURE_EFFECT_STANDS"
        assert "INCLUDES zero" in why
        assert "NOT as a measured negative" in why

    def test_the_three_branches_are_distinguishable(self):
        """Non-vacuity: a grader returning one verdict for every input would pass the cases above."""
        verdicts = {m.grade(0.01, 0.03, 0.02)[0], m.grade(-0.03, -0.01, -0.02)[0]}
        readings = {m.grade(-0.03, -0.01, -0.02)[1], m.grade(-0.02, 0.001, -0.009)[1]}
        assert len(verdicts) == 2, "positive and negative CIs must not grade the same"
        assert len(readings) == 2, "a negative CI and a straddling CI must not read the same"


class TestBootstrapIsDeterministic:
    def test_same_seed_same_interval(self):
        d = [0.01 * ((i % 7) - 3) for i in range(60)]
        assert m.bootstrap_ci(d, boot=200, seed=0) == m.bootstrap_ci(d, boot=200, seed=0)

    def test_the_interval_brackets_the_mean_of_a_tight_sample(self):
        import statistics
        d = [0.05] * 40 + [0.04] * 40
        lo, hi = m.bootstrap_ci(d, boot=400, seed=0)
        assert lo <= statistics.fmean(d) <= hi


class TestCountsAreVerifiedNotAssumed:
    def test_the_manifest_carries_eighteen_entries_with_species_and_counts(self):
        es = m.lineage_entries()
        assert len(es) == 18
        for e in es:
            assert e["species"] and e["accession"]
            assert isinstance(e["n_windows_kept"], int)

    def test_min_fit_windows_matches_the_existing_strong_null_refusal(self):
        """Mirrors the reconcile script's own `< 500` refusal rather than inventing a new threshold."""
        assert m.MIN_FIT_WINDOWS == 500

    def test_order_and_split_match_the_committed_run(self):
        """A different order or split would measure a different quantity than the committed cell."""
        assert m.ORDER == 3
        assert m.EVAL_FRACTION == 0.02
        assert m.SPLIT_SEED == 0
        assert m.SEED == 0


class TestTheCommittedArtifactIsSelfConsistent:
    ART = ROOT / "wiki" / "glm_density_per_lineage_chains_2026-12-05.json"

    def _art(self):
        if not self.ART.exists():
            pytest.skip("the measurement artifact is not present on this host")
        return json.loads(self.ART.read_text(encoding="utf-8"))

    def test_the_artifact_parses_and_names_its_frozen_rule(self):
        d = self._art()
        assert d["reading_rule_frozen_before_any_value_was_read"] is True
        assert "mixture_claim_reading_rule" in d["reading_rule"]

    def test_its_verdict_is_what_grade_returns_for_its_own_interval(self):
        """The recorded verdict must be re-derivable from the recorded interval.

        A verdict written by hand beside a number it does not follow from is the defect this check
        exists to catch -- it cannot be caught by reading either field alone.
        """
        d = self._art()
        p = d["primary_cell"]
        lo, hi = p["paired_ci95"]
        assert m.grade(lo, hi, p["paired_delta_nats"])[0] == d["verdict"]

    def test_the_pooled_anchor_reproduced_or_the_run_refused(self):
        d = self._art()
        if d["verdict"].startswith("REFUSED"):
            return
        assert d["anchor"]["ok"] is True
        assert d["anchor"]["status"] == "REPRODUCED"

    def test_the_primary_null_is_the_own_lineage_chain_not_the_pooled_one(self):
        """Grading against the pooled chain would restate the result it is meant to control for."""
        d = self._art()
        assert d["primary_cell"]["null"] == "markov_own_lineage"

    def test_excluded_windows_are_reported_per_reason(self):
        d = self._art()
        assert set(d["excluded_windows"]) == {"untagged", "ambiguous", "lineage_excluded"}

    def test_the_size_asymmetry_confound_is_stated_with_its_direction(self):
        """An own-lineage chain is fit on ~1/18 the data, which biases toward FAILS.

        Stating the direction is what makes the limit usable: it says a STANDS verdict is conservative
        and a FAILS verdict would NOT be safe from it.
        """
        d = self._art()
        joined = " ".join(d["honest_limits"])
        assert "1/18" in joined
        assert "MIXTURE_EFFECT_FAILS" in joined
