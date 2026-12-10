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


class TestTheAnchorRefusalActuallyFires:
    """An anchor whose failure path has never run is not a control.

    This repo has shipped a vacuous guard before -- a restriction that removed nothing, presented as
    active -- so each refusal below is made to reject once rather than merely described.
    """

    GOT = {"paired_delta_nats": 0.0467, "n_windows": 120, "n_windows_model_better": 85}

    def test_it_reproduces_on_an_exact_match(self):
        want = {"paired_delta_nats": 0.0467, "n_windows": 120, "n_windows_diffusion_better": 85}
        a = m.compare_anchor(want, self.GOT, tol=m.ANCHOR_TOL)
        assert a["ok"] is True and a["status"] == "REPRODUCED"
        assert a["delta_diff"] == 0.0

    def test_it_REFUSES_when_the_pooled_delta_drifted(self):
        want = {"paired_delta_nats": 0.0300, "n_windows": 120, "n_windows_diffusion_better": 85}
        a = m.compare_anchor(want, self.GOT, tol=m.ANCHOR_TOL)
        assert a["ok"] is False and a["status"] == "ANCHOR_MISMATCH"

    def test_it_REFUSES_when_the_committed_cell_cannot_be_located(self):
        """Reporting 'could not find the baseline' as a pass is the failure mode here."""
        a = m.compare_anchor(None, self.GOT, tol=m.ANCHOR_TOL)
        assert a["ok"] is False and a["status"] == "COMMITTED_CELL_NOT_LOCATED"
        assert "left_only|markov_pooled" in a["looked_for"]

    def test_a_drift_just_over_tolerance_is_refused_and_just_under_is_not(self):
        """Non-vacuity on the threshold itself: a tolerance that accepts everything is no tolerance."""
        over = {"paired_delta_nats": 0.0467 + 2 * m.ANCHOR_TOL, "n_windows": 120}
        under = {"paired_delta_nats": 0.0467 + m.ANCHOR_TOL / 2, "n_windows": 120}
        assert m.compare_anchor(over, self.GOT, tol=m.ANCHOR_TOL)["ok"] is False
        assert m.compare_anchor(under, self.GOT, tol=m.ANCHOR_TOL)["ok"] is True


class TestTheExclusionRulesActuallyFire:
    CHAINS = {"Escherichia coli": "ECOLI_CHAIN", "Bacillus subtilis": "BSUB_CHAIN"}

    def test_a_tagged_window_of_a_fitted_lineage_is_graded_by_its_own_chain(self):
        ch, reason = m.decide_window("AAA", {"AAA": {"Escherichia coli"}}, self.CHAINS)
        assert ch == "ECOLI_CHAIN" and reason is None

    def test_an_untagged_window_is_EXCLUDED(self):
        ch, reason = m.decide_window("AAA", {}, self.CHAINS)
        assert ch is None and reason == "untagged"

    def test_an_AMBIGUOUS_window_is_excluded_and_never_assigned_to_the_first_tag(self):
        """Picking one of two lineages would invent a tag. Measured: no real window is ambiguous,
        because the 18 lineages partition the corpus -- but a future corpus need not, and silently
        assigning would be unrecoverable."""
        tag = {"AAA": {"Escherichia coli", "Bacillus subtilis"}}
        ch, reason = m.decide_window("AAA", tag, self.CHAINS)
        assert ch is None and reason == "ambiguous"

    def test_a_window_of_an_UNFITTED_lineage_is_excluded_not_graded_by_a_pooled_fallback(self):
        """Falling back to any other chain would silently answer a different question."""
        ch, reason = m.decide_window("AAA", {"AAA": {"Thermotoga maritima"}}, self.CHAINS)
        assert ch is None and reason == "lineage_excluded"

    def test_every_reason_it_can_return_is_a_bucket_the_artifact_reports(self):
        """A new reason must not be able to vanish from the artifact's exclusion accounting."""
        reasons = set()
        for tag, chains in (({}, self.CHAINS),
                            ({"A": {"x", "y"}}, self.CHAINS),
                            ({"A": {"Thermotoga maritima"}}, self.CHAINS)):
            reasons.add(m.decide_window("A", tag, chains)[1])
        assert reasons == {"untagged", "ambiguous", "lineage_excluded"}


class TestCountsReconcileAfterDeduplication:
    ART = ROOT / "wiki" / "glm_density_per_lineage_chains_2026-12-05.json"

    def _art(self):
        if not self.ART.exists():
            pytest.skip("the measurement artifact is not present on this host")
        return json.loads(self.ART.read_text(encoding="utf-8"))

    def test_every_lineage_matches_its_manifest_count_after_dedup(self):
        """The raw rebuilt list and the manifest count are DIFFERENT quantities -- the corpus kept
        each sequence once. Comparing them undeduplicated reports a discrepancy that is an artifact
        of the comparison, which is exactly the false claim this check now pins."""
        d = self._art()
        bad = [sp for sp, r in d["per_lineage_fit"].items() if not r["rebuilt_matches_manifest"]]
        assert bad == [], f"lineages not reconciling after dedup: {bad}"
        assert d["n_lineages_rebuilt_count_differs_from_manifest"] == 0

    def test_the_frozen_rules_3481_is_reproducible_as_the_repeat_including_train_count(self):
        """The rule's '3,481' is the repeat-including TRAIN-SPLIT count, and it reproduces exactly.

        Reading it against the in-corpus (3536) or manifest-kept (3463) count produced a false
        discrepancy against a frozen file. Both counts are asserted here so neither reading can be
        lost: the chain is FIT on the deduplicated 3408 (because the pooled chain is fit on the
        deduplicated corpus and an asymmetric null is not a control), while the rule's own figure
        stays demonstrably reproducible beside it.
        """
        e = self._art()["per_lineage_fit"]["Escherichia coli"]
        assert e["n_in_train_split_repeat_including"] == 3481, "the frozen rule's figure must reproduce"
        assert e["n_in_train_split"] == 3408, "but the chain is fit on the deduplicated set"
        assert e["fit_on"] == "deduplicated"
        assert e["n_within_genome_repeats_dropped"] == 73

    def test_the_count_verification_note_records_both_self_corrections(self):
        d = self._art()
        note = d["count_verification_note"]
        assert "3,481" in note and "TRAIN-SPLIT" in note
        assert "FALSE" in note and "WITHIN-genome" in note

    def test_both_arms_ship_and_the_reading_refuses_to_claim_the_model_is_worse(self):
        d = self._art()
        assert set(d["both_arms"]) == {"left_only", "bidirectional", "reading"}
        assert "NO POSITIVE EFFECT SURVIVES" in d["both_arms"]["reading"]
        assert "'the model is worse' is not supported" in d["both_arms"]["reading"]


class TestTheAnchorRefusesWhenThePositionStreamShifted:
    """One rng stream advanced per window in list order means an exclusion moves later positions.

    The danger is not a loud failure but a QUIET pass: a small shift can sit inside the tolerance
    while the run claims "same windows, same positions, only the null swapped".
    """

    WANT = {"paired_delta_nats": 0.0467, "n_windows": 120, "n_windows_diffusion_better": 85}
    GOT = {"paired_delta_nats": 0.0467, "n_windows": 120, "n_windows_model_better": 85}

    def test_zero_exclusions_still_reproduces(self):
        a = m.compare_anchor(self.WANT, self.GOT, tol=m.ANCHOR_TOL, n_excluded=0)
        assert a["ok"] is True and a["status"] == "REPRODUCED"

    def test_any_exclusion_makes_the_anchor_NOT_APPLICABLE_even_on_an_exact_match(self):
        """The numbers agreeing is exactly the case that would otherwise pass silently."""
        a = m.compare_anchor(self.WANT, self.GOT, tol=m.ANCHOR_TOL, n_excluded=1)
        assert a["ok"] is False
        assert a["status"] == "ANCHOR_NOT_APPLICABLE_POSITION_STREAM_SHIFTED"
        assert a["n_excluded"] == 1

    def test_the_committed_artifact_recorded_zero_exclusions_so_its_anchor_is_genuine(self):
        art = ROOT / "wiki" / "glm_density_per_lineage_chains_2026-12-05.json"
        if not art.exists():
            pytest.skip("artifact absent on this host")
        d = json.loads(art.read_text(encoding="utf-8"))
        assert sum(d["excluded_windows"].values()) == 0
        assert d["anchor"]["status"] == "REPRODUCED"

    def test_the_value_collision_is_recorded_with_both_quantities_named(self):
        art = ROOT / "wiki" / "glm_density_per_lineage_chains_2026-12-05.json"
        if not art.exists():
            pytest.skip("artifact absent on this host")
        c = json.loads(art.read_text(encoding="utf-8"))["a_value_collision_to_not_conflate"]
        assert c["this_runs_in_distribution_own_lineage_delta"] == -0.0097
        assert c["committed_ecoli_heldout_vs_markov_ecoli_delta"] == -0.0097
        assert "NOT the same measurement" in c["they_are_different_quantities"]
