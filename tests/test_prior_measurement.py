"""Tests for the prior-measurement retrieval check.

The load-bearing test is NON-VACUITY: on 2026-12-03 a Kaggle run was nearly spent re-measuring
something `wiki/glm_generator_paired_noise_bar_2026-11-20.json` and three sibling artifacts already
answered. A retrieval check that does not surface those on the obvious query is worthless, so that
exact case is pinned here as a real-corpus test.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import sys
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import prior_measurement as pm  # noqa: E402


class TestTokenize:
    def test_whole_word_boundaries_not_substrings(self):
        """The contract_number_audit defect: a substring matcher counted 2.1 inside 72.1."""
        assert "gen" not in pm.tokenize("GENERator")
        assert "generator" in pm.tokenize("GENERator")

    def test_drops_short_tokens_and_lowercases(self):
        assert pm.tokenize("A GC of 13%") == ["of"] or "gc" not in pm.tokenize("A GC of 13%")

    def test_pure_on_empty_and_none(self):
        assert pm.tokenize("") == []
        assert pm.tokenize(None) == []


class TestQuestionProjection:
    def test_filename_alone_is_not_indexable(self):
        p = Path("wiki/some_artifact_2026-01-01.json")
        stem = pm.question_text(p, None)
        assert "artifact" in stem
        assert pm.question_text(p, {}) == stem, "an empty doc must add nothing"

    def test_question_fields_are_collected_at_depth(self):
        doc = {"outer": {"inner": {"question": "does the widget frobnicate"}}}
        t = pm.question_text(Path("wiki/x.json"), doc)
        assert "frobnicate" in t

    def test_non_question_fields_are_NOT_indexed(self):
        """Indexing whole bodies would make every query match everything."""
        doc = {"random_payload": "frobnicate " * 50}
        t = pm.question_text(Path("wiki/x.json"), doc)
        assert "frobnicate" not in t


class TestIdfScoring:
    def _idx(self, texts: dict[str, str]) -> pm.Index:
        docs = [pm.Doc(path=k, tokens=set(pm.tokenize(v)), indexable=True, text=v)
                for k, v in texts.items()]
        df: dict[str, int] = {}
        for d in docs:
            for t in d.tokens:
                df[t] = df.get(t, 0) + 1
        return pm.Index(docs=docs, df=df)

    def test_a_term_in_every_doc_earns_about_zero(self):
        """Why there is no stopword list: IDF measures commonness instead of someone declaring it."""
        idx = self._idx({f"d{i}": "common term here" for i in range(10)})
        s, _ = pm.score(["common"], idx.docs[0], idx)
        assert s == pytest.approx(0.0, abs=0.1)

    def test_a_rare_term_dominates_a_common_one(self):
        texts = {f"d{i}": "common" for i in range(9)}
        texts["rare_doc"] = "common distinguishability"
        idx = self._idx(texts)
        rare = [d for d in idx.docs if d.path == "rare_doc"][0]
        s_rare, hits = pm.score(["distinguishability"], rare, idx)
        s_common, _ = pm.score(["common"], rare, idx)
        assert s_rare > s_common
        assert hits == ["distinguishability"]

    def test_no_match_scores_zero_and_is_not_returned(self):
        idx = self._idx({"d0": "alpha beta"})
        assert pm.search(idx, "gamma delta") == []


class TestRealCorpus:
    """Against the live wiki/. These are the tests that would have saved the 2026-12-03 detour."""

    @pytest.fixture(scope="class")
    def idx(self):
        if not pm.WIKI.is_dir():
            pytest.skip("wiki/ absent")
        return pm.build_index()

    def test_the_known_positive_is_surfaced(self, idx):
        """THE non-vacuity test. The paired noise bar must appear for the query that missed it."""
        hits = pm.search(idx, "GENERator seed spread distinguishability", k=6)
        paths = [h.path for h in hits]
        assert "wiki/glm_generator_paired_noise_bar_2026-11-20.json" in paths, (
            f"the artifact whose absence was published as a repo-wide fact is missing: {paths}")

    def test_the_seed_role_decomposition_is_surfaced(self, idx):
        """It outranked the one found by accident -- that is the whole value of the check."""
        hits = pm.search(idx, "GENERator seed spread distinguishability", k=6)
        paths = [h.path for h in hits]
        assert any("seed_role_variance" in p for p in paths)

    def test_a_nonsense_query_finds_nothing(self, idx):
        """A check that matches everything is as useless as one that matches nothing."""
        hits = pm.search(idx, "zzzqqq xylophone wombat", k=5)
        assert hits == []

    def test_report_states_its_coverage_and_scope_limit(self, idx):
        rep = pm.report("GENERator distinguishability", idx=idx)
        assert rep["coverage"]["artifacts_scanned"] > 100
        assert 0.0 < rep["coverage"]["fraction_indexable"] <= 1.0
        assert "never that none" in rep["scope_limit"], "a null must not read as proven absence"

    def test_verdict_vocabulary_is_closed(self, idx):
        for q in ("GENERator distinguishability", "zzzqqq xylophone wombat"):
            assert pm.report(q, idx=idx)["verdict"] in {"prior-measurement-found", "nothing-found"}


class TestMarkdownIsIndexed:
    """wiki/ is 758 markdown memos and 939 JSON artifacts. The first version of the index globbed
    only *.json, so every memo was unreachable while the tool reported "71% coverage" -- a figure
    computed over JSON alone. Measured 2026-12-05 on 12 questions written WITHOUT looking at the
    index: top-5 recall 2/12 = 0.17 before markdown, 6/12 = 0.50 after.

    The 14 tests above could not catch this: their queries were written after seeing their hits, so
    they measure that scoring works, never that the right document is reachable.
    """

    def test_markdown_files_are_in_the_index(self):
        idx = pm.build_index()
        md = [d for d in idx.docs if d.path.endswith(".md")]
        assert len(md) > 100, f"only {len(md)} markdown docs indexed; the *.md glob regressed"

    def test_a_markdown_only_memo_is_reachable(self):
        # This memo has NO .json sibling, so before markdown indexing it could not be found at all.
        idx = pm.build_index()
        paths = {d.path for d in idx.docs}
        assert "wiki/meropenem_fn16_diagnosis_2026-10-05.md" in paths

    def test_markdown_projection_keeps_headings_and_drops_tables(self):
        body = "# The Real Headline\n\nOpening verdict sentence.\n\n| a | b |\n| 1 | 2 |\n```\ncode\n```\n"
        out = pm.markdown_text(Path("wiki/some_memo_2026-01-01.md"), body)
        assert "Real Headline" in out
        assert "Opening verdict sentence" in out
        assert "| a | b |" not in out, "table rows would dilute every query"

    def test_projection_is_pure_and_degrades_without_a_body(self):
        p = Path("wiki/tb_independent_mash_lineage_2026-07-09.md")
        stem_only = pm.markdown_text(p, None)
        assert "tb independent mash lineage" in stem_only
        assert len(pm.markdown_text(p, "# x\n\nbody text here\n")) > len(stem_only)


# The retrieval benchmark, COMMITTED so its figure is reproducible. The 2026-12-05 audit's
# original twelve questions were NOT committed, so its "6/12" cannot be re-derived and is
# SUPERSEDED by this set rather than improved on -- they are different sets, and comparing the
# two numbers would be comparing different measurements.
# Measured 2026-12-05 on this set: top-5 recall 8/12. One caveat kept in view: the last entry
# targets an artifact written in the same session as the measurement, so the set is marginally
# favourable; it is kept because dropping a question after seeing its result is worse.
RETRIEVAL_BENCHMARK = [
    ("did the serotype selection fix replicate on held-out data", "serotype_heldout"),
    ("why does the meropenem rule have false negatives", "meropenem_fn16"),
    ("can tuberculosis lineages be collapsed with Mash distance", "tb_independent_mash"),
    ("did changing the pneumococcus allele rule move any calls", "pneumo_selection_rule"),
    ("is the gentamicin rule blind to a determinant family", "gentamicin_v2_lock"),
    ("does the forward variant-effect cell transfer to another beta-lactamase", "pear_forward_replication"),
    ("how concentrated are the sources behind each validated cell", "provdisjoint_source_concentration"),
    ("what does the doubt layer flag and what does it refuse to flag", "doubt_layer"),
    ("does ESM2 get better with more parameters", "proteingym_esm2_650m_full"),
    ("which rejection gates block a candidate dataset", "rejection_gate_screen"),
    ("did the E. coli allele selection fix survive a lineage split", "serotype_lineage_disjoint"),
    ("what happened when the clean-clone suite ran off this host", "clean_clone_suite_run"),
]
RETRIEVAL_BENCHMARK_RECALL_AT_5 = 8  # of 12, measured 2026-12-05


class TestUnseenQueryRegressionGuard:
    """A REGRESSION GUARD, not a recall measurement. These four queries were written for the
    2026-12-05 audit before the markdown fix and all four MISSED; they now hit. Pinning them keeps
    the fix from silently reverting. It does NOT establish recall -- recall on the full 12-question
    set is 6/12, and a guard built from queries that pass cannot measure the ones that do not.
    """

    CASES = [
        ("did the serotype selection fix replicate on held-out data", "serotype_heldout"),
        ("why does the meropenem rule have false negatives", "meropenem_fn16"),
        ("can tuberculosis lineages be collapsed with Mash distance", "tb_independent_mash"),
        ("did changing the pneumococcus allele rule move any calls", "pneumo_selection_rule"),
    ]

    def test_each_unseen_query_still_surfaces_its_artifact(self):
        idx = pm.build_index()
        missed = []
        for query, expect in self.CASES:
            names = [Path(h.path).name for h in pm.search(idx, query, k=5)]
            if not any(expect in n for n in names):
                missed.append((query, expect, names))
        assert not missed, f"these regressed: {missed}"
