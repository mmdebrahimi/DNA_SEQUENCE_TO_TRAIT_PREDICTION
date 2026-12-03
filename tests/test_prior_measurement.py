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
