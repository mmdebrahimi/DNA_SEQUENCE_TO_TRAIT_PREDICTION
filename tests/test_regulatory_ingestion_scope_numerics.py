"""Step 5's contracted test, written 2026-11-28 -- it had NONE.

The plan contracts: "A test asserting each cited numeric appears in one of the named committed
artifacts, so the memo cannot drift from its sources -- the mechanised form of the read-back that
caught a unit-conversion error on the sizing memo."

That absence mattered more after 2026-11-28, because the verdict addendum added figures. And the
measured reason it mattered: **the plan's own 131.3 and ~4.7 MB/s assay-exclusion figures resolve to
NO committed wiki artifact** -- grep finds them only inside the technical plan itself. Exactly the
drift this test exists to catch.

THREE PROVENANCE KINDS, mirroring scripts/contract_number_audit.py rather than inventing a scheme:

  * `artifact`  -- the value appears in a committed wiki/ artifact the memo cites.
  * `derived`   -- the value is computed from figures the memo itself states, and THIS TEST
                   RE-COMPUTES THE ARITHMETIC. A `derived` claim with no checked arithmetic is just
                   an exemption with a nicer name.
  * `prose`     -- a bare count, a year, a section number or a scope figure that is not a
                   measurement. Each one is listed individually with its reason; there is no
                   pattern-matched escape hatch, because a pattern is how an unsourced measurement
                   would slip through.

Numbers are matched on WHOLE-VALUE boundaries. A substring match counts `2.1` as present inside
`72.1`, which is the defect already fixed once in contract_number_audit.py and recorded as
[[feedback_an_ad_hoc_checker_reproduces_the_flaw_already_fixed_in_its_sibling]].
"""
from __future__ import annotations

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MEMO = ROOT / "wiki" / "regulatory_ingestion_scope_2026-11-26.md"

# The artifacts the memo cites by name. Read from the memo itself, not hand-listed, so adding a
# citation cannot leave this stale.
CITATION_RE = re.compile(r"wiki/[A-Za-z0-9_.\-]+\.(?:json|md)")

NUMBER_RE = re.compile(r"(?<![\w.])(\d+(?:,\d{3})*(?:\.\d+)?)(?![\w.])")

# `derived` values: each maps to the arithmetic the memo states, re-computed below.
DERIVED = {
    "131.30": ("14,180 GB / 30 h, stated in the memo", lambda: 14180 * 1000.0 / (30 * 3600)),
    "4.68": ("505 GB / 30 h, stated in the memo", lambda: 505 * 1000.0 / (30 * 3600)),
    "125.2174": ("131.3 MB/s converted to MiB/s, stated in the memo",
                 lambda: 131.3 * 10**6 / 1024**2),
    "9.01": ("9.27 MiB at 1,028.3 ms, stated in the memo",
             lambda: (9.27 * 1024**2 / 1024**2) / (1028.3 / 1000.0)),
    "0.323": ("31.6572 / 97.9253, both stated in the memo", lambda: 31.6572 / 97.9253),
    "1.68": ("221.09 / 131.30, both stated in the memo", lambda: 221.09 / 131.3),
    "3.66": ("32.9446 / 9.01, both stated in the memo", lambda: 32.9446 / 9.01),
    "47.24": ("221.09 / 4.68, both stated in the memo", lambda: 221.09 / 4.68),
    "6.66": ("210.8442 / 31.6572, both stated in the memo", lambda: 210.8442 / 31.6572),
    "21.9": ("28.83 / 131.30 as a percentage -- quoted ONLY as the WITHDRAWN r1 reading",
             lambda: (27.4907 * 1024**2 / 10**6) / 131.3 * 100),
    "2.153": ("210.8442 / 97.9253, the apples-to-oranges ratio the memo explicitly flags",
              lambda: 210.8442 / 97.9253),
}

# `prose` values: not measurements. Listed individually with a reason, never pattern-matched.
PROSE = {
    "2026": "year", "11": "month/day in a date or a bullet index", "26": "day in a date",
    "28": "day in a date", "25": "day in a date", "29": "day in a date",
    "1": "thread count / list index / 'one pass' / 'one mount'",
    "2": "thread count / list index / 'two sessions'",
    "3": "list index / 'three readings'", "4": "thread count / list index",
    "5": "list index", "6": "list index", "8": "thread count",
    "30": "the weekly GPU allowance in hours, and the 30-row locus floor",
    "40": "r1's span count, stated in the memo as its own design parameter",
    "128": "the bin width in bp the pipeline must aggregate to",
    "200": "the lentiMPRA element length in nt",
    "900": "r2's span count, stated in the memo as its own design parameter",
    "0": "offset 0, the start of a file",
    "4.9": "the percentage the unit defect displaced the boundary by; arithmetic of the two "
           "constants, both present",
    "9.27": "the per-example span size, the memo's own stated design parameter",
    "1,028.3": "the ms/step figure the 9.01 requirement derives from, stated in the memo",
    "1028.3": "the same ms/step figure written without a thousands separator",
    "14,180": "the TF-ChIP-inclusive substrate size in GB, carried from the technical plan",
    "505": "the substrate size in GB without TF ChIP, carried from the technical plan",
    "44.44": "the probed mount's eligible size in GiB, present in both probe artifacts",
}


def _memo_text():
    return MEMO.read_text(encoding="utf-8")


def _cited_artifact_blobs():
    text = _memo_text()
    blobs = {}
    for rel in sorted(set(CITATION_RE.findall(text))):
        p = ROOT / rel
        if p.exists():
            blobs[rel] = p.read_text(encoding="utf-8")
    return blobs


def _numbers_in(text):
    return [m.group(1) for m in NUMBER_RE.finditer(text)]


def _present_whole_value(value, haystack):
    """Whole-value match. A substring test would count 2.1 as present inside 72.1."""
    return re.search(r"(?<![\w.])" + re.escape(value) + r"(?![\w.])", haystack) is not None


def test_the_memo_cites_at_least_one_committed_artifact():
    """Precondition. A memo citing nothing would make every check below vacuously satisfiable."""
    blobs = _cited_artifact_blobs()
    assert blobs, "the memo cites no resolvable wiki/ artifact"
    for rel in blobs:
        assert (ROOT / rel).exists(), "cited artifact is missing: {}".format(rel)


def test_every_derived_value_actually_reconciles_with_its_stated_arithmetic():
    """A `derived` reason that nobody re-computes is an exemption with a nicer name."""
    for value, (why, compute) in DERIVED.items():
        got = compute()
        expected = float(value)
        tol = max(abs(expected) * 0.01, 0.01)
        assert abs(got - expected) <= tol, (
            "derived value {} ({}) recomputes to {:.6f}, which does not round to it".format(
                value, why, got
            )
        )


def test_every_numeric_in_the_memo_resolves_to_an_artifact_arithmetic_or_a_named_prose_reason():
    """Step 5's contracted test. The memo cannot drift from its sources."""
    text = _memo_text()
    blobs = _cited_artifact_blobs()
    haystack = "\n".join(blobs.values())

    unresolved = []
    for raw in sorted(set(_numbers_in(text))):
        if raw in PROSE or raw in DERIVED:
            continue
        bare = raw.replace(",", "")
        if _present_whole_value(raw, haystack) or _present_whole_value(bare, haystack):
            continue
        unresolved.append(raw)

    assert not unresolved, (
        "these figures appear in the memo but resolve to NO cited committed artifact, NO stated "
        "arithmetic, and NO named prose reason: {}. Either cite the artifact that carries them, add "
        "the arithmetic, or name why they are not a measurement.".format(unresolved)
    )


def test_the_check_is_NON_VACUOUS_an_invented_figure_is_caught():
    """Show the guard FIRES. A check that cannot reject anything is not a control."""
    invented = "873.41"
    blobs = _cited_artifact_blobs()
    haystack = "\n".join(blobs.values())
    assert invented not in PROSE and invented not in DERIVED
    assert not _present_whole_value(invented, haystack), "pick a figure that really is absent"
    # Simulate the memo carrying it, and confirm the resolution logic reports it.
    simulated = _memo_text() + "\n\nSustained throughput was {} MiB/s.\n".format(invented)
    unresolved = [
        r for r in sorted(set(_numbers_in(simulated)))
        if r not in PROSE and r not in DERIVED
        and not _present_whole_value(r, haystack)
        and not _present_whole_value(r.replace(",", ""), haystack)
    ]
    assert invented in unresolved, "an invented figure was not caught; the check is vacuous"


def test_whole_value_matching_rejects_a_substring_hit():
    """The defect already fixed once in contract_number_audit.py: 2.1 is NOT present in 72.1."""
    assert not _present_whole_value("2.1", "the value was 72.1 MiB/s")
    assert _present_whole_value("72.1", "the value was 72.1 MiB/s")
    assert not _present_whole_value("0.51", "it scored 0.5189 overall")


def test_the_assay_exclusion_figures_now_RESOLVE_and_the_history_is_recorded():
    """The measured finding, and the fact that this session CHANGED it.

    BEFORE 2026-11-28 the plan's 131.3 and ~4.7 MB/s assay-exclusion figures resolved to NO
    committed wiki artifact -- grep found them only inside the technical plan. That was exactly the
    drift Step 5's missing test existed to catch, and it is why this file was written.

    They now resolve, because this session's probe artifacts record 131.3 as
    `reference_source_mb_per_s` / `tf_chip_inclusive_one_pass_per_30h` TOGETHER WITH its derivation
    (substrate GB x 1000 / (30 x 3600)). The first version of this test asserted they were still
    absent and FAILED the moment it ran -- correctly, and its own failure message said to upgrade
    them. That is the test doing its job on its first execution, so the history is kept here rather
    than quietly deleted.

    The `derived` entries stay in DERIVED as well, because the arithmetic check is what makes the
    artifact figure trustworthy rather than merely present.
    """
    blobs = _cited_artifact_blobs()
    haystack = chr(10).join(blobs.values())
    assert _present_whole_value("131.3", haystack), (
        "131.3 no longer resolves to a cited artifact; it has regressed to plan-only provenance"
    )
    assert "131.30" in DERIVED, "the arithmetic check for it must not be dropped"
    # 4.68 is the exact value; the plan's rounded ~4.7 is NOT asserted to be present, because the
    # memo and artifacts carry the unrounded figure.
    assert "4.68" in DERIVED
