"""Shared pytest fixtures."""
import os
from pathlib import Path

import pytest


@pytest.fixture
def fixtures_dir() -> Path:
    """Path to tests/fixtures/. Populated by Step 15 (smoke pipeline + fixtures)."""
    return Path(__file__).parent / "fixtures"


@pytest.fixture
def project_root() -> Path:
    """Path to the project root."""
    return Path(__file__).parent.parent


@pytest.fixture(autouse=True)
def _clear_trust_surface_card_cache():
    """Clear `trust_surface._load`'s memo around EVERY test.

    WHY (a real order-dependent failure, root-caused 2026-09-26)
    -----------------------------------------------------------
    `trust_surface._load` is `@lru_cache(maxsize=None)`. Several tests monkeypatch `_card_path` (or
    `_PKG_CARDS`/`_WIKI`) so that most card names resolve to a file that does not exist, which makes
    `_load` return None -- AND MEMOIZE THAT None. `monkeypatch` faithfully restores the patched attribute
    at teardown, but it cannot un-memoize a value computed while the patch was live. The poisoned entry
    therefore outlives the test that created it.

    The visible symptom was `test_trust_surface_guard.py::test_bacterial_match_unchanged_and_carries_cells`
    passing alone and failing inside a broad `-k` selection: with
    `amr_portal_independent_report_card.json` memoized as None, `lookup_trust` skipped the EBI-portal
    branch and fell through to the NCBI-PD card, returning PROVENANCE_DISJOINT instead of
    INDEPENDENT_MEASURED. Nothing was wrong with the lookup -- the card had been cached away.

    Clearing around every test fixes the CLASS rather than one instance: any current or future test that
    patches a card path is contained, and no test can inherit another's memo. The cost is re-reading a few
    small JSON cards, and correctness beats that. This matters beyond tidiness -- a suite that is red only
    in some selections trains readers to discount red, which is how a genuine new failure gets missed.
    """
    try:
        from dna_decode.data.trust_surface import _load
    except Exception:                      # trust_surface unavailable -> nothing to clear
        yield
        return
    _load.cache_clear()
    yield
    _load.cache_clear()


# ---------------------------------------------------------------------------
# REAL-tokenizer facts, computed in a SUBPROCESS exactly once per session.
#
# Loading the GENERator tokenizer with trust_remote_code=True leaves this host's interpreter in a
# state where pytest's OWN `tmp_path` fixture crashes -- a later os.mkdir dies with
# "Windows fatal exception: access violation" inside _pytest/tmpdir.py. Measured 2026-12-12 and
# ORDER-DEPENDENT: masking-then-corpus crashes, corpus-then-masking passes 51/51. Collection is
# alphabetical, so an in-process load makes the FULL SUITE's result depend on file ordering.
#
# A plain `import torch` does NOT cause it (21/21 pass with torch pre-imported), so the trigger is
# the remote-code tokenizer specifically. Same host instability the project already records as
# "never run the full suite while a torch job holds a model".
#
# The probe is NOT a stub: it loads the REAL cached DNAKmerTokenizer and really drives
# `encode_conditioned`. Only the PROCESS boundary moved.
# ---------------------------------------------------------------------------
TOKENIZER_PROBE = Path(__file__).resolve().parent / "support" / "tokenizer_probe.py"


@pytest.fixture(scope="session")
def tok_facts():
    """Real-tokenizer measurements as a dict, or SKIP naming the snapshot path it looked for."""
    import json
    import subprocess
    import sys

    env = dict(os.environ)
    env.setdefault("HF_HOME", "D:/hf_cache")
    proc = subprocess.run([sys.executable, str(TOKENIZER_PROBE)], capture_output=True, text=True,
                          encoding="utf-8", errors="replace", env=env, timeout=600)
    line = (proc.stdout or "").strip().splitlines()
    if not line:
        pytest.fail(f"tokenizer probe produced no output (exit {proc.returncode}):\n"
                    f"{(proc.stderr or '')[-2000:]}")
    data = json.loads(line[-1])
    if not data.get("available"):
        pytest.skip(f"GENERator tokenizer snapshot absent at {data.get('snapshot')}")
    return data
