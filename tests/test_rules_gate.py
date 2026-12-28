"""Tests for the rule gate.

The load-bearing half of this file is the NON-VACUITY set. A gate that cannot be shown to fail
is indistinguishable from no gate, and this repo has measured that exact shape four times in one
day -- guards keyed on a name the scorer had stopped reading, all still green. So every tier-0
check here is handed a tree it MUST reject, and the registry validator is handed rows it MUST
refuse.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from dna_decode.rules.checks import (
    CLAUDE_MD_WORD_CEILING,
    NEXT_MD_WORD_CEILING,
    check_orientation_size,
    TIER0_CHECKS,
    CheckResult,
    check_answered_questions,
    check_artifact_currency,
    check_registry_consistency,
    check_wiki_json_parses,
    memory_coverage,
    run_tier0,
)
from dna_decode.rules.registry import (
    REGISTRY_PATH,
    SCHEMA,
    RegistryError,
    answered_questions,
    load_registry,
)

ROOT = Path(__file__).resolve().parents[1]


def _registry(tmp_path: Path, rules: list[dict], answered: list[dict] | None = None) -> Path:
    p = tmp_path / "rules.json"
    p.write_text(json.dumps({"schema": SCHEMA, "rules": rules,
                             "answered_questions": answered or []}), encoding="utf-8")
    return p


OK_ROW = {"id": "r", "statement": "s", "source": "src", "tier": "0",
          "enforcement": "check:wiki_json_parses"}


# ---------------------------------------------------------------- the registry is the denominator
def test_the_shipped_registry_parses_and_validates():
    rules = load_registry()
    assert rules, "the registry must not be empty -- an empty denominator makes green meaningless"
    assert len({r.id for r in rules}) == len(rules), "rule ids must be unique"


def test_the_registry_ships_inside_the_package_so_an_installed_wheel_can_run_the_gate():
    assert REGISTRY_PATH.exists()
    assert REGISTRY_PATH.is_relative_to(ROOT / "dna_decode"), (
        "the registry must live in the package, not only in a checkout")


@pytest.mark.parametrize(
    "mutation, match",
    [
        ({"enforcement": "none", "tier": "none", "reason": ""}, "requires a reason"),
        ({"enforcement": "banana"}, "enforcement must be"),
        ({"tier": "7"}, "tier must be one of"),
        ({"enforcement": "none", "tier": "0", "reason": "r"}, "must declare tier 'none'"),
        ({"statement": ""}, "missing"),
    ],
)
def test_the_registry_validator_REFUSES_each_malformed_row(tmp_path, mutation, match):
    with pytest.raises(RegistryError, match=match):
        load_registry(_registry(tmp_path, [dict(OK_ROW, **mutation)]))


def test_a_duplicate_rule_id_is_refused(tmp_path):
    with pytest.raises(RegistryError, match="duplicate rule id"):
        load_registry(_registry(tmp_path, [OK_ROW, dict(OK_ROW)]))


def test_an_unparseable_registry_RAISES_rather_than_reporting_ok(tmp_path):
    """A gate that cannot read its own rule list has no basis for a verdict, and reporting ok
    would be the worst available outcome."""
    p = tmp_path / "rules.json"
    p.write_text("{not json", encoding="utf-8")
    with pytest.raises(RegistryError, match="not valid JSON"):
        load_registry(p)


# ------------------------------------------------------------------- vacuity is not a pass
def test_a_check_that_passed_over_an_empty_set_is_VACUOUS_not_PASS():
    assert CheckResult("x", True, 0).vacuous is True
    assert CheckResult("x", True, 0).verdict == "VACUOUS"
    assert CheckResult("x", True, 1).verdict == "PASS"
    assert CheckResult("x", False, 9).verdict == "FAIL"
    assert CheckResult("x", False, 0).vacuous is False, "a FAIL is already loud; vacuity is about a PASS"


# ------------------------------------------------- NON-VACUITY: every check must reject something
def test_artifact_currency_FIRES_on_a_stale_currency_field(tmp_path):
    """The exact defect of 2026-12-06: a 12-06 record beside an `amended` still reading 12-02."""
    (tmp_path / "wiki").mkdir()
    (tmp_path / "wiki" / "bar.json").write_text(json.dumps({
        "amended": "2026-12-02",
        "amendment_record_2026_12_06": {"date": "2026-12-06"},
    }), encoding="utf-8")
    r = check_artifact_currency(tmp_path)
    assert r.ok is False and r.n_examined == 1
    assert "behind its newest record" in r.violations[0]


def test_artifact_currency_PASSES_once_the_currency_field_catches_up(tmp_path):
    (tmp_path / "wiki").mkdir()
    (tmp_path / "wiki" / "bar.json").write_text(json.dumps({
        "amended": "2026-12-06",
        "amendment_record_2026_12_06": {"date": "2026-12-06"},
    }), encoding="utf-8")
    r = check_artifact_currency(tmp_path)
    assert r.ok is True and r.n_examined == 1 and not r.vacuous


def test_answered_questions_FIRES_on_a_surface_that_omits_the_pointer(tmp_path):
    (tmp_path / "wiki").mkdir()
    (tmp_path / "wiki" / "memo.md").write_text("the answer is here", encoding="utf-8")
    (tmp_path / "wiki" / "stale.md").write_text("this question is NOW RIPE", encoding="utf-8")
    reg = _registry(tmp_path, [OK_ROW], [{
        "id": "q", "answered_by": "wiki/memo.md", "pointer": "memo", "markers": ["NOW RIPE"]}])
    r = check_answered_questions(tmp_path, registry=reg)
    assert r.ok is False and "without naming" in r.violations[0]


def test_answered_questions_EXEMPTS_the_answering_artifact_from_pointing_at_itself(tmp_path):
    (tmp_path / "wiki").mkdir()
    (tmp_path / "wiki" / "memo.md").write_text("this was NOW RIPE and is answered", encoding="utf-8")
    reg = _registry(tmp_path, [OK_ROW], [{
        "id": "q", "answered_by": "wiki/memo.md", "pointer": "nowhere", "markers": ["NOW RIPE"]}])
    r = check_answered_questions(tmp_path, registry=reg)
    assert r.ok is True, "the artifact that answers a question must not be asked to cite itself"


def test_answered_questions_requires_the_pointer_ONCE_PER_FILE_not_per_line(tmp_path):
    """A dated entry in an append-only log was correct when written and is NOT rewritten; what a
    reader needs is that the file they are holding names where the answer landed."""
    (tmp_path / "wiki").mkdir()
    (tmp_path / "wiki" / "memo.md").write_text("answer", encoding="utf-8")
    (tmp_path / "wiki" / "log.md").write_text(
        "2026-12-05: it is NOW RIPE\n\n2026-12-06: answered, see wiki/memo.md\n", encoding="utf-8")
    reg = _registry(tmp_path, [OK_ROW], [{
        "id": "q", "answered_by": "wiki/memo.md", "pointer": "memo.md", "markers": ["NOW RIPE"]}])
    assert check_answered_questions(tmp_path, registry=reg).ok is True


def test_wiki_json_parses_FIRES_on_an_unparseable_artifact(tmp_path):
    (tmp_path / "wiki").mkdir()
    (tmp_path / "wiki" / "broken.json").write_text('{"a": "b" "c"}', encoding="utf-8")
    r = check_wiki_json_parses(tmp_path)
    assert r.ok is False and r.n_examined == 1


def test_registry_consistency_resolves_the_TEST_NAME_not_only_the_file(tmp_path):
    """The file half alone was all this validated until 2026-12-27 -- exactly half of what it
    appeared to validate.

    `kaggle-run-ledger-checked-before-every-push` carried TWO node ids packed into one
    161-character string joined by " + test:". The FILE half resolved, so the gate reported the
    row enforced; pytest matched nothing, exited 4 (a USAGE error, not a failing rule), and that
    voided the ENTIRE tier-1 run -- every node id shares one pytest call -- from the commit that
    added it until the day it was found. Two real failures were hiding behind it.
    """
    (tmp_path / "tests").mkdir()
    (tmp_path / "tests" / "t_real.py").write_text(
        "def test_real():\n    pass\n\n\nclass TestBox:\n    def test_inner(self):\n        pass\n",
        encoding="utf-8")

    def _ok(node: str) -> bool:
        reg = _registry(tmp_path, [dict(OK_ROW, tier="1", enforcement="test:" + node)])
        return check_registry_consistency(tmp_path, registry=reg).ok

    # the real historical defect, reproduced as a value rather than read out of git history
    assert _ok("tests/t_real.py::test_real + test:tests/t_real.py::test_inner") is False, (
        "two node ids packed into one enforcement string must fire")
    assert _ok("tests/t_real.py::test_no_such_test") is False, (
        "a name absent from a file that exists must fire")
    # every legitimate shape must stay clean, or the guard would block real rows
    assert _ok("tests/t_real.py") is True, "file-level enforcement is legitimate"
    assert _ok("tests/t_real.py::test_real") is True
    assert _ok("tests/t_real.py::test_real[param-1]") is True, "a parametrized id carries [params]"
    assert _ok("tests/t_real.py::TestBox::test_inner") is True, "Class::method is a valid id"


def test_registry_consistency_FIRES_on_an_enforcement_that_resolves_to_nothing(tmp_path):
    reg = _registry(tmp_path, [dict(OK_ROW, enforcement="check:does_not_exist")])
    assert check_registry_consistency(tmp_path, registry=reg).ok is False
    reg2 = _registry(tmp_path, [dict(OK_ROW, tier="1", enforcement="test:tests/nope.py::t")])
    assert check_registry_consistency(tmp_path, registry=reg2).ok is False


def test_orientation_size_FIRES_on_a_file_over_its_ceiling(tmp_path):
    """Proven in BOTH directions, because a guard only ever seen passing has not been seen working.

    The live instance this encodes: on 2026-12-27 CLAUDE.md stood at 34,408 words against its 34,000
    ceiling while the pre-push gate reported RULES CLEAN six times, because this check was tier 1 and
    tier 1 runs on demand. It was moved to tier 0 that day; this is the test that it fires.
    """
    (tmp_path / "CLAUDE.md").write_text("w " * (CLAUDE_MD_WORD_CEILING + 1), encoding="utf-8")
    over = check_orientation_size(tmp_path)
    assert over.ok is False and over.n_examined == 1
    assert "OVER CEILING" in over.detail and "34,001" in over.detail

    (tmp_path / "CLAUDE.md").write_text("w " * 10, encoding="utf-8")
    (tmp_path / "NEXT.md").write_text("w " * (NEXT_MD_WORD_CEILING + 1), encoding="utf-8")
    assert check_orientation_size(tmp_path).ok is False, "the NEXT.md ceiling must bind too"

    (tmp_path / "NEXT.md").write_text("w " * 10, encoding="utf-8")
    under = check_orientation_size(tmp_path)
    assert under.ok is True and under.n_examined == 2


def test_orientation_size_reports_VACUOUS_when_no_orientation_file_exists(tmp_path):
    """Examining nothing is not a pass. If CLAUDE.md vanished, the gate should say so rather than
    print a clean line, which is the repo's standing vacuity rule applied to this check."""
    r = check_orientation_size(tmp_path)
    assert r.ok is True and r.n_examined == 0 and r.vacuous is True and r.verdict == "VACUOUS"


def test_every_tier0_check_is_exercised_by_a_non_vacuity_test():
    """Guards the guards: a check added without a firing test would otherwise ship unproven."""
    proven = {"frozen_surface", "artifact_currency", "answered_questions",
              "wiki_json_parses", "registry_consistency", "orientation_size"}
    assert set(TIER0_CHECKS) == proven, (
        f"a tier-0 check has no non-vacuity test: {set(TIER0_CHECKS) ^ proven}")


# ------------------------------------------------------------------- ownership + advisory posture
def test_memory_coverage_is_ADVISORY_and_cannot_fail_the_gate(tmp_path):
    """This repo does not own the cross-project memory directory, and a test must not depend on a
    file outside its own project -- so an absent directory degrades, it never fails."""
    r = memory_coverage(tmp_path, memory_dir=tmp_path / "absent")
    assert r.ok is True and "not present" in r.detail


def test_memory_coverage_counts_what_is_there_when_it_resolves(tmp_path):
    md = tmp_path / "memory"; md.mkdir()
    (md / "feedback_a.md").write_text("x", encoding="utf-8")
    (md / "feedback_b.md").write_text("x", encoding="utf-8")
    r = memory_coverage(ROOT, memory_dir=md)
    assert r.ok is True and r.n_examined == 2


# ------------------------------------------------------------- the gate must be green at HEAD
def test_the_gate_is_GREEN_on_this_repo_at_HEAD():
    """A permanently-red gate trains readers to discount red, which is worse than no gate."""
    results = run_tier0(ROOT)
    bad = [f"{r.name}: {r.verdict} {r.violations[:3]}" for r in results if not r.ok or r.vacuous]
    assert not bad, "tier 0 must be clean at HEAD; " + "; ".join(bad)


def test_the_gate_exits_NONZERO_when_a_rule_is_violated(tmp_path):
    """The exit code is the contract -- the thing a hook reads. Proven by running the REAL CLI against
    a tree it must reject.

    The first version of this test asserted `returncode in (0, 1)` and so could not fail: the CLI
    resolves its root from its own location and ignored the fixture entirely, which is why `--root`
    exists. A test that cannot fail is the vacuity this gate is built to catch, one level up.
    """
    (tmp_path / "wiki").mkdir()
    (tmp_path / "wiki" / "broken.json").write_text("{", encoding="utf-8")
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "check_rules.py"),
         "--root", str(tmp_path), "--check", "wiki_json_parses"],
        capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 1, f"expected exit 1 on a violated rule; got {proc.returncode}"
    assert "RULE VIOLATION" in proc.stdout


def test_the_gate_exits_ZERO_on_a_clean_tree(tmp_path):
    """The complement, so the failure above cannot come from a broken invocation."""
    (tmp_path / "wiki").mkdir()
    (tmp_path / "wiki" / "fine.json").write_text('{"a": 1}', encoding="utf-8")
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "check_rules.py"),
         "--root", str(tmp_path), "--check", "wiki_json_parses"],
        capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stdout[-400:]
    assert "RULES CLEAN" in proc.stdout


def test_the_shipped_answered_questions_each_name_an_artifact_that_exists():
    for q in answered_questions():
        assert (ROOT / q["answered_by"]).exists(), (
            f"answered question {q['id']!r} cites a missing artifact {q['answered_by']}")


# ------------------------------------------------------- the two trigger surfaces
def test_the_hook_payload_is_valid_json_and_names_the_event():
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "check_rules.py"), "--hook-json"],
        cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, "the SessionStart hook must never fail a session start"
    payload = json.loads(proc.stdout)
    assert payload["hookSpecificOutput"]["hookEventName"] == "SessionStart"
    assert payload["hookSpecificOutput"]["additionalContext"].startswith("RULE GATE")


def test_the_hook_payload_is_capped_so_it_cannot_crowd_out_the_context_it_protects():
    from dna_decode.rules import checks  # noqa: F401
    import importlib.util
    spec = importlib.util.spec_from_file_location("cr", ROOT / "scripts" / "check_rules.py")
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    assert mod.INJECTION_CAP <= 10_000, (
        "harness hook output is cut at 10k and then written to a file nobody reads; stay under it")


def test_print_settings_WRITES_NOTHING():
    """Arming the hook edits the live settings.json the proposing agent runs under, which is a
    standing do-not. The patch is printed and never applied."""
    settings = ROOT / ".claude" / "settings.json"
    before = settings.read_bytes() if settings.exists() else None
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "check_rules.py"), "--print-settings"],
        cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0
    assert "is NOT applied" in proc.stdout
    after = settings.read_bytes() if settings.exists() else None
    assert before == after, "--print-settings must not touch settings.json"


def test_the_pre_push_hook_is_tracked_executable_and_uses_uv_run_python():
    hook = ROOT / ".githooks" / "pre-push"
    assert hook.exists(), "the gate must have a trigger, or it is a record again"
    body = hook.read_text(encoding="utf-8")
    # Check for an INVOCATION, not for the string: the hook's own comment explains why python3 is
    # avoided, and a bare substring test flags that comment. Measured by this test failing on it.
    code = [l for l in body.splitlines() if not l.lstrip().startswith("#")]
    assert not [l for l in code if "python3" in l], (
        "python3 on this host is a non-functional MS Store stub; the hook must not invoke it")
    assert "uv run python" in body
    assert "SKIP_RULES" in body, "a gate with no escape hatch gets disabled wholesale"


def _load_gate():
    import importlib.util
    spec = importlib.util.spec_from_file_location("cr", ROOT / "scripts" / "check_rules.py")
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


def test_tier1_treats_a_SKIPPED_enforced_node_id_as_a_FAILURE(tmp_path):
    """Skipped is not passed. An enforced rule whose test skipped enforced NOTHING that run, and
    a green gate over it would be the vacuity failure one level up."""
    from dna_decode.rules.registry import Rule
    (tmp_path / "tests").mkdir()
    (tmp_path / "tests" / "test_sk.py").write_text(
        "import pytest\n\n@pytest.mark.skip(reason='proving the guard fires')\ndef test_s():\n"
        "    assert True\n", encoding="utf-8")
    gate = _load_gate()
    rule = Rule(id="r", statement="s", source="t", tier="1",
                enforcement="test:tests/test_sk.py::test_s")
    ok, detail = gate.run_tier1([rule], cwd=tmp_path)
    assert ok is False, f"a skipped enforced node id must fail the gate; got {detail!r}"
    assert "SKIPPED" in detail


def test_tier1_treats_a_SELECTION_THAT_COLLECTS_NOTHING_as_a_FAILURE(tmp_path):
    """pytest exit 5 is 'no tests ran'. A selection that collects nothing must never read green."""
    from dna_decode.rules.registry import Rule
    (tmp_path / "tests").mkdir()
    (tmp_path / "tests" / "test_empty.py").write_text("# no tests here\n", encoding="utf-8")
    gate = _load_gate()
    rule = Rule(id="r", statement="s", source="t", tier="1",
                enforcement="test:tests/test_empty.py")
    ok, detail = gate.run_tier1([rule], cwd=tmp_path)
    assert ok is False and "NOTHING" in detail


def test_tier1_refuses_when_the_registry_selects_no_node_ids():
    gate = _load_gate()
    ok, detail = gate.run_tier1([])
    assert ok is False and "enforcing nothing" in detail


def test_tier1_PASSES_a_real_passing_node_id(tmp_path):
    """The complement: without this, the three failures above could all come from a broken runner."""
    from dna_decode.rules.registry import Rule
    (tmp_path / "tests").mkdir()
    (tmp_path / "tests" / "test_ok.py").write_text("def test_ok():\n    assert True\n",
                                                   encoding="utf-8")
    gate = _load_gate()
    rule = Rule(id="r", statement="s", source="t", tier="1",
                enforcement="test:tests/test_ok.py::test_ok")
    ok, detail = gate.run_tier1([rule], cwd=tmp_path)
    assert ok is True, detail


def test_enabling_the_hook_is_DISCOVERABLE_because_its_config_does_not_travel():
    """The hook file is tracked; `core.hooksPath` is LOCAL git config and is not. So a fresh clone
    has the hook on disk and inert, and the only defence is that enabling it is documented and
    scripted. Without this, the trigger silently does not exist for anyone else."""
    mk = (ROOT / "Makefile").read_text(encoding="utf-8")
    assert "core.hooksPath .githooks" in mk, "there must be a one-command way to enable the hook"
    assert "hooks:" in mk
    claude_md = (ROOT / "CLAUDE.md").read_text(encoding="utf-8")
    assert "make hooks" in claude_md, "the per-clone enable step must be documented where it is read"
