"""A live constraint whose lifter is a REMOTE host must not carry a LOCAL-scoped expiry test.

Measured 2026-12-29: `glm-fragment-rung-kmer6-full-size-ram-bound` was registered with
`test-exit-0` asking whether THIS machine had >24 GB of RAM available, while its own
`blocked` text named server1 as the host with the memory. This laptop's measured TOTAL is
15.86 GB, so the bar was unreachable here BY CONSTRUCTION, not merely unmet -- the test
could never fire. It had reported `needs-runner` since 2026-11-25, which reads as "a runner
could settle this" when no runner on this host ever could.

That is the R9 failure mode in its sharpest form: the resource that would lift the cut lives
somewhere the test cannot see (there, the compute that arrived was CLOUD rather than a new
local card). `ConstraintRegister.register` is idempotent-as-NO-OP -- verified in a sandbox --
so an expiry test cannot be corrected through the sanctioned API, which is why this guard
matters: a wrong test, once registered, stays wrong unless someone edits the data.
"""
import json
import pathlib
import re

REGISTER = pathlib.Path("soraya_runs/constraint-expiry.json")

# Expiry shapes that can ONLY ever read the machine the checker runs on.
_LOCAL_PROBE = re.compile(r"virtual_memory|psutil|visible_vram|cuda\.mem_get_info", re.I)
_REMOTE_HOST = re.compile(r"\b(server1|server2|kaggle|colab)\b", re.I)


def _live_constraints():
    if not REGISTER.exists():
        return []
    raw = json.loads(REGISTER.read_text(encoding="utf-8"))["constraints"]
    items = list(raw.values()) if isinstance(raw, dict) else raw
    return [c for c in items if not c.get("resolved")]


def _is_local_scoped(c) -> bool:
    kind, arg = c.get("expiry_kind"), str(c.get("expiry_arg") or "")
    if kind == "gpu-vram-gte":
        return True                      # reads the local device by definition
    return kind == "test-exit-0" and bool(_LOCAL_PROBE.search(arg))


def _names_remote_host(c) -> bool:
    return bool(_REMOTE_HOST.search(f"{c.get('blocked','')} {c.get('rationale','')}"))


def test_no_live_constraint_pairs_a_remote_lifter_with_a_local_only_expiry_test():
    offenders = [c["cid"] for c in _live_constraints()
                 if _is_local_scoped(c) and _names_remote_host(c)]
    assert not offenders, (
        "These UNRESOLVED constraints name a remote host as the lifter but their expiry test "
        f"can only read the LOCAL machine, so it can never fire: {offenders}. Either point the "
        "test at the resource it actually depends on, or make it `manual` and name the host a "
        "person must check -- `needs-human` is honest, `needs-runner` is not."
    )


def test_the_guard_is_not_vacuous_there_are_live_constraints_to_check():
    """A pass over an empty set would be meaningless."""
    assert len(_live_constraints()) >= 1


def test_the_detector_recognises_the_shape_it_was_built_for():
    """Non-vacuity on the predicate itself, independent of the live register."""
    bad = {"cid": "x", "resolved": False, "expiry_kind": "test-exit-0",
           "expiry_arg": 'python -c "import psutil,sys; sys.exit(0 if psutil.virtual_memory().available > 24*1024**3 else 1)"',
           "blocked": "needs more RAM than this host has; server1 has 47.9 GB", "rationale": ""}
    assert _is_local_scoped(bad) and _names_remote_host(bad)
    fixed = dict(bad, expiry_kind="manual", expiry_arg="CHECK SERVER1, NOT THIS HOST. ...")
    assert not _is_local_scoped(fixed), "the manual form must clear the flag"
    local_only = dict(bad, blocked="needs a local GPU", rationale="")
    assert not _names_remote_host(local_only), "a purely local constraint is not an offender"
