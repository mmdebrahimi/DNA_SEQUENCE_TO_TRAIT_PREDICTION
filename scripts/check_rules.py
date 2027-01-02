"""The rule gate -- run this, do not read about it.

    uv run python scripts/check_rules.py            # tier 0: pure Python, seconds, every run
    uv run python scripts/check_rules.py --tier1    # + the registry's explicit pytest node ids
    uv run python scripts/check_rules.py --list     # the denominator, with enforcement per rule

WHY A GATE AND NOT A MEMO. This repo's rules were already largely code -- 394 distinct
standing-rule-shaped tests across 237 files, measured 2026-12-06. What did not exist was a way
to RUN them as a gate: the obvious selection takes 8 minutes and drags in 767 tests, and the
full suite carries known absent-data failures, so neither can sit in front of a run and neither
makes red mean anything. Hence two tiers and an exit status.

THREE HONEST LIMITS, stated here because a gate invites over-reading:
  * It reports COUNTS, never "all rules pass". 17 rows, 13 enforced -- the other 4 name a reason.
  * A VACUOUS check (passed while examining nothing) is reported as a FAILURE, because a filter
    in front of `all()` turns a strict check into an unconditional pass.
  * It bounds repo STATE. It cannot check a rule about how an experiment was designed or how a
    person responds to a failure, and the registry says so per row instead of implying coverage.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from dna_decode.rules.checks import memory_coverage, run_tier0  # noqa: E402
from dna_decode.rules.registry import load_registry  # noqa: E402

EXIT_OK, EXIT_VIOLATION, EXIT_BROKEN = 0, 1, 2


def _banner(s: str) -> None:
    print(f"\n{s}\n{'-' * len(s)}")


def cmd_list() -> int:
    rules = load_registry()
    _banner(f"RULE REGISTRY -- {len(rules)} rows, {sum(r.is_enforced for r in rules)} enforced")
    for r in sorted(rules, key=lambda x: (x.tier, x.id)):
        print(f"[tier {r.tier:>4}] {r.id}")
        print(f"            {r.enforcement}")
        if r.reason:
            print(f"            NOT ENFORCED: {r.reason}")
    return EXIT_OK


NL = chr(10)
INJECTION_CAP = 4_000   # harness hook output is cut at 10k and then goes to a file nobody reads;
                        # an injected block also competes for the context it protects. Announce
                        # truncation rather than letting it vanish.


def cmd_hook_json() -> int:
    """Emit the SessionStart hook payload: the gate's verdict as injected context.

    Exits 0 ALWAYS. A hook that fails a session start because a rule is red would make the gate
    the thing that blocks work, and this layer reports -- the pre-push hook is what blocks.
    """
    import json as _json
    try:
        results = run_tier0(ROOT)
        lines = [f"{r.verdict:>7}  {r.name:<22} n={r.n_examined:<5} {r.detail}" for r in results]
        for r in results:
            lines += [f"         - {v}" for v in r.violations[:6]]
        bad = [r for r in results if not r.ok or r.vacuous]
        head = ("RULE GATE (tier 0) -- CLEAN" if not bad
                else f"RULE GATE (tier 0) -- {len(bad)} VIOLATION(S); run "
                     "`uv run python scripts/check_rules.py`")
        body = NL.join([head, *lines])
    except Exception as e:                                   # never let the gate break a session
        body = f"RULE GATE unavailable: {e}"
    if len(body) > INJECTION_CAP:
        body = body[:INJECTION_CAP] + NL + "[... rule-gate output truncated]"
    print(_json.dumps({"hookSpecificOutput": {
        "hookEventName": "SessionStart", "additionalContext": body}}))
    return EXIT_OK


def cmd_print_settings() -> int:
    """Print the settings.json patch and STOP -- this command never writes it.

    Deliberately inert. Arming it edits the live settings.json that the agent proposing it is
    running under, which is a standing do-not ([[never_edit_live_hook_executing_agent_runs_under]]),
    so the patch is the user's to apply. Project scope, so it cannot affect their other projects.
    """
    import json as _json
    patch = {"hooks": {"SessionStart": [{"hooks": [{
        "type": "command",
        "command": f'cd "{ROOT.as_posix()}" && uv run python scripts/check_rules.py --hook-json',
        "timeout": 60,
        "statusMessage": "Checking project rules...",
    }]}]}}
    print("Add to .claude/settings.json (PROJECT scope -- merge, do not replace):" + NL)
    print(_json.dumps(patch, indent=2))
    print(NL + "This is NOT applied. Merging it into the live settings.json is yours to do: the")
    print("agent that proposes a hook must not arm the hook it is running under. The pre-push")
    print("hook at .githooks/pre-push is already live and is what BLOCKS; this one only reports.")
    return EXIT_OK


def run_tier1(rules, cwd: Path | None = None) -> tuple[bool, str]:
    """Run the registry's explicit pytest node ids and take PYTEST's return code.

    Explicit ids rather than a `-k` expression on purpose: `-k` is a case-insensitive substring
    match that over-selects and still misses names, and it imports every test module. Named ids
    import only their own.
    """
    ids = [r.node_id for r in rules if r.tier == "1" and r.node_id]
    if not ids:
        return False, "tier 1 selected no node ids -- the registry would be enforcing nothing"
    proc = subprocess.run(
        [sys.executable, "-m", "pytest", *ids, "-q", "-p", "no:randomly", "--no-header", "-rs"],
        cwd=cwd or ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace",
    )
    tail = [l for l in proc.stdout.strip().split("\n") if l.strip()][-1:]
    summary = tail[0] if tail else "(no pytest summary)"
    # pytest exit 5 is "no tests ran" -- a selection that collects nothing must never read green.
    if proc.returncode == 5:
        return False, f"pytest collected NOTHING from {len(ids)} node id(s) (exit 5): {summary}"
    # pytest exit 4 is a USAGE error, not a failing rule: a node id did not resolve. Every id shares
    # ONE pytest call, so a single malformed id collects nothing and voids the whole tier -- which is
    # what happened from commit dbf696aa until 2026-12-27 and read as "tier 1: VIOLATION" throughout.
    # Tier 0's registry_consistency now resolves both halves of every node id, which closes the
    # way this happened -- but NOT every way: an AST check cannot tell a wrong [param] from a right
    # one, so exit 4 stays reachable. The message is what made the original diagnosable at all.
    if proc.returncode == 4:
        return False, (f"pytest USAGE error (exit 4) over {len(ids)} node id(s) -- an id did not "
                       f"resolve, so NOTHING ran and no rail was verified: {summary}")
    if proc.returncode != 0:
        failed = [l for l in proc.stdout.split("\n") if l.startswith(("FAILED", "ERROR"))]
        return False, f"pytest exit {proc.returncode}: {summary}" + \
            ("\n    " + "\n    ".join(failed[:12]) if failed else "")
    # Skipped is not passed: an exact node id that skipped enforced nothing this run.
    skipped = [l for l in proc.stdout.split("\n")
               if l.startswith("SKIPPED") and any("::" in i and i.split("::")[-1] in l for i in ids)]
    if skipped:
        return False, f"an enforced node id SKIPPED, so it enforced nothing: {skipped[0][:140]}"
    return True, f"{len(ids)} node id(s): {summary}"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tier1", action="store_true", help="also run the registry's pytest node ids")
    ap.add_argument("--list", action="store_true", help="print the registry and exit")
    ap.add_argument("--hook-json", action="store_true",
                    help="emit the SessionStart hook payload (always exits 0)")
    ap.add_argument("--print-settings", action="store_true",
                    help="print the settings.json hook patch; never writes it")
    ap.add_argument("--check", action="append", help="run only this tier-0 check (repeatable)")
    ap.add_argument("--root", help="run the checks against this tree instead of the repo "
                    "(used to prove a check can FAIL; not for normal use)")
    args = ap.parse_args(argv)

    if hasattr(sys.stdout, "reconfigure"):      # a non-ASCII path must not crash the gate
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")

    if args.hook_json:
        return cmd_hook_json()
    if args.print_settings:
        return cmd_print_settings()
    if args.list:
        return cmd_list()

    try:
        rules = load_registry()
    except Exception as e:
        print(f"REGISTRY BROKEN: {e}")          # no basis for a verdict -> never report ok
        return EXIT_BROKEN

    root = Path(args.root).resolve() if args.root else ROOT
    _banner("TIER 0 -- deterministic, pure Python"
            + (f" [root={root}]" if args.root else ""))
    results = run_tier0(root, args.check)
    for r in results:
        print(f"  {r.verdict:>7}  {r.name:<22} n={r.n_examined:<5} {r.detail}")
        for v in r.violations[:10]:
            print(f"           - {v}")
        if len(r.violations) > 10:
            print(f"           ... {len(r.violations) - 10} more")
        if r.vacuous:
            print("           - examined NOTHING; a pass over an empty set is not a pass")

    advisory = memory_coverage(root)
    print(f"\n  ADVISORY  {advisory.name:<22} n={advisory.n_examined:<5} {advisory.detail}")

    tier1_ok = True
    if args.tier1:
        _banner("TIER 1 -- the registry's explicit pytest node ids")
        tier1_ok, detail = run_tier1(rules)
        print(f"  {'PASS' if tier1_ok else 'FAIL':>7}  {detail}")

    enforced = sum(r.is_enforced for r in rules)
    bad = [r for r in results if not r.ok or r.vacuous]
    _banner("VERDICT")
    print(f"  registry      : {len(rules)} rules, {enforced} enforced, "
          f"{len(rules) - enforced} unenforced with a stated reason")
    print(f"  tier 0        : {len(results) - len(bad)}/{len(results)} clean")
    print(f"  tier 1        : {'clean' if tier1_ok else 'VIOLATION'}"
          f"{'' if args.tier1 else ' (not run; pass --tier1)'}")
    ok = not bad and tier1_ok
    print(f"\n  {'RULES CLEAN' if ok else 'RULE VIOLATION'} -- this bounds the "
          f"{enforced} enforced rules, not every rule that exists.")
    return EXIT_OK if ok else EXIT_VIOLATION


if __name__ == "__main__":
    raise SystemExit(main())
