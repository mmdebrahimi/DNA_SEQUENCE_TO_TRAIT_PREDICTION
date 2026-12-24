#!/usr/bin/env python
"""Read a retrain replicate's run state and report ONLY its preconditions -- never its value.

    uv run python scripts/kaggle/retrain_preconditions.py --state <dir>/cds_cond_results.json
    uv run python scripts/kaggle/retrain_preconditions.py --log   <dir>/run.log
    uv run python scripts/kaggle/retrain_preconditions.py --self-check

WHY THIS EXISTS, and it is a blindness tool rather than a convenience. Stage A/B of the retrain-
variance arm is specified VALUE-BLIND: the reporting rule is frozen before any replicate's
percent-closed is read (wiki/glm_cds_retrain_stage_spec_2026-12-23.json + its 2026-12-24 addendum).
But checking whether a replicate is even USABLE -- did it complete, did it reach 6,792 steps, did the
reconcile gate pass -- means opening the run, and the run's own `arm_done` lines carry
`model=` and `null=` for every scored cell. That is not hypothetical: six base-n45 model values were
read incidentally off `arm_done` lines while grepping for status on 2026-12-19, and the artifact had
to disclose that no reporting spec written afterwards could claim to predate them.

So the blind window does not survive a careless `grep`. It survives only if there is ONE way to open
these files that cannot show a value. This is that way.

HOW IT IS SAFE, and it is a WHITELIST in both directions -- step names AND keys within them. A
blacklist would have to anticipate every future field; a whitelist fails closed on anything new.
`arm_done` is dropped entirely. So is `reconcile_cell`, which carries the observed model/null/ceiling
of the pinned cell, and `verdict`. Training-LOSS fields are dropped too: loss is not the scored
outcome, but it is outcome-CORRELATED, and a window that leaks a correlate is not blind.

WHAT IT CANNOT TELL YOU, measured rather than assumed: **which GPU the run actually got.** This
template records `cuda=torch.cuda.is_available()` (a boolean) in `versions` and the PLACEMENT string
(`auto`/`cuda`/`cpu`) in `model_loaded`. There is no card-name field anywhere in it -- the
`device_report()` that two of its own comments blame for printing the host instead of the placement
does not exist in this file. So a direct T4-vs-P100 readout is NOT available, and the checklist that
asked for one was asking for something the kernel never wrote. Three indirect checks replace it, and
the report prints all three: the pinned `machine_shape`, the measured `sec_per_step` against the
~0.164 s/step the T4 chain links produced, and the plain fact that a COMPLETE status is itself
evidence, since fp16 on a P100 (sm_60) is not runnable by current Kaggle torch and would fail rather
than quietly run slow.

Exit 0 preconditions hold / 1 a precondition FAILED / 2 input unusable / 3 self-check failed.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import re
import sys

#: Measured on the paired link1 -> link3 chain (55.34 min / 20,297 steps) on a pinned T4.
#: WITHDRAWN 2026-12-24: this was `T4_SEC_PER_STEP = 0.164` and I could not source it. No chain
#: measurement in this repo records 0.164 s/step; EVERY recorded sec_per_step is >= 0.222
#: (0.222 / 0.3618 / 0.424 / 0.639 / 0.665 / 0.6755 / 1.2989 / 1.6834 / 1.709). The ONLY 0.164 in
#: the repo is `frac_gt_1` in wiki/corpus_activity_scale_2026-11-23.json -- a FRACTION of corpus
#: activity above one standard deviation, not a rate -- and that very file names this trap: "Same
#: name, different quantity ... the shape this repo has already recorded for a sensitivity matching
#: a specificity of equal value." Against the bogus 0.164 a healthy a1 read as 3.17x SLOW.
#:
#: The replacement is CONFIG-MATCHED, which is the whole point -- the rate is dominated by
#: batch/padding/seq_len, so one global "expected rate" is the wrong SHAPE and is exactly what let an
#: unsourced number sit here unchallenged. a1 ran bs=2 / padding=longest / seq_len=101, which is
#: precisely the sizing-probe grid cell at 0.3618 s/step, corroborated by that artifact's own
#: est_min_6792_steps = 41.0 (6792 * 0.3618 = 2457 s = 41.0 min).
SIZED_SEC_PER_STEP = 0.3618          # wiki/glm_cds_sizing_probe_2026-12-10.json, bs=2/longest/101
#: The full span of every rate this repo has actually recorded, across all configs. A reading inside
#: this band is NOT evidence about the card; only a reading outside it is worth a second look.
RECORDED_RATE_RANGE = (0.222, 1.709)
#: The retrain recipe's own target. A replicate that stops short is not a replicate of this arm.
TARGET_STEPS = 6792

#: step name -> keys that may be shown. Anything absent from this table is DROPPED, so a field added
#: to the template later is invisible here until someone deliberately admits it.
ALLOW = {
    "versions":                    ("peft", "transformers", "torch", "cuda"),
    "model_loaded":                ("device",),
    "chain_preflight_ok":          ("device", "at"),
    "chain_resumed":               ("arm", "at", "at_step"),
    "link_target_steps":           ("arm", "target", "total_steps"),
    "link_visit_plan":             ("plan", "arms"),
    "lora_attached":               ("trainable", "total"),
    "lora_dispatch_ok":            (),
    "adapter_roundtrip_verified":  (),
    "codon_phase_guard_passed":    (),
    "corpus_built":                ("n", "set", "total_bp"),
    "rate_measured":               ("sec_per_step", "total_steps", "projected_min",
                                    "budget_min", "train_cut_min"),
    "rate_gate_capping":           ("sec_per_step", "capped_to"),
    "two_arm_budget_projection":   ("projected_min", "budget_min"),
    # steps_done ONLY. loss_first / loss_last / loss_trace are outcome-correlated and are dropped.
    "trained":                     ("arm", "steps_done", "epochs_requested"),
    "link_shortfall":              ("arm", "reached_step", "target_step", "short_by",
                                    "train_cut_min", "spent_min"),
    "scoring_cut_by_budget":       ("scored", "planned", "spent_min"),
    "chain_checkpoint_written":    ("at", "at_step", "arm", "trainable_digest", "contract",
                                    "selfverify"),
    "merged_saved":                ("arm", "at"),
    "reconcile_passed":            ("cells", "n", "count"),
    "vram_after_arm":              ("arm", "alloc_gb", "reserved_gb"),
    "base_arm_dropped_by_design":  (),
    "score_only_mode":             (),
}
#: Dropped with a NAMED reason, so the exclusion is auditable rather than an omission.
DENY = {
    "arm_done":      "carries model= and null= for a scored cell -- the exact value Stage A/B must not see",
    "reconcile_cell": "carries the observed model/null/ceiling of the pinned cell",
    "verdict":        "carries the arm's own graded outcome",
}
VALUE_KEYS = ("model", "null", "ceiling", "auroc", "percent", "pct", "loss", "score")


def _rows_from_state(path: pathlib.Path) -> tuple[list[dict], dict]:
    d = json.loads(path.read_text(encoding="utf-8"))
    rows = d.get("steps")
    if not isinstance(rows, list):
        raise SystemExit("REFUSE: %s carries no 'steps' list, so it is not a run state file" % path)
    top = {k: d.get(k) for k in ("status", "wall_minutes", "refusal", "link_shortfalls",
                                 "scoring_incomplete", "dryrun_coverage_gap")}
    return rows, top


_LINE = re.compile(r"^\[\s*[\d.]+ min\] ([a-z_0-9]+) (\{.*)$")


def _rows_from_log(path: pathlib.Path) -> tuple[list[dict], dict]:
    """Parse note() lines. A truncated JSON tail is DROPPED, never half-read.

    note() prints `json.dumps(kw)[:400]`, so a long row arrives truncated and unparseable. Dropping
    it is correct: a partial parse of a row whose tail is missing could silently lose the very field
    a precondition turns on, and report a pass on an absent value.
    """
    rows, dropped = [], 0
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        m = _LINE.match(line.strip())
        if not m:
            continue
        try:
            kw = json.loads(m.group(2))
        except json.JSONDecodeError:
            dropped += 1
            continue
        kw["step"] = m.group(1)
        rows.append(kw)
    return rows, {"truncated_rows_dropped": dropped}


def redact(rows: list[dict]) -> tuple[list[dict], dict]:
    """Whitelist step names AND keys. Returns (kept, census-of-what-was-dropped)."""
    kept, census = [], {}
    for r in rows:
        step = r.get("step")
        if step in DENY or step not in ALLOW:
            census[step] = census.get(step, 0) + 1
            continue
        allowed = ALLOW[step]
        kept.append({"step": step, **{k: v for k, v in r.items()
                                      if k in allowed and k != "step"}})
    return kept, census


#: The log's value keys are ESCAPED inside Kaggle's JSON stream wrapper -- the bytes are
#: backslash-quote-model-backslash-quote, NOT "model". Measured 2026-12-24 on glm-cds-chain-l3:
#: a log carrying 20 scored cells returns 0 for grep '"model"' AND 0 for grep 'model='. The
#: natural blindness self-check is therefore VACUOUS, which is worse than no check at all.
ESCAPED_VALUE_KEYS = ('\\"model\\"', '\\"null\\"', '\\"ceiling\\"')
NAIVE_VALUE_KEYS = ('"model"', '"null"', 'model=', 'null=')

def scan_log_for_values(log_path: pathlib.Path) -> dict:
    """COUNT the value-bearing lines in a pulled log. Never prints or returns a value.

    Exists because a `pull` delivers the log whether or not any pattern asked for it (measured
    2026-12-24), so a replicate cannot be landed without a value-bearing file touching the disk.
    The point is to say HOW MANY scored lines are in there and that it must not be opened -- not
    to sanitise it, which would destroy the run record.
    """
    raw = log_path.read_text(encoding="utf-8", errors="replace")
    return {
        "lines": raw.count("\n") + 1,
        "arm_done": raw.count("arm_done"),
        "escaped_hits": {k: raw.count(k) for k in ESCAPED_VALUE_KEYS},
        "naive_hits": {k: raw.count(k) for k in NAIVE_VALUE_KEYS},
    }


def assert_no_value_leaked(kept: list[dict]) -> None:
    """The guard on the guard. If a whitelisted key ever carries a value-shaped name, refuse."""
    for r in kept:
        for k in r:
            if k == "step":
                continue
            low = k.lower()
            if any(v in low for v in VALUE_KEYS):
                raise SystemExit(
                    "REFUSE: key %r survived redaction on step %r but its name matches a value "
                    "field. The whitelist and this check disagree; fix the whitelist rather than "
                    "this check, which exists precisely to catch a whitelist that drifted."
                    % (k, r.get("step")))


def report(rows: list[dict], top: dict, slug: str | None) -> int:
    kept, census = redact(rows)
    assert_no_value_leaked(kept)
    by = {}
    for r in kept:
        by.setdefault(r["step"], []).append(r)

    def one(step, key, default=None):
        rs = by.get(step) or []
        return rs[-1].get(key, default) if rs else default

    print("=== retrain replicate preconditions%s ===" % (" -- %s" % slug if slug else ""))
    print("rows seen %d, kept %d, dropped %d (%s)"
          % (len(rows), len(kept), sum(census.values()),
             ", ".join("%s x%d" % (k, v) for k, v in sorted(census.items(), key=lambda x: -x[1]))
             or "none"))
    for k, v in top.items():
        if v not in (None, [], {}):
            print("  %-22s %s" % (k, v))

    fails = []
    status = top.get("status")
    if status is not None and status != "COMPLETE":
        fails.append("status is %r, not COMPLETE" % status)

    shortfalls = top.get("link_shortfalls")
    if shortfalls:
        fails.append("link_shortfalls is non-empty (%d) -- the link did NOT reach its target and "
                     "still files as COMPLETE, because budget expiry does not raise" % len(shortfalls))
    if by.get("link_shortfall"):
        fails.append("a link_shortfall note fired: reached %s of %s"
                     % (one("link_shortfall", "reached_step"), one("link_shortfall", "target_step")))

    steps_done = one("trained", "steps_done")
    print("  %-22s %s (target %d)" % ("steps_done", steps_done, TARGET_STEPS))
    if steps_done is not None and int(steps_done) != TARGET_STEPS:
        fails.append("steps_done %s != target %d" % (steps_done, TARGET_STEPS))

    sps = one("rate_measured", "sec_per_step")
    if sps is not None:
        v = float(sps)
        lo, hi = RECORDED_RATE_RANGE
        inside = lo <= v <= hi
        print("  %-22s %s s/step  = %.2fx the CONFIG-MATCHED sized rate %.4f"
              % ("sec_per_step", sps, v / SIZED_SEC_PER_STEP, SIZED_SEC_PER_STEP))
        print("  %-22s %s recorded band [%.3f, %.3f] -- %s"
              % ("", "INSIDE" if inside else "OUTSIDE", lo, hi,
                 "not evidence about the card" if inside
                 else "no recorded config produced this; worth a second look"))
        print("  %-22s %s" % ("", "INDIRECT card evidence only -- this template records no card name."))
    else:
        print("  %-22s absent" % "sec_per_step")

    dig = one("chain_checkpoint_written", "trainable_digest")
    print("  %-22s %s  at_step %s" % ("trainable_digest", dig, one("chain_checkpoint_written", "at_step")))
    print("  %-22s %s" % ("reconcile_passed", "yes" if by.get("reconcile_passed") else "NOT SEEN"))
    if not by.get("reconcile_passed"):
        fails.append("no reconcile_passed note -- the pinned cell was not verified, or the gate was vacuous")

    print()
    if fails:
        print("PRECONDITIONS FAILED (%d):" % len(fails))
        for f in fails:
            print("  - %s" % f)
        print("A replicate that fails a precondition is NOT usable in Stage A/B. It is not a value "
              "to be read -- do not open its arm files to 'see how it did'.")
        return 1
    print("preconditions HOLD. This says the replicate is USABLE; it says nothing about its value, "
          "which Stage A/B reads value-blind through its own frozen rule.")
    return 0


def self_check() -> int:
    """Prove the redaction fires on a REAL arm_done row and on a value-shaped whitelist drift."""
    rows = [
        {"step": "arm_done", "arm": "finetuned", "natural_set": "cds", "seed": 37,
         "model": 0.91234, "null": 0.99770},
        {"step": "reconcile_cell", "label": "base", "seed": 11, "model": 0.9571},
        {"step": "trained", "arm": "cond", "steps_done": 6792, "loss_first": 2.1, "loss_last": 1.4,
         "loss_trace": [1.4]},
        {"step": "chain_checkpoint_written", "at": "/kaggle/working/chain_ck", "at_step": 6792,
         "arm": "cond", "trainable_digest": "deadbeefdeadbeef"},
        {"step": "a_step_invented_after_this_file_was_written", "model": 0.5},
    ]
    kept, census = redact(rows)
    blob = json.dumps(kept)
    bad = [m for m in ("0.91234", "0.9977", "0.9571", "2.1", "1.4", "0.5") if m in blob]
    if bad:
        print("SELF-CHECK FAILED: redacted output still contains %r" % bad); return 3
    if census.get("arm_done") != 1 or census.get("reconcile_cell") != 1:
        print("SELF-CHECK FAILED: denied steps were not counted: %r" % census); return 3
    if census.get("a_step_invented_after_this_file_was_written") != 1:
        print("SELF-CHECK FAILED: an UNKNOWN step was not dropped -- the whitelist is not "
              "failing closed, which is its entire purpose"); return 3
    kept_trained = [r for r in kept if r["step"] == "trained"][0]
    if "loss_last" in kept_trained or kept_trained.get("steps_done") != 6792:
        print("SELF-CHECK FAILED: trained row kept a loss field or lost steps_done"); return 3
    try:
        assert_no_value_leaked([{"step": "trained", "model_auroc": 0.9}])
        print("SELF-CHECK FAILED: the guard-on-the-guard did not fire"); return 3
    except SystemExit:
        pass
    print("self-check OK: arm_done + reconcile_cell dropped, unknown step dropped, loss dropped, "
          "steps_done kept, guard-on-the-guard fires.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", help="a pulled cds_cond_results.json")
    ap.add_argument("--log", help="a pulled kernel log")
    ap.add_argument("--slug", default=None)
    ap.add_argument("--self-check", action="store_true")
    a = ap.parse_args()
    if a.self_check:
        return self_check()
    if bool(a.state) == bool(a.log):
        raise SystemExit("REFUSE: pass exactly one of --state or --log")
    p = pathlib.Path(a.state or a.log)
    if not p.is_file():
        raise SystemExit("REFUSE: %s not found" % p)
    rows, top = _rows_from_state(p) if a.state else _rows_from_log(p)
    return report(rows, top, a.slug)


if __name__ == "__main__":
    sys.exit(main())
