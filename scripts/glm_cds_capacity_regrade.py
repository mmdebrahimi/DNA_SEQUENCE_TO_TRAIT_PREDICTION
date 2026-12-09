"""Re-grade the CDS-capacity run's STORED arms under EVERY feature mode, locally and offline.

WHY THIS EXISTS. The kernel stores `kmer`, `both` and `codon` for every arm (MODES) but grades with
ONE of them (PRIMARY_MODE). Which one is primary is an acceptance-bar question, and the audit at
`wiki/glm_cds_capacity_mode_audit_2026-12-08.json` showed the frozen bar names `both` while the pushed
kernel selects `codon`. So the verdict has to be readable under each mode from the SAME stored data,
without re-running anything.

IT REUSES THE KERNEL'S OWN RULE rather than reimplementing it. `step7_verdict` is loaded from the
committed template and driven with `PRIMARY_MODE` rebound per mode, so there is no second copy of the
grading logic to drift from the first. A reimplementation would have to be gated against its runner;
reusing the runner removes that obligation entirely.

IT ALSO RECOMPUTES ONE THING THE KERNEL GETS WRONG. The kernel's `control_separates` compares a
BETWEEN-ARM difference (`ctrl.mean_gap - real.mean_gap`) against a ONE-ARM spread (`real.spread`),
which is the first entry in the frozen bar's own `anti_patterns` list. The two arms are seed-matched,
so the PAIRED per-seed difference is computable from the stored data; both bands are reported, and
whether they disagree is reported as a fact rather than resolved here.
"""
from __future__ import annotations

import argparse
import importlib.util
import io
import json
import sys

TEMPLATE = "scripts/kaggle/cds_capacity_kernel_template.py"
MODES = ("kmer", "both", "codon")

# USER-RATIFIED 2026-12-08: codon is the primary readout, reported WITHOUT the "beats the chain"
# headline. See wiki/glm_generator_cds_capacity_bar_amendment_2026-12-08.json.
RATIFIED_PRIMARY_MODE = "codon"
AMENDMENT = "wiki/glm_generator_cds_capacity_bar_amendment_2026-12-08.json"
# The narrowing threshold is PROMOTER_ARM_GAP * 0.5, and PROMOTER_ARM_GAP is a BOTH-mode number.
# The amendment withdraws the narrowing claim, so PARTIAL_FRAME_SIGNAL is only ever admissible in
# the mode that incumbent was measured in. In any other mode it rests on a cross-instrument
# comparison and is WITHHELD rather than reported.
NARROWING_INCUMBENT_MODE = "both"


def load_kernel(path: str = TEMPLATE):
    """Load the committed kernel template as a module WITHOUT running its main()."""
    spec = importlib.util.spec_from_file_location("_cds_kernel_regrade", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def modes_present(arms: list[dict]) -> list[str]:
    """Which feature modes actually carry a number on BOTH model and null in at least one arm."""
    out = []
    for m in MODES:
        for a in arms:
            r = a.get("result") or {}
            if (r.get("model") or {}).get(m) is not None and (r.get("null") or {}).get(m) is not None:
                out.append(m)
                break
    return out


def paired_control_band(arms: list[dict], mode: str) -> dict:
    """PAIRED per-seed control separation -- the band the frozen bar's anti_patterns require.

    For each seed present on BOTH the real and the frame-shift arm, the per-seed difference is
    (ctrl_gap - real_gap). Its mean and spread describe the DIFFERENCE's own variation, which a
    one-arm spread cannot. Returns `n_paired: 0` when the arms share no seed -- never a fabricated band.
    """
    def gaps(natural_set):
        out = {}
        for a in arms:
            if a.get("arm") != "finetuned" or a.get("natural_set") != natural_set:
                continue
            r = a.get("result") or {}
            m = (r.get("model") or {}).get(mode)
            n = (r.get("null") or {}).get(mode)
            if m is None or n is None:
                continue
            out[a.get("seed")] = m - n
        return out

    real, ctrl = gaps("cds"), gaps("cds_frameshift1")
    shared = sorted(set(real) & set(ctrl), key=lambda s: (s is None, s))
    diffs = [ctrl[s] - real[s] for s in shared]
    if not diffs:
        return {"n_paired": 0, "note": "the real and control arms share no seed; no paired band exists"}
    mean = sum(diffs) / len(diffs)
    spread = (max(diffs) - min(diffs)) if len(diffs) > 1 else None
    return {
        "n_paired": len(diffs),
        "seeds": shared,
        "per_seed_control_minus_real": [round(d, 4) for d in diffs],
        "mean": round(mean, 4),
        "spread": None if spread is None else round(spread, 4),
        "separates_paired": bool(mean > 0.0 and (spread is None or mean > spread)),
        "rule": "PAIRED: mean per-seed (control - real) must exceed the spread OF THAT DIFFERENCE",
    }


def regrade(results: dict, template: str = TEMPLATE) -> dict:
    arms = results.get("arms") or []
    present = modes_present(arms)
    out = {
        "record": "glm-cds-capacity-regrade-v1",
        "source_verdict": results.get("verdict"),
        "source_primary_mode": (results.get("verdict_inputs") or {}).get("primary_mode"),
        "n_arms": len(arms),
        "modes_present": present,
        "ratified_primary_mode": RATIFIED_PRIMARY_MODE,
        "amendment": AMENDMENT,
        "by_mode": {},
    }
    if not arms:
        out["refused"] = "no arms in the results file; nothing to grade"
        return out
    if not present:
        out["refused"] = "no arm carries both a model and a null number in any known mode"
        return out

    K = load_kernel(template)
    original = K.PRIMARY_MODE
    try:
        for mode in present:
            K.PRIMARY_MODE = mode
            K.STATE["arms"] = arms
            for k in ("verdict", "verdict_why", "verdict_inputs", "summary"):
                K.STATE.pop(k, None)
            K.step7_verdict()
            vi = K.STATE.get("verdict_inputs") or {}
            raw = K.STATE.get("verdict")
            entry = {
                "verdict_raw": raw,
                "why": K.STATE.get("verdict_why"),
                "finetuned_real": vi.get("finetuned_real"),
                "finetuned_control": vi.get("finetuned_control"),
                "paired_control_band": paired_control_band(arms, mode),
            }
            if raw == "PARTIAL_FRAME_SIGNAL" and mode != NARROWING_INCUMBENT_MODE:
                entry["verdict_admissible"] = "WITHHELD_CROSS_MODE_NARROWING"
                entry["withheld_why"] = (
                    "PARTIAL_FRAME_SIGNAL fired on a narrowing threshold derived from "
                    "PROMOTER_ARM_GAP, which was measured in %r, not in %r. The amendment at %s "
                    "withdraws the narrowing claim, so this branch is unreachable here and the "
                    "verdict is withheld rather than reported."
                    % (NARROWING_INCUMBENT_MODE, mode, AMENDMENT))
            else:
                entry["verdict_admissible"] = raw
            entry["is_ratified_primary"] = (mode == RATIFIED_PRIMARY_MODE)
            out["by_mode"][mode] = entry
    finally:
        K.PRIMARY_MODE = original

    # Does the kernel's one-arm band disagree with the bar-compliant paired band?
    disagree = []
    for mode, d in out["by_mode"].items():
        real, ctrl = d.get("finetuned_real"), d.get("finetuned_control")
        if not real or not ctrl:
            continue
        one_arm = bool(ctrl["mean_gap"] > real["mean_gap"]
                       and (real["spread"] is None
                            or (ctrl["mean_gap"] - real["mean_gap"]) > real["spread"]))
        paired = d["paired_control_band"].get("separates_paired")
        d["control_separates_one_arm_band"] = one_arm
        if paired is not None and paired != one_arm:
            disagree.append({"mode": mode, "one_arm_band": one_arm, "paired_band": paired})
    out["band_disagreements"] = disagree
    out["no_in_run_noise_ceiling"] = (
        "The kernel measures no natural-vs-natural floor, so a 'where does the generator fall between "
        "the noise ceiling and the chain' readout CANNOT be computed from this run's own output. The "
        "chain anchor IS available per seed (the stored null); the ceiling is not. Local-genome ceilings "
        "(codon 0.5543 / both 0.5346) are a DIFFERENT substrate than the 18-species corpus and are not "
        "substituted here."
    )
    out["emitted_honest_limit_overstates"] = (
        "The run's own honest_limits says kmer and both are 'FRAME-BLIND by construction'. Measured: "
        "both scores HIGHER on a frame-PRESERVING rotate-by-3 (0.9042) than on a frame-breaking "
        "rotate-by-1 (0.8294), so it is not blind -- it is frame-INSENSITIVE and artifact-SENSITIVE. "
        "See wiki/glm_cds_capacity_mode_audit_2026-12-08.json."
    )
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", required=True, help="cds_capacity_results.json from the kernel")
    ap.add_argument("--template", default=TEMPLATE)
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    res = json.load(io.open(a.results, encoding="utf-8"))
    rep = regrade(res, a.template)
    txt = json.dumps(rep, indent=2)
    if a.out:
        with io.open(a.out, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(txt + "\n")
        json.load(io.open(a.out, encoding="utf-8"))
        print("wrote + re-parsed", a.out)
    if rep.get("refused"):
        print("REFUSED:", rep["refused"])
        return 3
    print("source verdict  :", rep["source_verdict"], "(mode", rep["source_primary_mode"], ")")
    for mode, d in rep["by_mode"].items():
        pb = d["paired_control_band"]
        star = " *RATIFIED PRIMARY" if d.get("is_ratified_primary") else ""
        print(f"  {mode:6s} -> {str(d['verdict_admissible']):34s} "
              f"one-arm-band={d.get('control_separates_one_arm_band')} "
              f"paired-band={pb.get('separates_paired')} (n_paired={pb.get('n_paired')}){star}")
        if d["verdict_admissible"] != d["verdict_raw"]:
            print(f"         raw was {d['verdict_raw']} -- {d['withheld_why'][:110]}...")
    if rep["band_disagreements"]:
        print("BAND DISAGREEMENT (bar anti-pattern bites):", rep["band_disagreements"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
