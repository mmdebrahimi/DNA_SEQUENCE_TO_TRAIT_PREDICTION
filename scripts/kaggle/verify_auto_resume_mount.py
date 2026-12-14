#!/usr/bin/env python
"""Drive the BAKED smoke link kernels through a NESTED input mount, the way Kaggle delivers one.

WHY THIS IS SEPARATE FROM `verify_chain_on_real_kernel.py`. That driver proves the chained run is
equivalent to an uninterrupted one, and it does so with env-driven paths on a flat scratch tree.
Neither property is what breaks in transport. What breaks in transport is FINDING the checkpoint:
the previous link's output arrives at a path nobody can predict (the prior chain measured that a
dataset attached via `dataset_sources`, status `ready`, did NOT appear at /kaggle/input/<slug>), and
`kaggle datasets create` either SKIPS subdirectories or FLATTENS them. This checkpoint is a
directory -- chain_state.pt beside `adapter/` -- so a flattening transport yields a mount that looks
present and breaks `PeftModel.from_pretrained` only after the model has loaded, deep into a paid
session.

So this drives the artifact that actually ships (the BAKED kernel, with RESUME_FROM=AUTO baked in)
against a mount nested the way a real one is, and it checks BOTH directions: that discovery finds a
correctly-shaped checkpoint, and that a FLATTENED one is refused as a transport fault rather than
loaded as a fresh adapter.

  uv run python scripts/kaggle/verify_auto_resume_mount.py

Exit 0 verified / 1 a property failed / 3 a breakage failed to break it / 4 precondition failed.
"""
from __future__ import annotations

import json
import os
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "kaggle"))

import dryrun_kernel as H  # noqa: E402  the harness whose staging this reuses

SCRATCH = Path(os.environ.get("TEMP", "/tmp")) / "cds_auto_resume_mount"
HF_HOME = os.environ.get("HF_HOME", "C:/Users/Laptop Portable/.cache/huggingface")
#: Nested exactly as a real mount is: <input root>/<attached source>/<the dir the kernel wrote>.
MOUNT_NEST = ("prev-link-output", "chain_ck")
GENOMES = 3


def _run(kernel: Path, scratch: Path, extra_env: dict, label: str) -> dict:
    if scratch.exists():
        shutil.rmtree(scratch)
    (scratch / "working").mkdir(parents=True, exist_ok=True)
    src_dir, _staging = H.stage_input(scratch, GENOMES)
    env = H.build_env(scratch, src_dir, GENOMES, HF_HOME, max_steps=24)
    env.update(extra_env)
    # The checkpoint a link writes goes to its OWN output dir, as it does on Kaggle.
    rc, output, elapsed = H.run_kernel(kernel, env, 900)
    log = scratch / ("%s.log" % label)
    log.write_text(output, encoding="utf-8", errors="replace")
    res = H.read_results(scratch)
    print("  %-8s exit=%d  %.1fs  status=%s  log=%s"
          % (label, rc, elapsed, (res or {}).get("status"), log))
    return {"rc": rc, "results": res, "scratch": scratch}


def _notes(res: dict, name: str) -> list[dict]:
    return [s for s in (res or {}).get("steps", []) if s.get("step") == name]


def main() -> int:
    k1 = ROOT / "scripts" / "kaggle" / "glm_cds_cond_smoke1_kernel.py"
    k2 = ROOT / "scripts" / "kaggle" / "glm_cds_cond_smoke2_kernel.py"
    for k in (k1, k2):
        if not k.is_file():
            print("PRECONDITION: %s missing. Emit it with "
                  "build_glm_cds_capacity_kernel.py --link smoke1|smoke2" % k, file=sys.stderr)
            return 4

    s1, s2 = SCRATCH / "link1", SCRATCH / "link2"
    print("LINK 1 (fresh, writes a checkpoint)")
    # Override ONLY the absolute Kaggle paths; the baked targets and arms are left alone, because
    # those are the values that ship.
    r1 = _run(k1, s1, {"CDS_LINK_TARGET_STEPS": "10",
                       "CDS_CHECKPOINT_OUT": str(s1 / "working" / "chain_ck")}, "link1")
    if (r1["results"] or {}).get("status") != "COMPLETE":
        print("PRECONDITION: link 1 did not COMPLETE", file=sys.stderr)
        return 4
    written = _notes(r1["results"], "chain_checkpoint_written")
    written = [w for w in written if w.get("arm") == "cond"]
    if not written:
        print("PRECONDITION: link 1 wrote no cond checkpoint", file=sys.stderr)
        return 4
    saved_step, saved_digest = written[-1]["at_step"], written[-1]["trainable_digest"]
    ck = s1 / "working" / "chain_ck"
    print("  saved at_step=%s digest=%s" % (saved_step, saved_digest))

    fails: list[str] = []

    # ---- the happy path: a correctly-shaped checkpoint, nested like a real mount -------------
    print("LINK 2 (RESUME_FROM=AUTO, checkpoint nested under the input mount)")
    if s2.exists():
        shutil.rmtree(s2)
    (s2 / "working").mkdir(parents=True, exist_ok=True)
    src_dir, _st = H.stage_input(s2, GENOMES)
    nest = Path(H.build_env(s2, src_dir, GENOMES, HF_HOME)["CDS_INPUT_ROOT"]).joinpath(*MOUNT_NEST)
    nest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(ck, nest)
    env = H.build_env(s2, src_dir, GENOMES, HF_HOME, max_steps=24)
    env.update({"CDS_LINK_TARGET_STEPS": "16",
                "CDS_CHECKPOINT_OUT": str(s2 / "working" / "chain_ck")})
    rc, output, elapsed = H.run_kernel(k2, env, 900)
    (s2 / "link2.log").write_text(output, encoding="utf-8", errors="replace")
    res2 = H.read_results(s2)
    print("  link2    exit=%d  %.1fs  status=%s  log=%s"
          % (rc, elapsed, (res2 or {}).get("status"), s2 / "link2.log"))

    if (res2 or {}).get("status") != "COMPLETE":
        fails.append("link 2 status is %r, not COMPLETE" % (res2 or {}).get("status"))
    resolved = _notes(res2, "resume_root_resolved")
    if not resolved:
        fails.append("no resume_root_resolved note: AUTO discovery never ran")
    elif MOUNT_NEST[0] not in resolved[-1].get("at", ""):
        fails.append("discovery resolved to %r, not the nested mount" % resolved[-1].get("at"))
    resumed = _notes(res2, "chain_resumed")
    if not resumed:
        fails.append("no chain_resumed note: link 2 did not resume")
    else:
        if resumed[-1].get("from_step") != saved_step:
            fails.append("resumed from_step %r != link 1's saved at_step %r"
                         % (resumed[-1].get("from_step"), saved_step))
        if resumed[-1].get("probe_skipped") is not True:
            fails.append("link 2 re-ran the rate probe, which retrains batches 0-5 every link")
        if not resumed[-1].get("optimizer_state_entries"):
            fails.append("optimizer restored with EMPTY state")
    verified = _notes(res2, "adapter_roundtrip_verified")
    if not verified:
        fails.append("no adapter_roundtrip_verified note: the resumed weights were never checked")
    elif verified[-1].get("digest") != saved_digest:
        fails.append("resumed digest %r != saved %r" % (verified[-1].get("digest"), saved_digest))
    trained = [t for t in _notes(res2, "trained") if t.get("arm") == "cond"]
    if not trained or trained[-1].get("steps_done") != 16:
        fails.append("link 2 steps_done %r != its baked target 16"
                     % (trained[-1].get("steps_done") if trained else None))
    if (res2 or {}).get("scoring_skipped_by_design") is None:
        fails.append("a training-only link did not record scoring_skipped_by_design")

    # ---- the breakage: the adapter directory did not survive the transport ------------------
    print("FLATTENED MOUNT (chain_state.pt delivered, adapter/ dropped)")
    s3 = SCRATCH / "link2_flat"
    if s3.exists():
        shutil.rmtree(s3)
    (s3 / "working").mkdir(parents=True, exist_ok=True)
    src_dir, _st = H.stage_input(s3, GENOMES)
    nest3 = Path(H.build_env(s3, src_dir, GENOMES, HF_HOME)["CDS_INPUT_ROOT"]).joinpath(*MOUNT_NEST)
    nest3.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(ck, nest3)
    shutil.rmtree(nest3 / "adapter")
    env3 = H.build_env(s3, src_dir, GENOMES, HF_HOME, max_steps=24)
    env3.update({"CDS_LINK_TARGET_STEPS": "16",
                 "CDS_CHECKPOINT_OUT": str(s3 / "working" / "chain_ck")})
    rc3, output3, _e3 = H.run_kernel(k2, env3, 900)
    (s3 / "link2_flat.log").write_text(output3, encoding="utf-8", errors="replace")
    res3 = H.read_results(s3)
    status3 = (res3 or {}).get("status")
    refusal3 = (res3 or {}).get("refusal", "")
    print("  flat     exit=%d  status=%s" % (rc3, status3))
    if status3 != "REFUSED":
        return _report(fails + [
            "a FLATTENED mount was not refused (status %r). This is the breakage the whole "
            "discovery path exists for; without the refusal a link loads a fresh adapter and "
            "reports a resumed run." % status3], breakage=True)
    if "FLATTENING" not in refusal3:
        fails.append("the flattened mount was refused but not diagnosed as transport: %r"
                     % refusal3[:160])

    return _report(fails)


def _report(fails: list[str], breakage: bool = False) -> int:
    print()
    out = {"AUTO_RESUME_MOUNT_VERIFIED": not fails, "failures": fails}
    print(json.dumps(out, indent=1))
    if breakage:
        print("VERDICT: A SEVERED GUARANTEE DID NOT BREAK THE RUN")
        return 3
    if fails:
        print("VERDICT: AUTO RESUME OVER A NESTED MOUNT IS NOT VERIFIED")
        return 1
    print("VERDICT: AUTO RESUME WORKS OVER A NESTED MOUNT AND A FLATTENED ONE IS REFUSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
