#!/usr/bin/env python
"""Drive a SEQUENCE of shipped CDS chain-link kernels locally, each resuming the one before it.

WHY THIS EXISTS AND WHY IT IS COMMITTED. `dryrun_kernel.py` drives ONE kernel and cannot drive a link
that bakes `CDS_RESUME_FROM=AUTO`, because there is no predecessor tree to resume from.
`verify_auto_resume_mount.py` stages such a tree but is hardcoded to the two SMOKE kernels, so it
rehearses a kernel that is structurally similar to a real link rather than the real link itself. The
gap that leaves is the whole post-link-1 chain: links 2 and 3 are the artifacts that actually spend
the quota, and before this file neither had ever been driven. It is COMMITTED rather than run from a
scratch directory for the reason row 38 recorded: digests produced by hand in a scratch session
vanish with the directory, and then the check has to be re-derived from a commit message.

WHAT IT PROVES. That each shipped link resumes the ACTUAL checkpoint its predecessor wrote -- matched
by digest, not merely by the presence of a `chain_resumed` note -- over a mount nested the way Kaggle
delivers one, carrying whatever else the predecessor left in its output. Asserting only that a link
resumed would pass even if it had loaded the COVERAGE CONTROL's weights instead of the conditioned
arm's, which is the failure worth catching: it would silently stop the control from being a control.

WHAT IT DOES NOT PROVE. Anything numeric. Targets are overridden down to a handful of steps and the
model is the stub, so losses and any scored figure are meaningless -- the per-link TARGET is verified
by the builder's one-line-per-knob bake diff, not by this drive. It also exercises no CUDA on a host
that has none; the real-GPU half is the smoke pair on Kaggle.

  uv run python scripts/kaggle/drive_cds_chain_local.py \\
      --link glm_cds_cond_link1_kernel.py:10 --link glm_cds_cond_link2_kernel.py:16

Exit 0 verified / 1 a property failed / 4 a precondition failed.
"""
from __future__ import annotations

import argparse
import os
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "kaggle"))

import dryrun_kernel as H  # noqa: E402  reuse the harness whose staging this depends on

SCRATCH = Path(os.environ.get("TEMP", "/tmp")) / "cds_chain_local_drive"
HF_HOME = os.environ.get("HF_HOME", "C:/Users/Laptop Portable/.cache/huggingface")
#: Nested exactly as a real mount is: <input root>/<attached source>/<what the link wrote>.
NEST = "prev-link-output"
GENOMES = 3
ARM = "cond"


def notes(res: dict | None, name: str) -> list[dict]:
    return [s for s in (res or {}).get("steps", []) if s.get("step") == name]


def written_digests(res: dict | None) -> dict:
    """arm -> trainable_digest, EXCLUDING the preflight checkpoint (which is not a link's output)."""
    return {w.get("arm"): w.get("trainable_digest")
            for w in notes(res, "chain_checkpoint_written") if w.get("arm") != "preflight"}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--link", action="append", default=[], metavar="KERNEL.py:TARGET",
                    help="a shipped link kernel and the cumulative step target to drive it at; "
                         "repeat in chain order")
    ap.add_argument("--timeout", type=int, default=900)
    a = ap.parse_args(argv)
    if len(a.link) < 1:
        raise SystemExit("REFUSE: give at least one --link KERNEL.py:TARGET")

    spec = []
    for item in a.link:
        if ":" not in item:
            raise SystemExit("REFUSE: --link %r is not KERNEL.py:TARGET" % item)
        name, target = item.rsplit(":", 1)
        k = ROOT / "scripts" / "kaggle" / name
        if not k.is_file():
            print("PRECONDITION: %s missing -- emit it with build_glm_cds_capacity_kernel.py "
                  "--link <recipe>" % k, file=sys.stderr)
            return 4
        spec.append((k, target))

    if SCRATCH.exists():
        shutil.rmtree(SCRATCH)
    fails: list[str] = []
    prev_scratch: Path | None = None
    prev_digests: dict = {}

    for i, (kernel, target) in enumerate(spec, start=1):
        label = "link%d" % i
        s = SCRATCH / label
        (s / "working").mkdir(parents=True, exist_ok=True)
        src, _ = H.stage_input(s, GENOMES)
        env = H.build_env(s, src, GENOMES, HF_HOME, max_steps=24)
        env.update({"CDS_LINK_TARGET_STEPS": target,
                    "CDS_CHECKPOINT_OUT": str(s / "working" / "chain_ck")})
        if prev_scratch is not None:
            # The predecessor's WHOLE output tree, nested under the mount the way Kaggle nests it.
            nest = Path(env["CDS_INPUT_ROOT"]) / NEST
            shutil.copytree(prev_scratch / "working", nest)
        rc, out, el = H.run_kernel(kernel, env, a.timeout)
        (s / (label + ".log")).write_text(out, encoding="utf-8", errors="replace")
        res = H.read_results(s)
        status = (res or {}).get("status")
        print("  %-6s %-34s exit=%d %6.1fs status=%s"
              % (label, kernel.name, rc, el, status))
        if status != "COMPLETE":
            fails.append("%s status %r, not COMPLETE" % (label, status))
            break

        digests = written_digests(res)
        print("         checkpoints written: %r" % digests)

        if prev_scratch is not None:
            f = notes(res, "resume_candidates_filtered_by_arm")
            if f:
                print("         filter: found=%s matching=%s arm=%s"
                      % (f[-1].get("found"), f[-1].get("matching"), f[-1].get("arm")))
                if f[-1].get("matching") != 1:
                    fails.append("%s arm filter matched %r, expected exactly 1"
                                 % (label, f[-1].get("matching")))
            rr = notes(res, "adapter_roundtrip_verified")
            want = prev_digests.get(ARM)
            if not rr:
                fails.append("%s wrote no adapter_roundtrip_verified note" % label)
            elif want is None:
                fails.append("%s: the previous link recorded no %r checkpoint to match against"
                             % (label, ARM))
            elif rr[-1].get("digest") != want:
                # The load-bearing assertion: resuming SOMETHING is not resuming the RIGHT arm.
                fails.append("%s resumed digest %r but its predecessor's %r digest was %r -- it "
                             "loaded the WRONG ARM's weights" % (label, rr[-1].get("digest"), ARM, want))
            else:
                print("         adapter digest matches the predecessor's %r checkpoint: %s"
                      % (ARM, want))
            cr = notes(res, "chain_resumed")
            if not cr:
                fails.append("%s wrote no chain_resumed note" % label)
            else:
                print("         chain_resumed from_step=%s probe_skipped=%s opt_entries=%s"
                      % (cr[-1].get("from_step"), cr[-1].get("probe_skipped"),
                         cr[-1].get("optimizer_state_entries")))
                if cr[-1].get("probe_skipped") is not True:
                    fails.append("%s did not skip the rate probe; re-running it retrains batches "
                                 "0-5 at every link" % label)
            if notes(res, "cuda_rng_restore_failed"):
                fails.append("%s reported cuda_rng_restore_failed" % label)

        arms_done = {d.get("arm") for d in notes(res, "arm_done")}
        if arms_done:
            print("         scored arms: %r (%d cells)"
                  % (sorted(a for a in arms_done if a), len(notes(res, "arm_done"))))
        prev_scratch, prev_digests = s, digests

    print("\n=== CDS_CHAIN_LOCAL_DRIVE: %s ===" % ("VERIFIED" if not fails else "FAILED"))
    for f in fails:
        print("  FAIL: " + f)
    print("SCOPE: stub model, overridden targets, no CUDA on this host. Proves each shipped link "
          "resumes its predecessor's ACTUAL checkpoint by digest; proves NOTHING numeric.")
    return 0 if not fails else 1


if __name__ == "__main__":
    raise SystemExit(main())
