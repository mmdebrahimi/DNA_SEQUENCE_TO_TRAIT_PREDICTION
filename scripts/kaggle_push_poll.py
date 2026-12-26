#!/usr/bin/env python
"""Push a self-contained Kaggle SCRIPT kernel + poll its status / pull its output.

Reuses the authenticated kaggle module (auth already works on this host as emanueleebrahimi). A script
kernel runs one .py file headless on Kaggle's CPU/GPU with internet. Free tier -> no money gate.

THE SESSION CAP IS UNRESOLVED AND THIS DOCSTRING USED TO ASSERT ONE ("up to 12 h (CPU)"), which
CLAUDE.md says in terms not to restate: `wiki/kaggle_session_limits_2026-11-15.json` records six probe
routes failing and community figures disagreeing at 9 / 12 / 24 h. Nothing here needs a cap. What IS
verified is a 30.0 h WEEKLY quota and a longest-completed session of 8.57 h, and that session
self-terminated at its own 8.0 h design ceiling, so it is a LOWER bound rather than the cap. Size a run
against the weekly quota and against that lower bound, and put a self-budget in the kernel.

  push  : uv run python scripts/kaggle_push_poll.py push  <code.py> <slug> [--gpu] [--no-internet]
                                                          [--dataset <owner/slug>]
                                                          [--kernel-source <slug>]
  status: uv run python scripts/kaggle_push_poll.py status <slug>
  files : uv run python scripts/kaggle_push_poll.py files  <slug>              # sizes, NO download
  logs  : uv run python scripts/kaggle_push_poll.py logs   <slug> [dest.log]   # kilobytes
  pull  : uv run python scripts/kaggle_push_poll.py pull   <slug> <dest_dir> [--pattern REGEX]

REACH FOR `logs` BEFORE `pull`. A kernel's output is whatever it left in /kaggle/working, so one that
caches a model there files GIGABYTES of redownloadable weights as "output" -- see pull.__doc__ for the
measured case. `logs` carries the whole answer (every note() line is printed).

TWO CLAIMS THAT USED TO STAND HERE ARE FALSE, BOTH MEASURED 2026-12-24 ON A FINISHED KERNEL
(glm-cds-chain-l3). (1) `files` DOES NOT show you the sizes before you pay for them: it reported
929 bytes for an adapter_model.safetensors that is 21,326,968 bytes on disk -- wrong by a factor of
~23,000 -- and a TOTAL of 0.07 MB across 78 files, while pulling a SUBSET of them brought down
43.0 MB. Use `files` to see WHAT is there; it cannot tell you HOW BIG. (2) `--pattern` DOES NOT
fetch only the artifacts: a pull with `--pattern 'adapter_model\.safetensors'` also delivered
glm-cds-chain-l3.log (335,550 bytes), which nothing asked for. That matters well beyond disk --
see the escaped-JSON note below, because the log is where the scored values live.

THE LOG'S VALUES ARE ESCAPED, SO THE OBVIOUS GREP FOR THEM IS VACUOUS. Kaggle wraps each line as
JSON, so an inner note() payload lands as `arm_done {\"arm\": ..., \"model\": 0.1234,
\"null\": 0.5678}` -- with BACKSLASH-quote. On a log holding 20 scored cells, `grep -c '"model"'`
and `grep -c 'model='` BOTH return 0. A session checking "does this log leak values" the natural way
gets a clean answer from a log full of them. Count `arm_done` instead, or grep the escaped form. Kaggle exposes NEITHER logs
nor the file list while a kernel is still RUNNING, so both report that and exit 1 rather than looking
empty; `status` is the only live signal.
"""
import argparse
import json
import re
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))


def _api():
    from kaggle.api.kaggle_api_extended import KaggleApi
    api = KaggleApi()
    api.authenticate()
    return api


_DATASET_HINT_RE = re.compile(
    r'^DATASET_HINT\s*=\s*(?:os\.environ\.get\(\s*[^,]+,\s*)?["\']([^"\']+)["\']',
    re.M,
)


def required_dataset(code_py: str) -> str | None:
    """The dataset slug a kernel DECLARES it needs, or None.

    WHY THIS EXISTS (measured 2026-12-24, cost one burned slug). glm-cds-duration-curve-l2 was
    pushed with its three kernel_sources verified COMPLETE and no dataset, and refused in 0.01 min:
    the scoring kernel needs the genome corpus (.fna + .gff3) that its own line
    `DATASET_HINT = "glm-cds-corpus-genomes"` names. The three sources that WERE passed were each
    checked to exist; what was never checked is whether the LIST was complete. Verifying the members
    of a set is not verifying the set.

    THE LOCAL DRY-RUN IS STRUCTURALLY BLIND TO THIS and always will be: dryrun_kernel.py points the
    kernel at a LOCAL corpus path, so the /kaggle/input mount it would have to inspect does not
    exist on this host. A green dry-run therefore says nothing about whether the push command names
    every input -- which is exactly why the check belongs HERE, at the push chokepoint, rather than
    in the dry-run or in a checklist someone has to remember.

    FAIL-CLOSED ONLY ON THE MEASURED CASE. A declared hint with NO --dataset is the defect that
    actually happened, so it REFUSES. A --dataset that merely DIFFERS from the hint only WARNS: a
    deliberate substitution is plausible (a rebuilt or re-scoped corpus), and refusing it would be
    guessing about a case nothing here has measured.
    """
    try:
        text = Path(code_py).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None  # the push itself will fail on an unreadable file; do not mask that error
    m = _DATASET_HINT_RE.search(text)
    return m.group(1) if m else None


def push(code_py: str, slug: str, gpu: bool, internet: bool, dataset: str | None = None,
         kernel_source: list[str] | None = None) -> int:
    """Create a script kernel. `kernel_source` attaches ANOTHER KERNEL'S OUTPUT as an input.

    WHY `kernel_sources` AND NOT A DATASET ROUND TRIP. A chained run needs the previous link's
    checkpoint, and the dataset route is measured to be hostile to it: `kaggle datasets create`
    defaults to `--dir-mode skip` so a staging folder with a subdirectory uploads NOTHING, while
    `--dir-mode zip` uploads and then FLATTENS, and a dataset attached via `dataset_sources` with
    status `ready` was measured NOT to appear at /kaggle/input/<slug> at all. This chain's
    checkpoint is a DIRECTORY (chain_state.pt beside adapter/), so flattening it silently destroys
    the weights while leaving the optimizer state present.

    A kernel's output is a real file tree, so attaching it preserves the directory -- and it costs
    no download to this host and no upload back, which matters on a C: drive this project documents
    as running 85-99 percent full. THAT WAS AN ARGUMENT WHEN THE CHAIN WAS DESIGNED AROUND IT AND IT
    IS NOW A MEASUREMENT (bar amendment 10C, 2026-12-13): glm-cds-chain-smoke-b attached
    glm-cds-chain-smoke-a's output via kernel_sources and found chain_state.pt at
    /kaggle/input/notebooks/emanueleebrahimi/glm-cds-chain-smoke-a/chain_ck with adapter/ intact
    beside it -- proven intact because PeftModel.from_pretrained then loaded weights hashing to the
    digest smoke A recorded on save.

    DO NOT START HARDCODING THAT PATH. One observation of one mount layout is not a contract Kaggle
    has offered, and the kernel side deliberately does NOT rely on the mount path either way: it
    locates chain_state.pt by NAME under the input root and refuses on zero, many, or a missing
    adapter/ beside it. The path above was DISCOVERED by that search, not predicted by it.
    """
    hint = required_dataset(code_py)
    if hint and not dataset:
        print(
            "REFUSE: %s declares DATASET_HINT = %r but this push names no --dataset.\n"
            "        An unnamed dataset mounts as NOTHING, with no error anywhere, so the kernel\n"
            "        refuses on arrival and the slug is burned for a reason knowable right here.\n"
            "        Add: --dataset %s" % (Path(code_py).name, hint, hint)
        )
        return 3
    if hint and dataset and dataset.split("/")[-1] != hint:
        print(
            "WARNING: %s declares DATASET_HINT = %r but --dataset names %r. Proceeding -- a\n"
            "         deliberate substitution is plausible and nothing here has measured otherwise."
            % (Path(code_py).name, hint, dataset)
        )
    api = _api()
    user = api.get_config_value("username") or "emanueleebrahimi"
    kid = f"{user}/{slug}"
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        code_name = Path(code_py).name
        shutil.copyfile(code_py, tdp / code_name)
        meta = {
            "id": kid, "title": slug, "code_file": code_name,
            "language": "python", "kernel_type": "script",
            "is_private": True, "enable_gpu": bool(gpu), "enable_internet": bool(internet),
        }
        if dataset:
            # attach a dataset (e.g. the precomputed GEMME tables) at /kaggle/input/<slug>/
            meta["dataset_sources"] = [dataset if "/" in dataset else f"{user}/{dataset}"]
        if kernel_source:
            meta["kernel_sources"] = [k if "/" in k else f"{user}/{k}" for k in kernel_source]
        if gpu:
            # enable_gpu alone provisions a Tesla P100 (CC 6.0) that Kaggle's current torch (CC 7.0+)
            # cannot run ("no kernel image available"). Pin the T4. See memory
            # reference_kaggle_headless_gpu_kernels.
            meta["machine_shape"] = "NvidiaTeslaT4"
        (tdp / "kernel-metadata.json").write_text(json.dumps(meta, indent=2))
        print(f"pushing {kid} (gpu={gpu} internet={internet}, code={code_name})...")
        res = api.kernels_push(str(tdp))
        # FAIL CLOSED. `kernels_push` does NOT raise on a refused push: it returns an
        # ApiSaveKernelResponse with ref='', url='', versionNumber=0 and the reason in
        # `.error`, and this function used to print the two empty fields and return 0.
        # Measured 2026-10-30: a third concurrent GPU push came back
        # "Maximum batch GPU session count of 2 reached." and reported SUCCESS, after which
        # `status` 404s -- which reads like the recorded wrong-slug trap rather than a job
        # that was never created. A launcher that cannot fail is one whose output cannot be
        # trusted, and the 404 sent the diagnosis to the wrong place for several minutes.
        err = (getattr(res, "error", "") or "").strip()
        ref = (getattr(res, "ref", "") or "").strip()
        if err or not ref:
            print("PUSH REFUSED: " + (err or "empty ref with no error message"),
                  file=sys.stderr)
            if "session count" in err.lower():
                print("  Kaggle allows 2 concurrent BATCH GPU sessions. Wait for one to "
                      "finish (`status <slug>`), then re-push -- nothing was created, so a "
                      "retry is safe and cannot duplicate a run.", file=sys.stderr)
            return 1
        print("push result:", ref, getattr(res, "url", ""))
        print(f"watch: https://www.kaggle.com/code/{kid}")
    return 0


def status(slug: str) -> int:
    api = _api()
    user = api.get_config_value("username") or "emanueleebrahimi"
    st = api.kernels_status(f"{user}/{slug}")
    print("status:", getattr(st, "status", st), "| failureMessage:", getattr(st, "failureMessage", ""))
    return 0


def pull(slug: str, dest: str, pattern: str | None = None) -> int:
    """Download kernel output. `pattern` forwards Kaggle's own `file_pattern` filter.

    `file_pattern` IS A REGEX, NOT A GLOB -- measured 2026-12-13 against a real finished kernel.
    `--pattern 'arm_*.json'` returned the LOG ONLY and not one of the 30 matching files, while
    `--pattern 'arm_.*\.json'` returned all 30 in a single call and an exact filename returns that
    one file. The glob form fails SILENTLY in the worst way: it exits 0 and prints a success line,
    so it reads as "there was nothing to fetch" rather than "your pattern matched nothing". An
    earlier version of this docstring said GLOB and cost 30 one-file-at-a-time calls and an HTTP 429.

    WHY THE FILTER EXISTS, measured rather than anticipated. A kernel's output is whatever it
    left in /kaggle/working, and a kernel that passes `cache_dir=/kaggle/working/hf_cache` to
    `from_pretrained` puts the MODEL there -- for GENERator-v2-prokaryote-1.2b at fp32 that is
    about 4.8 GB of weights filed under "output". `glm_cds_cond_kernel.py` does exactly this
    (its MERGED dir is correctly on /tmp, but HF is not), so a bare pull would download several
    gigabytes of redownloadable weights onto a C: drive this project documents as running at
    85-99% full. The ARTIFACT is the handful of JSONs and the log; the weights are not an
    artifact at all, they are a cache that happens to live in the output directory.

    Prefer `files` to see what is there and `logs` to read the result, then pull by pattern.
    """
    api = _api()
    user = api.get_config_value("username") or "emanueleebrahimi"
    Path(dest).mkdir(parents=True, exist_ok=True)
    if pattern:
        api.kernels_output(f"{user}/{slug}", path=dest, file_pattern=pattern)
        print(f"pulled output of {user}/{slug} matching {pattern!r} -> {dest}")
    else:
        api.kernels_output(f"{user}/{slug}", path=dest)
        print(f"pulled ALL output of {user}/{slug} -> {dest}")
    for p in sorted(Path(dest).iterdir()):
        try:
            mb = p.stat().st_size / 1e6
            print("   %-50s %9.2f MB" % (p.name, mb))
        except OSError:
            print("  ", p.name)
    return 0


def files(slug: str) -> int:
    """List the kernel's output files WITHOUT downloading them, so size is known before cost."""
    api = _api()
    user = api.get_config_value("username") or "emanueleebrahimi"
    res = api.kernels_list_files(f"{user}/{slug}", page_size=200)
    rows = getattr(res, "files", None) or []
    if not rows:
        print(f"no output files listed for {user}/{slug} "
              "(still running, or the kernel wrote nothing)", file=sys.stderr)
        return 1
    total = 0.0
    for f in rows:
        size = getattr(f, "size", None)
        name = getattr(f, "name", getattr(f, "fileName", "?"))
        try:
            mb = float(size) / 1e6
            total += mb
            print("   %-60s %9.2f MB" % (name, mb))
        except (TypeError, ValueError):
            print("   %-60s %9s" % (name, size))
    print("   %-60s %9.2f MB" % ("TOTAL", total))
    return 0


def logs(slug: str, dest: str | None = None) -> int:
    """Fetch only the kernel LOG. This is usually the whole answer and costs kilobytes.

    Every `note(...)` line a kernel emits is printed, so the verdict, the per-arm timings and
    the guard notes are all here. Reaching for this before `pull` is the cheap path.
    """
    api = _api()
    user = api.get_config_value("username") or "emanueleebrahimi"
    text = api.kernels_logs(f"{user}/{slug}")
    if not text:
        print(f"empty log for {user}/{slug} (not started, or no output yet)", file=sys.stderr)
        return 1
    if dest:
        Path(dest).parent.mkdir(parents=True, exist_ok=True)
        Path(dest).write_text(text, encoding="utf-8")
        print(f"wrote {len(text)} chars of log -> {dest}")
    else:
        print(text)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("push"); p.add_argument("code_py"); p.add_argument("slug")
    p.add_argument("--kernel-source", action="append", default=[], metavar="SLUG",
                   help="attach another kernel's OUTPUT as an input (repeatable). Use this to "
                        "chain a checkpoint; it preserves directories, which the dataset route "
                        "does not.")
    p.add_argument("--gpu", action="store_true"); p.add_argument("--no-internet", action="store_true")
    p.add_argument("--dataset", default=None, help="attach a Kaggle dataset slug at /kaggle/input/<slug>/")
    s = sub.add_parser("status"); s.add_argument("slug")
    q = sub.add_parser("pull"); q.add_argument("slug"); q.add_argument("dest")
    q.add_argument("--pattern", default=None,
                   help="Kaggle file_pattern REGEX (not a glob -- 'arm_.*\\.json', never "
                        "'arm_*.json', which matches nothing and still exits 0); "
                        "use it to avoid downloading a model cache "
                        "that the kernel left in /kaggle/working (see pull.__doc__)")
    f = sub.add_parser("files"); f.add_argument("slug")
    g = sub.add_parser("logs"); g.add_argument("slug"); g.add_argument("dest", nargs="?", default=None)
    a = ap.parse_args()
    if a.cmd == "push":
        return push(a.code_py, a.slug, a.gpu, not a.no_internet, a.dataset, a.kernel_source)
    if a.cmd == "status":
        return status(a.slug)
    if a.cmd == "pull":
        return pull(a.slug, a.dest, a.pattern)
    if a.cmd == "files":
        return files(a.slug)
    if a.cmd == "logs":
        return logs(a.slug, a.dest)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
