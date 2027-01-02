"""Drive an EMITTED Kaggle CDS kernel locally, in seconds, with no GPU and no model download.

WHY THIS EXISTS. A sizing probe took FOUR Kaggle submissions to produce ONE measurement. Each cycle
cost 30-70 minutes of wall clock, and all three failures were detectable locally in seconds:

  1. `ModuleNotFoundError` at 33 s -- a rewritten `main()` dropped `unpack()`, the call that puts the
     payload on `sys.path`.
  2. REFUSED at 37 s -- the frame rail read ATG at index 0 of a pair whose CDS starts at index 300,
     reporting 1.4% (the 1/64 chance rate) against the comparator's 80.7%.
  3. REFUSED at 45 s -- the IDENTICAL reading, because the fix for (2) was applied to the sibling
     template and the test written to hold it named the one file that had just been edited.

The amplifier was that NO local execution path existed for these kernels at all. This is that path.

IT DRIVES THE EMITTED FILE, NOT THE TEMPLATE. The artifact under test must be the artifact that
ships: a template cannot reproduce a payload defect, because the payload is what the builder embeds.

WHAT IS STUBBED, AND THE NARROWNESS IS THE WHOLE POINT. A stub that accepts anything proves nothing.
Only the 1.2B model FORWARD and the PEFT wrap are replaced, plus the `pip` calls (see below). The
TOKENIZER IS REAL, loaded from the local HF cache -- a stub tokenizer is the same defect shape as
everything this harness exists to fix. The repo's existing `FakeTok` emits one token per 3 bases and
has no special tokens at all, so it could never surface the BOS mismatch that is the reason Arm A is
blocked. Measured locally under `transformers` 5.14.1: the real `DNAKmerTokenizer` puts a 600 bp pair
at 101 tokens, reproducing the figure the Kaggle run measured.

WHY `pip` IS STUBBED TOO, and this one is a safety property rather than a speed one. The kernels run
`pip uninstall -y -q torchao` and `pip install -q peft` against `sys.executable`. On Kaggle that is a
disposable container. Locally it is THIS PROJECT'S VENV, so an unstubbed dry-run would mutate the
developer's environment as a side effect of a test. `CDS_STUB_MODEL` suppresses both.

EXIT CODES, and the split is load-bearing:
    0  the kernel ran to completion
    3  the kernel REFUSED -- a rail fired. This is a RESULT, not a harness error. Two of the four
       Kaggle runs were correctly stopped by rails, and a harness that reported refusals as crashes
       would train a reader to treat them as noise.
    4  a HARNESS fault -- staging failed, the kernel crashed on something that is not a refusal, or
       a post-run invariant did not hold.

IMPORT PROVENANCE IS CHECKED, and it is not theoretical. `dna_decode` is installed in editable mode
here, so from any cwd `import dna_decode` resolves to the WORKING TREE (measured 2026-12-12). A
dry-run that silently imported the working tree would (a) make defect 1 unreproducible, because the
import succeeds whether or not `unpack()` ran, and (b) test the developer's `corpus.py` rather than
the payload the builder embedded -- so a stale emit would pass locally and fail on Kaggle. The kernel
records where it resolved `dna_decode` from and this driver REFUSES a run that did not load it from
the unpacked payload.

Usage:
    uv run python scripts/kaggle/dryrun_kernel.py scripts/kaggle/glm_cds_sizing_probe_kernel.py
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

EXIT_OK = 0
EXIT_REFUSED = 3
EXIT_HARNESS = 4

#: The eval reference the kernels copy into place by NAME. The real MG1655 is not in this host's
#: refseq cache, so the dry-run stages a SUBSTITUTE under that name. This is plumbing-only and is
#: recorded as such in the result: the dry-run proves the copy path works, never that the biology
#: is right. Do not read any dry-run number as a statement about MG1655.
EVAL_PREFIX = "MG1655_GCF_000005845.2"

REFSEQ_CACHE = ROOT / "data" / "refseq_cache"
HF_CACHE_DEFAULT = "D:/hf_cache"


class HarnessError(RuntimeError):
    """A fault in the harness or its staging -- never a kernel refusal."""


def find_genome_pairs(cache_dir: Path, n: int) -> list[Path]:
    """`n` cached accessions that hold BOTH `genome.fna` and `annotations.gff3`.

    A directory count is not a genome count -- this cache holds 680 entries of which only ~465 carry
    a `genome.fna` at all, so membership is tested by FILE presence, never by listing the directory.
    """
    if not cache_dir.is_dir():
        raise HarnessError(f"refseq cache absent: {cache_dir}")
    out: list[Path] = []
    for d in sorted(cache_dir.iterdir()):
        if not d.is_dir():
            continue
        if (d / "genome.fna").is_file() and (d / "annotations.gff3").is_file():
            out.append(d)
        if len(out) >= n:
            break
    if len(out) < n:
        raise HarnessError(
            f"only {len(out)} of the requested {n} accessions under {cache_dir} hold BOTH "
            "genome.fna and annotations.gff3"
        )
    return out


def stage_input(scratch: Path, n_genomes: int) -> tuple[Path, dict]:
    """Build a fake dataset mount: `<acc>.fna` / `<acc>.gff3` pairs plus the eval reference."""
    src_dir = scratch / "input" / "glm-cds-corpus-genomes"
    src_dir.mkdir(parents=True, exist_ok=True)
    picked = find_genome_pairs(REFSEQ_CACHE, n_genomes)
    species_map = {}
    for d in picked:
        shutil.copyfile(d / "genome.fna", src_dir / f"{d.name}.fna")
        shutil.copyfile(d / "annotations.gff3", src_dir / f"{d.name}.gff3")
        species_map[d.name] = {"species": f"dryrun-substitute-{d.name}"}
    # The eval reference, staged under the name the kernel copies by. Substitute, and labelled.
    shutil.copyfile(picked[0] / "genome.fna", src_dir / f"{EVAL_PREFIX}.fna")
    shutil.copyfile(picked[0] / "annotations.gff3", src_dir / f"{EVAL_PREFIX}.gff3")
    (src_dir / "species_map.json").write_text(json.dumps(species_map, indent=2), encoding="utf-8")
    return src_dir, {
        "n_training_genomes": len(picked),
        "accessions": [d.name for d in picked],
        "eval_reference_is_substitute": True,
        "eval_reference_substituted_from": picked[0].name,
        "eval_reference_note": (
            "the real MG1655 GCF_000005845.2 is not in this host's refseq cache; the dry-run stages "
            "a substitute under that filename to exercise the copy path. Plumbing only."
        ),
    }


def build_env(scratch: Path, src_dir: Path, n_genomes: int, hf_home: str,
              max_steps: int = 24) -> dict:
    """The env overrides. INERT on Kaggle by construction -- the kernel-push API has no env field,
    so `os.environ.get(..., <kaggle default>)` can only ever return its default remotely. Mirrors
    `build_promoteratlas_finetune_kernel.py:258-290`, which records that argument in full."""
    env = dict(os.environ)
    env.update({
        "CDS_OUT": str(scratch / "working"),
        "CDS_INPUT_ROOT": str(scratch / "input"),
        "CDS_MAX_GENOMES": str(n_genomes),
        "CDS_STUB_MODEL": "1",
        # Keep the harness in the SECONDS range. A stubbed run still executes the real STEP_CAP
        # otherwise (verified once at 6792 steps = 108 s), and a dry-run that reaches minutes has
        # become heavy work that belongs off this laptop under the compute-placement rule.
        "CDS_MAX_STEPS": str(max_steps),
        "HF_HOME": hf_home,
        "HF_HUB_OFFLINE": "1",
        "TRANSFORMERS_OFFLINE": "1",
        "PYTHONIOENCODING": "utf-8",
    })
    env.pop("CDS_MIN_CORPUS", None)
    return env


def run_kernel(kernel: Path, env: dict, timeout_s: int) -> tuple[int, str, float]:
    """Execute the emitted kernel as a subprocess.

    A SUBPROCESS, not an in-process import, and deliberately: `unpack()` puts the payload FIRST on
    `sys.path`, which only resolves correctly in a fresh interpreter. In-process, `dna_decode` would
    already sit in `sys.modules` from this driver's own imports and the payload would never be
    consulted -- the exact blindness that makes defect 1 invisible.
    """
    t0 = time.time()
    proc = subprocess.run(
        [sys.executable, str(kernel)],
        cwd=str(kernel.parent), env=env, capture_output=True, text=True,
        encoding="utf-8", errors="replace", timeout=timeout_s,
    )
    return proc.returncode, (proc.stdout or "") + (proc.stderr or ""), time.time() - t0


def _one(work: Path, pattern: str) -> Path | None:
    """The single file matching `pattern`, or None. Filenames differ per kernel
    (`cds_sizing_probe_results.json` vs `cds_cond_results.json`), so they are GLOBBED rather than
    hardcoded -- a hardcoded name is how a harness silently checks nothing."""
    hits = sorted(work.glob(pattern)) if work.is_dir() else []
    return hits[0] if len(hits) == 1 else None


def read_results(scratch: Path) -> dict | None:
    p = _one(scratch / "working", "*results*.json")
    if p is None:
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return None


def check_invariants(scratch: Path, results: dict | None) -> list[str]:
    """Post-run checks the kernel itself cannot make. Returns a list of FAILURES (empty = clean)."""
    fails: list[str] = []
    work = scratch / "working"

    # 1. Import provenance -- the editable-install trap.
    resolved = (results or {}).get("dna_decode_resolved_from")
    if resolved is None:
        fails.append(
            "the kernel did not record `dna_decode_resolved_from`, so this run cannot show it used "
            "the unpacked payload rather than the editable working tree"
        )
    elif str(ROOT / "dna_decode") in str(resolved).replace("/", os.sep):
        fails.append(
            f"dna_decode resolved to the WORKING TREE ({resolved}) instead of the unpacked payload. "
            "A dry-run that imports the working tree cannot reproduce the dropped-unpack() defect "
            "and does not test the payload the builder embedded."
        )

    # 2. The manifest's corpus_bp against the corpus file's real content bytes -- instance 3.
    man_p = _one(work, "*manifest*.json")
    corpus_p = _one(work, "*corpus*.txt")
    if man_p is not None and corpus_p is not None:
        sys.path.insert(0, str(ROOT))
        from dna_decode.glm.corpus import assert_manifest_matches_corpus
        try:
            assert_manifest_matches_corpus(json.loads(man_p.read_text(encoding="utf-8")), corpus_p)
        except ValueError as exc:
            fails.append(f"manifest-vs-corpus: {exc}")
        except Exception as exc:                                    # noqa: BLE001
            # An invariant check that CRASHES is a harness fault and must land inside the declared
            # exit-code contract (0 clean / 3 a rail fired / 4 a harness fault), not escape main()
            # and exit 1 -- a code nothing documents and a caller branching on 3-vs-4 misreads as
            # neither. Narrowing this to ValueError let a TypeError from `int(None)` do exactly
            # that. The failure is still REPORTED, with its type, so a crash is never silence.
            fails.append("manifest-vs-corpus check CRASHED (%s): %s -- this is a harness fault, "
                         "not a verdict about the kernel" % (type(exc).__name__, exc))
    return fails


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("kernel", help="the EMITTED kernel .py (not the template)")
    ap.add_argument("--genomes", type=int, default=3)
    ap.add_argument("--scratch", default=None)
    ap.add_argument("--hf-home", default=os.environ.get("HF_HOME", HF_CACHE_DEFAULT))
    ap.add_argument("--max-steps", type=int, default=24,
                    help="training steps under the stub; keeps the run in seconds")
    ap.add_argument("--timeout", type=int, default=900)
    ap.add_argument("--keep", action="store_true", help="keep the scratch tree for inspection")
    ap.add_argument("--json-out", default=None)
    a = ap.parse_args(argv)

    # WARN -- DO NOT REFUSE -- ON AN ABSENT HF CACHE. HF_CACHE_DEFAULT is "D:/hf_cache" and the
    # child env sets HF_HUB_OFFLINE=1, so on a host where that drive is NOT attached the tokenizer
    # load fails ~20 s in with a HuggingFace *connection* traceback and EXIT_HARNESS. That reads as a
    # broken kernel or a dead network, and it makes the standing "never push a CDS kernel without
    # driving it locally first" rule look un-runnable at its defaults -- the worst failure mode for a
    # mandatory check, because the cheapest way past one that always fails is to stop running it.
    #
    # THIS WARNS RATHER THAN REFUSES, and that correction was forced by measurement, not taste: the
    # first version returned EXIT_HARNESS here and broke 11 tests in tests/test_dryrun_kernel.py,
    # every one of which drives main() with a SYNTHETIC kernel that never loads a tokenizer at all.
    # Refusing assumed every kernel needs HF; the tests proved that false. The diagnosis was the whole
    # value -- printing it above the eventual traceback delivers it without breaking a caller that
    # does not need the cache.
    #
    # The DEFAULT stays "D:/hf_cache": it encodes the standing keep-it-off-C: rule and is correct
    # wherever that disk IS attached. Only the diagnosis is added.
    _hf = Path(a.hf_home)
    if not _hf.is_dir():
        _fb = Path(os.path.expanduser("~/.cache/huggingface"))
        _hint = (f" The usual location on this host EXISTS -- retry with --hf-home \"{_fb}\"."
                 if _fb.is_dir() else
                 " No cache at ~/.cache/huggingface either, so the tokenizer may simply not be"
                 " cached on this host yet.")
        print(f"HARNESS WARNING: --hf-home points at {_hf}, which does NOT exist. The child runs"
              f" with HF_HUB_OFFLINE=1, so ANY tokenizer load will fail with a HuggingFace"
              f" CONNECTION error that looks like a kernel defect rather than a missing cache."
              f"{_hint} Continuing -- a kernel that needs no tokenizer is unaffected.",
              file=sys.stderr)

    kernel = Path(a.kernel).resolve()
    if not kernel.is_file():
        print(f"HARNESS: kernel not found: {kernel}", file=sys.stderr)
        return EXIT_HARNESS
    if "template" in kernel.name:
        print(
            f"HARNESS: {kernel.name} looks like a TEMPLATE. Drive the EMITTED kernel -- a template "
            "carries no payload, so it cannot reproduce a payload defect.", file=sys.stderr)
        return EXIT_HARNESS

    scratch = Path(a.scratch).resolve() if a.scratch else (
        Path(os.environ.get("TEMP", "/tmp")) / f"cds_dryrun_{os.getpid()}")
    record = {"kernel": str(kernel), "scratch": str(scratch), "genomes_requested": a.genomes}

    try:
        if scratch.exists():
            shutil.rmtree(scratch)
        (scratch / "working").mkdir(parents=True, exist_ok=True)
        src_dir, staging = stage_input(scratch, a.genomes)
        record["staging"] = staging
        env = build_env(scratch, src_dir, a.genomes, a.hf_home, a.max_steps)
    except HarnessError as exc:
        print(f"HARNESS: staging failed: {exc}", file=sys.stderr)
        return EXIT_HARNESS

    try:
        rc, output, elapsed = run_kernel(kernel, env, a.timeout)
    except subprocess.TimeoutExpired:
        print(f"HARNESS: kernel exceeded {a.timeout}s. A dry-run that reaches minutes has become "
              "heavy work and belongs off this laptop.", file=sys.stderr)
        return EXIT_HARNESS

    record["kernel_exit"] = rc
    record["wall_seconds"] = round(elapsed, 2)
    print(output)

    results = read_results(scratch)
    record["kernel_status"] = (results or {}).get("status")
    record["results_found"] = results is not None

    fails = check_invariants(scratch, results)
    record["invariant_failures"] = fails

    # FAIL CLOSED ON THE KERNEL'S OWN STATUS, and this was a real fail-open in the first version.
    # The cond kernel's main() CATCHES its exception, records status=ERROR and returns None, so the
    # process exits 0. Branching on the exit code alone reported "VERDICT: OK" for a run that had
    # printed "=== ERROR in 0.0 min ===" two lines earlier. Only COMPLETE is a pass; an absent or
    # unrecognised status cannot confirm completion and is therefore a failure, not a default pass.
    status = (results or {}).get("status")
    if status == "REFUSED":
        record["verdict"] = "REFUSED"
        record["refusal"] = results.get("refusal")
        verdict_code = EXIT_REFUSED
    elif status == "ERROR":
        record["verdict"] = "KERNEL_ERROR"
        record["kernel_error"] = (results.get("error")
                                  or (results.get("traceback") or "")[-600:])
        verdict_code = EXIT_HARNESS
    elif rc != 0:
        record["verdict"] = "KERNEL_ERROR"
        verdict_code = EXIT_HARNESS
    elif results is None:
        record["verdict"] = "NO_RESULTS_WRITTEN"
        verdict_code = EXIT_HARNESS
    elif status != "COMPLETE":
        record["verdict"] = "STATUS_NOT_COMPLETE:%s" % (status,)
        verdict_code = EXIT_HARNESS
    elif fails:
        record["verdict"] = "INVARIANT_FAILED"
        verdict_code = EXIT_HARNESS
    else:
        record["verdict"] = "OK"
        verdict_code = EXIT_OK

    # An invariant failure must never be masked by a refusal -- report both.
    if fails:
        print("\n=== HARNESS INVARIANT FAILURES ===", file=sys.stderr)
        for f in fails:
            print("  FAIL: " + f, file=sys.stderr)

    print(f"\n=== DRY-RUN VERDICT: {record['verdict']} "
          f"(kernel exit {rc}, {record['wall_seconds']}s) ===")

    if a.json_out:
        Path(a.json_out).write_text(json.dumps(record, indent=2), encoding="utf-8")
    if not a.keep:
        shutil.rmtree(scratch, ignore_errors=True)
    else:
        print(f"scratch kept at {scratch}")
    return verdict_code


if __name__ == "__main__":
    raise SystemExit(main())
