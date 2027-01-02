"""MEASURE random-access read throughput from an attached Kaggle dataset mount.

WHY THIS EXISTS. The regulatory data path's adequacy rests entirely on arithmetic: 9.27 MiB per
example at 1,028.3 ms/step gives a 9.01 MiB/s single-example requirement, and sequential gcsfuse
plainly exceeds that. RANDOM access over a large store is the untested axis, so a sequential probe
would pass and teach nothing. Step 4 of
plans/Build_The_Metric_And_Its_Frozen_Bar_Before_Any_Regulatory_Model_Plan exists to produce the
first real figure.

CORRECTION, 2026-11-28 -- THIS FILE PREVIOUSLY HAD NO PROBE. It shipped on 2026-11-26 as 60 lines
of pure helpers whose docstring promised "plus a manual Kaggle random-read-throughput probe". There
was no runner, no file read and no timing code: `probe_record()` took the measured throughput as an
ARGUMENT. Three records (a conformance memo, an Action-Log row, a resume warning) called Step 4
"built but never run"; the honest statement was that its measurement half was never built. A
docstring is not an implementation.

CPU-ONLY ON PURPOSE. Reading bytes needs no accelerator and the weekly GPU allowance is 30 h.

WHAT THE MEASUREMENT IS CAREFUL ABOUT, because each of these would flatter the number:

  * PAGE CACHE. Every span is read EXACTLY ONCE -- no offset is ever revisited. A re-read is served
    from RAM at memory speed and would report the page cache, not the mount. `plan_random_spans`
    returns non-overlapping spans and the runner asserts it never repeats one.
  * SMALL FILES. A span must fit inside one file, so files below the chunk size are excluded and
    counted. The workload being modelled is a 9.27 MiB span inside a large bigWig, not a whole
    small file.
  * A WARM FIRST PASS. Distinct cold offsets across a store far larger than session RAM cannot be
    cached in advance, which is why the probe wants a mount of many GiB rather than many MiB.
  * ONE LUCKY SAMPLE. The headline is the MEDIAN per-span rate with a p10 beside it, because a
    training step is blocked by the slow reads, not the average one.
  * CALLING IT GCSFUSE WITHOUT CHECKING. The filesystem type is read from /proc/mounts and reported
    verbatim. If it does not say gcsfuse, the record does not either.
  * A SEQUENTIAL CONTROL. One sequential pass runs in the same kernel, so the random figure is read
    against its own session's sequential figure rather than against the arithmetic alone.

UNITS -- A REAL DEFECT FIXED HERE BEFORE ANY NUMBER EXISTED. The two thresholds arrived in different
units and the first version compared them as if they were one. The 9.01 figure is binary (9.27 MiB
at 1,028.3 ms). The TF-ChIP-inclusive figure is decimal: the technical plan writes "131.3 MB/s",
derived from a ~14,180 GB substrate. A decimal MB/s is 2**20/10**6 = 1.0486x a MiB/s, so 131.3 MB/s
is 125.22 MiB/s -- and the old constant named it `TF_CHIP_MIB_PER_S = 131.3`, placing the
marginal/comfortable boundary 4.9% too high. Everything below is MiB/s, converted at the source.
Nothing frozen referenced either threshold (the acceptance bar names neither), and the probe had
never run, so no published figure moves.
"""
from __future__ import annotations

import json
import os
import random
import shutil
import time
from pathlib import Path

MIB = 1024**2
MB = 10**6

# Binary at the source: 9.27 MiB per example at 1,028.3 ms/step, batch 1.
SINGLE_EXAMPLE_MIB_PER_S = 9.01

# Decimal at the source: the technical plan's "131.3 MB/s", from a ~14,180 GB TF-ChIP-inclusive
# substrate. Converted once, here, so no comparison mixes unit systems.
TF_CHIP_MB_PER_S = 131.3
TF_CHIP_MIB_PER_S = TF_CHIP_MB_PER_S * MB / MIB  # 125.22

# The realistic per-example size the requirement was derived from.
CHUNK_BYTES = int(9.27 * MIB)


class NoDatasetMountError(RuntimeError):
    """Raised when no nested dataset mount exists under the input base.

    REFUSING IS THE POINT. `shutil.disk_usage("/kaggle/input")` reports the ~20 GiB loop device
    backing that DIRECTORY, while each attached dataset is mounted separately beneath it. Reading
    the parent produced a false 19.52 GiB cap once already. A probe that returned zero here would
    be indistinguishable from a mount that is genuinely slow.
    """


class InsufficientDistinctBytesError(RuntimeError):
    """Raised when the mount cannot supply the requested spans without reusing bytes.

    A probe that silently fell back to re-reading would measure the page cache and report it as
    mount throughput -- the single most flattering failure available to it.
    """


def required_mibs(ms_per_step: float, bytes_per_example: int) -> float:
    """The sustained MiB/s a training step of this shape demands."""
    if ms_per_step <= 0:
        raise ValueError("ms_per_step must be positive")
    if bytes_per_example <= 0:
        raise ValueError("bytes_per_example must be positive")
    seconds_per_example = ms_per_step / 1000.0
    return (bytes_per_example / MIB) / seconds_per_example


def classify_read_throughput(measured_mibs: float) -> str:
    """Three-way verdict. A reported mount capacity is not a throughput claim."""
    if not measured_mibs >= 0:
        raise ValueError("measured throughput must be finite and non-negative")
    if measured_mibs < SINGLE_EXAMPLE_MIB_PER_S:
        return "binding"
    if measured_mibs < TF_CHIP_MIB_PER_S:
        return "marginal"
    return "comfortable"


def mount_fstype(path: str, proc_mounts_text: str) -> str:
    """The filesystem type /proc/mounts records for the longest matching mount point.

    Pure so it is testable off-host. Returns 'unknown' rather than guessing, because labelling a
    measurement 'gcsfuse' on no evidence is the kind of claim this project retracts.
    """
    best_point, best_type = "", "unknown"
    target = str(path).rstrip("/") or "/"
    for line in proc_mounts_text.splitlines():
        fields = line.split()
        if len(fields) < 3:
            continue
        point, fstype = fields[1], fields[2]
        norm = point.rstrip("/") or "/"
        if (target == norm or target.startswith(norm + "/")) and len(norm) >= len(best_point):
            best_point, best_type = norm, fstype
    return best_type


def plan_random_spans(file_sizes, chunk_bytes, n_spans, rng):
    """Choose `n_spans` NON-OVERLAPPING (path, offset) spans, each wholly inside one file.

    `file_sizes` maps path -> size in bytes. Files smaller than `chunk_bytes` are excluded, so every
    span models a seek into a large file rather than a whole-file read. Raises rather than reuse
    bytes: see InsufficientDistinctBytesError.
    """
    if chunk_bytes <= 0:
        raise ValueError("chunk_bytes must be positive")
    if n_spans <= 0:
        raise ValueError("n_spans must be positive")

    eligible = {p: s for p, s in file_sizes.items() if s >= chunk_bytes}
    if not eligible:
        raise InsufficientDistinctBytesError(
            "no file is at least {} bytes; largest is {}".format(
                chunk_bytes, max(file_sizes.values(), default=0)
            )
        )
    capacity = sum(s // chunk_bytes for s in eligible.values())
    if capacity < n_spans:
        raise InsufficientDistinctBytesError(
            "mount supplies only {} non-overlapping {}-byte spans; {} requested. Reading a span "
            "twice would measure the page cache.".format(capacity, chunk_bytes, n_spans)
        )

    # Enumerate every disjoint slot, then sample slots without replacement. Sampling slots (rather
    # than raw offsets) makes non-overlap structural instead of something to check for afterwards.
    slots = [
        (path, idx * chunk_bytes)
        for path, size in sorted(eligible.items())
        for idx in range(size // chunk_bytes)
    ]
    return rng.sample(slots, n_spans)


def find_nested_mounts(base: str = "/kaggle/input"):
    """Every separately-mounted dataset beneath `base`, with its free space and filesystem type."""
    base_path = Path(base)
    if not base_path.is_dir():
        return {}
    try:
        proc_mounts = Path("/proc/mounts").read_text(encoding="utf-8")
    except OSError:
        proc_mounts = ""
    out = {}
    for root, dirs, _ in os.walk(base):
        path = Path(root)
        if os.path.ismount(root) and path != base_path:
            row = {"fstype": mount_fstype(root, proc_mounts)}
            try:
                usage = shutil.disk_usage(root)
                row["free_gib"] = round(usage.free / 1024**3, 2)
                row["writable"] = os.access(root, os.W_OK)
            except OSError as exc:
                row["error"] = str(exc)
            out[str(path)] = row
            dirs[:] = []
    return out


def require_nested_mounts(base: str = "/kaggle/input"):
    """`find_nested_mounts`, but REFUSING on an empty result instead of reporting nothing."""
    mounts = find_nested_mounts(base)
    if not mounts:
        raise NoDatasetMountError(
            "no nested dataset mount under {}. Reading that directory's own device reports the "
            "~20 GiB loop backing it, not the attached data -- which manufactured a false "
            "19.52 GiB cap once already. Attach a dataset before probing.".format(base)
        )
    return mounts


def summarize_rates(rates):
    """Median, p10 and mean of per-span MiB/s. The median is the headline; p10 is the straggler."""
    if not rates:
        raise ValueError("no rates measured")
    ordered = sorted(rates)
    n = len(ordered)
    mid = n // 2
    median = ordered[mid] if n % 2 else (ordered[mid - 1] + ordered[mid]) / 2.0
    p10_index = max(0, int(round(0.10 * (n - 1))))
    return {
        "n_spans": n,
        "median_mibs": round(median, 4),
        "p10_mibs": round(ordered[p10_index], 4),
        "mean_mibs": round(sum(ordered) / n, 4),
        "min_mibs": round(ordered[0], 4),
        "max_mibs": round(ordered[-1], 4),
    }


def is_gcsfuse(fstype: str) -> bool:
    """Whether an fstype string names gcsfuse.

    Linux reports a FUSE filesystem in its namespaced form, so a real gcsfuse mount shows as
    `fuse.gcsfuse`, not `gcsfuse`. The 2026-11-28 run measured exactly that and the strict `==`
    check it then used emitted "the record does not claim gcsfuse" about a mount that WAS gcsfuse --
    an under-claim. Both spellings count; anything else does not, because the point of reading
    /proc/mounts is to avoid asserting the transport on no evidence.
    """
    return fstype in ("gcsfuse", "fuse.gcsfuse")


def probe_record(measured_mibs: float, mount_name: str) -> dict:
    """The verdict record. `measured_mibs` is the MEDIAN per-span random rate."""
    return {
        "record": "gcsfuse-random-read-probe-v1",
        "mount": mount_name,
        "measured_mibs": round(measured_mibs, 4),
        "required_mibs_single_example": SINGLE_EXAMPLE_MIB_PER_S,
        "reference_mibs_tf_chip_inclusive": round(TF_CHIP_MIB_PER_S, 4),
        "reference_source_mb_per_s": TF_CHIP_MB_PER_S,
        "verdict": classify_read_throughput(measured_mibs),
    }


# ---------------------------------------------------------------------------------------------
# The live kernel run. Everything above is pure and offline-testable; nothing below runs on import.
# ---------------------------------------------------------------------------------------------

def _enumerate_files(mount, limit=20000):
    sizes, skipped_small, errors = {}, 0, 0
    for root, _dirs, files in os.walk(mount):
        for name in files:
            full = os.path.join(root, name)
            try:
                size = os.path.getsize(full)
            except OSError:
                errors += 1
                continue
            if size < CHUNK_BYTES:
                skipped_small += 1
                continue
            sizes[full] = size
            if len(sizes) >= limit:
                return sizes, skipped_small, errors
    return sizes, skipped_small, errors


def _read_span(path, offset, nbytes):
    """Read exactly one span, timing only the read. Returns (bytes_read, seconds)."""
    with open(path, "rb") as fh:
        fh.seek(offset)
        start = time.perf_counter()
        got = 0
        remaining = nbytes
        while remaining > 0:
            block = fh.read(min(remaining, 4 * MIB))
            if not block:
                break
            got += len(block)
            remaining -= len(block)
        return got, time.perf_counter() - start


def main(base="/kaggle/input", n_spans=40, seed=20261128):
    out = {
        "record": "gcsfuse-random-read-probe-run-v1",
        "measured_on": time.strftime("%Y-%m-%d"),
        "chunk_bytes": CHUNK_BYTES,
        "chunk_mib": round(CHUNK_BYTES / MIB, 4),
        "requested_spans": n_spans,
        "seed": seed,
        "notes": [],
    }

    mounts = require_nested_mounts(base)          # REFUSES rather than reporting zero
    out["dataset_mounts"] = mounts
    mount = max(mounts, key=lambda m: mounts[m].get("free_gib", 0))
    out["probed_mount"] = mount
    out["probed_mount_fstype"] = mounts[mount].get("fstype", "unknown")
    out["probed_mount_is_gcsfuse"] = is_gcsfuse(out["probed_mount_fstype"])
    if not out["probed_mount_is_gcsfuse"]:
        out["notes"].append(
            "mount fstype is {!r}, which is neither 'gcsfuse' nor 'fuse.gcsfuse' -- the figure is "
            "this mount's, and the record does not claim gcsfuse.".format(
                out["probed_mount_fstype"]
            )
        )

    sizes, skipped_small, stat_errors = _enumerate_files(mount)
    out["files_eligible"] = len(sizes)
    out["files_skipped_below_chunk"] = skipped_small
    out["files_stat_errors"] = stat_errors
    out["eligible_bytes"] = sum(sizes.values())
    out["eligible_gib"] = round(sum(sizes.values()) / 1024**3, 2)

    rng = random.Random(seed)
    spans = plan_random_spans(sizes, CHUNK_BYTES, n_spans, rng)   # REFUSES on byte reuse
    assert len(set(spans)) == len(spans), "planner returned a repeated span"

    # RANDOM pass. Each span is touched exactly once, so no read is served from the page cache.
    rates, short_reads = [], 0
    wall_start = time.perf_counter()
    total_bytes = 0
    for path, offset in spans:
        got, seconds = _read_span(path, offset, CHUNK_BYTES)
        if got < CHUNK_BYTES:
            short_reads += 1
            continue
        total_bytes += got
        if seconds > 0:
            rates.append((got / MIB) / seconds)
    wall = time.perf_counter() - wall_start

    out["short_reads"] = short_reads
    out["random"] = summarize_rates(rates)
    out["random"]["sustained_mibs_over_wall_clock"] = (
        round((total_bytes / MIB) / wall, 4) if wall > 0 else None
    )
    out["random"]["wall_seconds"] = round(wall, 3)
    out["random"]["distinct_mib_read"] = round(total_bytes / MIB, 2)

    # SEQUENTIAL control, in the same kernel, on files the random pass never touched -- so the
    # control is cold too and the two figures are comparable.
    touched = set(p for p, _ in spans)
    control_files = [p for p in sorted(sizes) if p not in touched][:8]
    if control_files:
        seq_rates, seq_bytes = [], 0
        seq_start = time.perf_counter()
        for path in control_files:
            got, seconds = _read_span(path, 0, CHUNK_BYTES)
            seq_bytes += got
            if seconds > 0 and got:
                seq_rates.append((got / MIB) / seconds)
        seq_wall = time.perf_counter() - seq_start
        if seq_rates:
            out["sequential_control"] = summarize_rates(seq_rates)
            out["sequential_control"]["sustained_mibs_over_wall_clock"] = (
                round((seq_bytes / MIB) / seq_wall, 4) if seq_wall > 0 else None
            )
    else:
        out["notes"].append("no untouched file left for the sequential control; control skipped.")

    out["verdict_record"] = probe_record(out["random"]["median_mibs"], mount)
    out["verdict"] = out["verdict_record"]["verdict"]
    out["notes"].append(
        "The verdict keys off the MEDIAN per-span random rate. A reported mount capacity is not a "
        "throughput claim, and this measures ONE session on ONE mount."
    )
    return out


if __name__ == "__main__":
    try:
        record = main()
    except (NoDatasetMountError, InsufficientDistinctBytesError) as exc:
        record = {
            "record": "gcsfuse-random-read-probe-run-v1",
            "measured_on": time.strftime("%Y-%m-%d"),
            "verdict": "refused",
            "refusal": type(exc).__name__,
            "reason": str(exc),
        }
    print(json.dumps(record, indent=2))
    try:
        with open("/kaggle/working/gcsfuse_random_read_probe.json", "w", encoding="utf-8") as fh:
            json.dump(record, fh, indent=2)
    except OSError as exc:
        print("could not write artifact: {}".format(exc))
