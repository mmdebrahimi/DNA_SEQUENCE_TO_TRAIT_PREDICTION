"""r2 of the gcsfuse read probe: fix what r1's two weaker readings could not support.

WHY r2 EXISTS. r1 (2026-11-28, wiki/gcsfuse_random_read_probe_2026-11-28.json) measured one real
thing well -- single-stream random-access throughput at 9.27 MiB spans, median 27.4907 MiB/s -- and
then drew two readings its design could not carry.

  * r1's "sequential control" read 9.27 MiB at offset 0 of eight files. That is the SAME operation as
    the random pass with a different start offset, so the 0.75x ratio compared start offsets at n=8.
    It said nothing about sequential STREAMING throughput. r2 streams whole files front to back.
  * r1 was ONE reader thread, so it could not speak to whether the mount sustains a higher aggregate
    rate under concurrency -- which is exactly what the TF-ChIP-inclusive comparison turns on. r2
    runs 1, 4 and 8 threads.
  * r1's pass lasted 14.278 s. "Sustained" deserves longer, so r2 runs minutes of distinct spans.
  * r1 timed only the read() loop, excluding open(). On a FUSE mount an open is a round trip, and a
    training loop pays it per example. r2 times open-to-last-byte.

WHAT THE REFERENCE FIGURES ACTUALLY ARE, verified arithmetically rather than inherited as prose.
14,180 GB / 30 h = 131.30 MB/s and 505 GB / 30 h = 4.68 MB/s, both exact against the technical
plan's quoted 131.3 and ~4.7. So they are NOT per-step requirements: they are the rate needed to make
ONE PASS over the substrate per weekly 30 h GPU allowance. That reframing matters -- it is a question
about aggregate bandwidth over a week, which is why single-stream throughput was the wrong instrument
for it and why r2 measures concurrency.

Everything is reported in BOTH MiB/s and MB/s, because the 9.01 requirement is binary (9.27 MiB at
1,028.3 ms) while the 131.30 / 4.68 references are decimal (GB over hours). r1 shipped a constant
named TF_CHIP_MIB_PER_S holding a decimal MB/s value; that is fixed here and in r1's module.

CPU-only. Free tier. Self-contained, because a Kaggle script kernel uploads exactly one file.
"""
import json
import os
import random
import shutil
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

MIB = 1024**2
MB = 10**6
CHUNK_BYTES = int(9.27 * MIB)

SINGLE_EXAMPLE_MIB_PER_S = 9.01          # binary, from 9.27 MiB at 1,028.3 ms
TF_CHIP_SUBSTRATE_GB = 14180             # decimal GB
NO_TF_CHIP_SUBSTRATE_GB = 505            # decimal GB
WEEKLY_GPU_HOURS = 30

RANDOM_SPANS = 300                       # ~2.7 GiB of distinct bytes per thread-count
SEQ_FILES = 6                            # whole files streamed front to back
THREAD_COUNTS = (1, 4, 8)


def one_pass_mb_per_s(substrate_gb, hours=WEEKLY_GPU_HOURS):
    """The rate needed to read `substrate_gb` once within `hours`. Decimal, as the sources are."""
    return substrate_gb * 1000.0 / (hours * 3600.0)


def mibs_to_mbs(mibs):
    return mibs * MIB / MB


def summarize(rates):
    if not rates:
        return None
    o = sorted(rates)
    n = len(o)
    mid = n // 2
    median = o[mid] if n % 2 else (o[mid - 1] + o[mid]) / 2.0
    return {
        "n": n,
        "median_mibs": round(median, 4),
        "p10_mibs": round(o[max(0, int(round(0.10 * (n - 1))))], 4),
        "mean_mibs": round(sum(o) / n, 4),
        "min_mibs": round(o[0], 4),
        "max_mibs": round(o[-1], 4),
    }


def is_gcsfuse(fstype):
    """Linux reports a FUSE filesystem namespaced, so a real gcsfuse mount reads `fuse.gcsfuse`."""
    return fstype in ("gcsfuse", "fuse.gcsfuse")


def mount_fstype(path, proc_mounts_text):
    best_point, best_type = "", "unknown"
    target = str(path).rstrip("/") or "/"
    for line in proc_mounts_text.splitlines():
        f = line.split()
        if len(f) < 3:
            continue
        norm = f[1].rstrip("/") or "/"
        if (target == norm or target.startswith(norm + "/")) and len(norm) >= len(best_point):
            best_point, best_type = norm, f[2]
    return best_type


def find_mounts(base="/kaggle/input"):
    bp = Path(base)
    if not bp.is_dir():
        return {}
    try:
        pm = Path("/proc/mounts").read_text(encoding="utf-8")
    except OSError:
        pm = ""
    out = {}
    for root, dirs, _ in os.walk(base):
        if os.path.ismount(root) and Path(root) != bp:
            row = {"fstype": mount_fstype(root, pm)}
            try:
                row["free_gib"] = round(shutil.disk_usage(root).free / 1024**3, 2)
            except OSError as e:
                row["error"] = str(e)
            out[root] = row
            dirs[:] = []
    return out


def read_span_timed(path, offset, nbytes):
    """Time open-to-last-byte. On FUSE an open is a round trip and a training loop pays it."""
    start = time.perf_counter()
    got = 0
    with open(path, "rb") as fh:
        if offset:
            fh.seek(offset)
        remaining = nbytes
        while remaining > 0:
            b = fh.read(min(remaining, 4 * MIB))
            if not b:
                break
            got += len(b)
            remaining -= len(b)
    return got, time.perf_counter() - start


def stream_whole_file(path):
    """A TRUE sequential read: front to back, 4 MiB at a time, open included."""
    start = time.perf_counter()
    got = 0
    with open(path, "rb") as fh:
        while True:
            b = fh.read(4 * MIB)
            if not b:
                break
            got += len(b)
    return got, time.perf_counter() - start


def plan_spans(sizes, chunk, n, rng):
    eligible = {p: s for p, s in sizes.items() if s >= chunk}
    slots = [(p, i * chunk) for p, s in sorted(eligible.items()) for i in range(s // chunk)]
    if len(slots) < n:
        raise RuntimeError(
            "mount supplies %d disjoint %d-byte spans, %d requested; re-reading one would measure "
            "the page cache" % (len(slots), chunk, n)
        )
    return rng.sample(slots, n)


def main():
    out = {
        "record": "gcsfuse-read-probe-r2-v1",
        "supersedes_readings_of": "wiki/gcsfuse_random_read_probe_2026-11-28.json",
        "measured_on": time.strftime("%Y-%m-%d"),
        "chunk_mib": round(CHUNK_BYTES / MIB, 4),
        "notes": [],
        "reference_rates_mb_per_s": {
            "tf_chip_inclusive_one_pass_per_30h": round(one_pass_mb_per_s(TF_CHIP_SUBSTRATE_GB), 2),
            "without_tf_chip_one_pass_per_30h": round(one_pass_mb_per_s(NO_TF_CHIP_SUBSTRATE_GB), 2),
            "derivation": "substrate_GB * 1000 / (30 * 3600). These are ONE-PASS-PER-WEEKLY-ALLOWANCE "
                          "rates, not per-step requirements -- which is why aggregate concurrency, "
                          "not single-stream throughput, is the instrument that speaks to them.",
        },
        "single_example_requirement_mibs": SINGLE_EXAMPLE_MIB_PER_S,
    }

    mounts = find_mounts()
    if not mounts:
        raise RuntimeError("no nested dataset mount under /kaggle/input; refusing rather than "
                           "reporting zero (reading the parent's own device gave a false cap once)")
    out["dataset_mounts"] = mounts
    mount = max(mounts, key=lambda m: mounts[m].get("free_gib", 0))
    out["probed_mount"] = mount
    fstype = mounts[mount].get("fstype", "unknown")
    out["probed_mount_fstype"] = fstype
    out["probed_mount_is_gcsfuse"] = is_gcsfuse(fstype)
    if not out["probed_mount_is_gcsfuse"]:
        out["notes"].append("fstype %r is neither gcsfuse nor fuse.gcsfuse; the record does not "
                            "claim gcsfuse." % fstype)

    sizes, small = {}, 0
    for root, _d, files in os.walk(mount):
        for name in files:
            full = os.path.join(root, name)
            try:
                s = os.path.getsize(full)
            except OSError:
                continue
            if s < CHUNK_BYTES:
                small += 1
                continue
            sizes[full] = s
    out["files_eligible"] = len(sizes)
    out["files_skipped_below_chunk"] = small
    out["eligible_gib"] = round(sum(sizes.values()) / 1024**3, 2)

    # ---- RANDOM, at 1 / 4 / 8 threads. Every span distinct ACROSS ALL thread counts, so no
    # ---- later pass can be served from a cache the earlier one warmed.
    rng = random.Random(20261129)
    total_needed = RANDOM_SPANS * len(THREAD_COUNTS)
    all_spans = plan_spans(sizes, CHUNK_BYTES, total_needed, rng)
    assert len(set(all_spans)) == len(all_spans)

    out["random_by_threads"] = {}
    cursor = 0
    for nt in THREAD_COUNTS:
        spans = all_spans[cursor:cursor + RANDOM_SPANS]
        cursor += RANDOM_SPANS
        wall0 = time.perf_counter()
        results = []
        if nt == 1:
            for p, o in spans:
                results.append(read_span_timed(p, o, CHUNK_BYTES))
        else:
            with ThreadPoolExecutor(max_workers=nt) as ex:
                results = list(ex.map(lambda so: read_span_timed(so[0], so[1], CHUNK_BYTES), spans))
        wall = time.perf_counter() - wall0
        good = [(g, s) for g, s in results if g == CHUNK_BYTES and s > 0]
        total = sum(g for g, _ in good)
        per_span = [(g / MIB) / s for g, s in good]
        row = summarize(per_span) or {}
        row["short_reads"] = len(results) - len(good)
        row["wall_seconds"] = round(wall, 3)
        row["distinct_mib_read"] = round(total / MIB, 2)
        agg = (total / MIB) / wall if wall > 0 else 0.0
        row["aggregate_mibs"] = round(agg, 4)
        row["aggregate_mbs"] = round(mibs_to_mbs(agg), 4)
        out["random_by_threads"][str(nt)] = row

    # ---- TRUE SEQUENTIAL: whole untouched files streamed front to back.
    touched = set(p for p, _ in all_spans)
    seq_files = [p for p in sorted(sizes) if p not in touched][:SEQ_FILES]
    if seq_files:
        wall0 = time.perf_counter()
        res = [stream_whole_file(p) for p in seq_files]
        wall = time.perf_counter() - wall0
        total = sum(g for g, _ in res)
        per_file = [(g / MIB) / s for g, s in res if s > 0 and g]
        row = summarize(per_file) or {}
        row["n_files"] = len(seq_files)
        row["wall_seconds"] = round(wall, 3)
        row["streamed_mib"] = round(total / MIB, 2)
        agg = (total / MIB) / wall if wall > 0 else 0.0
        row["aggregate_mibs"] = round(agg, 4)
        row["aggregate_mbs"] = round(mibs_to_mbs(agg), 4)
        out["sequential_whole_file"] = row
    else:
        out["notes"].append("no untouched file left for the sequential pass; it was SKIPPED, which is "
                            "an absent measurement and not a zero.")

    # ---- The readings, computed rather than asserted.
    r1 = out["random_by_threads"].get("1", {})
    best = max(out["random_by_threads"].values(), key=lambda r: r.get("aggregate_mibs", 0))
    best_nt = [k for k, v in out["random_by_threads"].items()
               if v.get("aggregate_mibs") == best.get("aggregate_mibs")][0]
    seq = out.get("sequential_whole_file")
    tf = out["reference_rates_mb_per_s"]["tf_chip_inclusive_one_pass_per_30h"]
    notf = out["reference_rates_mb_per_s"]["without_tf_chip_one_pass_per_30h"]

    out["readings"] = {
        "single_example_requirement": "single-stream random median %.4f MiB/s against %.2f required = "
                                      "%.2fx" % (r1.get("median_mibs", 0), SINGLE_EXAMPLE_MIB_PER_S,
                                                 r1.get("median_mibs", 0) / SINGLE_EXAMPLE_MIB_PER_S),
        "concurrency_scaling": "aggregate random MiB/s by thread count: " + ", ".join(
            "%s thread(s) %.4f" % (k, v.get("aggregate_mibs", 0))
            for k, v in sorted(out["random_by_threads"].items(), key=lambda kv: int(kv[0]))),
        "best_aggregate": "%s thread(s) at %.4f MiB/s = %.2f MB/s" % (
            best_nt, best.get("aggregate_mibs", 0), best.get("aggregate_mbs", 0)),
        "random_vs_TRUE_sequential": (
            "random aggregate %.4f MiB/s against whole-file sequential aggregate %.4f MiB/s = %.3fx"
            % (best.get("aggregate_mibs", 0), seq["aggregate_mibs"],
               best.get("aggregate_mibs", 0) / seq["aggregate_mibs"])
            if seq and seq.get("aggregate_mibs") else "sequential pass skipped; ratio NOT computed"),
        "one_pass_per_allowance": (
            "best aggregate %.2f MB/s vs %.2f MB/s needed for one TF-ChIP-inclusive pass per 30 h "
            "(%.2f passes) and %.2f MB/s without TF ChIP (%.2f passes)"
            % (best.get("aggregate_mbs", 0), tf, best.get("aggregate_mbs", 0) / tf,
               notf, best.get("aggregate_mbs", 0) / notf)),
    }
    out["honest_limits"] = [
        "ONE session, ONE mount. Not a distribution over sessions, regions or times of day.",
        "Substrate is a Wikipedia parquet dataset, NOT ENCODE bigWigs: the gcsfuse path and mount type "
        "transfer, the file-size distribution does not.",
        "Every span distinct across all thread counts, so nothing was served from a cache an earlier "
        "pass warmed -- which also makes these cold-read figures, the worst case.",
        "Thread scaling here is a property of this mount and this session's CPU allocation; it is not "
        "a promise about a different instance type.",
        "The one-pass-per-allowance comparison assumes the whole substrate must be read once per "
        "weekly allowance. A design that caches a binned tensor reads the bigWigs ONCE, ever, which "
        "is a different and much weaker requirement.",
    ]
    return out


if __name__ == "__main__":
    try:
        rec = main()
    except Exception as exc:   # refuse loudly; a zero here would read as a slow mount
        rec = {"record": "gcsfuse-read-probe-r2-v1", "verdict": "refused",
               "refusal": type(exc).__name__, "reason": str(exc),
               "measured_on": time.strftime("%Y-%m-%d")}
    print(json.dumps(rec, indent=2))
    try:
        with open("/kaggle/working/gcsfuse_read_probe_r2.json", "w", encoding="utf-8") as fh:
            json.dump(rec, fh, indent=2)
    except OSError as exc:
        print("could not write artifact: %s" % exc)
