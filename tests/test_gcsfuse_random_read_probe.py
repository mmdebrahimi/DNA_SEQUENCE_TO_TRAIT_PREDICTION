"""Offline tests for the random-read probe. No test performs I/O against a real mount.

The refusal tests below are the ones the technical plan contracted and the 2026-11-26 version did
not have: "The probe refuses, rather than reporting zero, when no nested dataset mount is found."
A probe that returns zero on a missing mount is indistinguishable from a mount that is genuinely
slow, which is the trap that already manufactured a false 19.52 GiB cap once.
"""
from __future__ import annotations

import random

import pytest

from scripts.kaggle.gcsfuse_random_read_probe import (
    CHUNK_BYTES,
    MIB,
    SINGLE_EXAMPLE_MIB_PER_S,
    TF_CHIP_MB_PER_S,
    TF_CHIP_MIB_PER_S,
    InsufficientDistinctBytesError,
    NoDatasetMountError,
    classify_read_throughput,
    mount_fstype,
    plan_random_spans,
    probe_record,
    required_mibs,
    require_nested_mounts,
    summarize_rates,
)


def test_required_mibs_is_pinned():
    got = required_mibs(1028.3, int(9.27 * MIB))
    assert abs(got - 9.010) < 0.02


def test_verdict_boundaries():
    assert classify_read_throughput(SINGLE_EXAMPLE_MIB_PER_S - 0.01) == "binding"
    assert classify_read_throughput(SINGLE_EXAMPLE_MIB_PER_S) == "marginal"
    assert classify_read_throughput(131.3) == "comfortable"


def test_the_tf_chip_threshold_is_converted_from_decimal_MB_to_binary_MiB():
    """The two thresholds arrive in DIFFERENT unit systems and must not be compared as one.

    9.01 is binary (9.27 MiB at 1,028.3 ms). The TF-ChIP figure is decimal MB/s, derived from a
    ~14,180 GB substrate. Treating 131.3 MB/s as 131.3 MiB/s put the marginal/comfortable boundary
    4.9% too high, so a mount between the two readings would have been graded `marginal` when the
    sourced requirement says `comfortable`.
    """
    assert TF_CHIP_MB_PER_S == 131.3
    assert abs(TF_CHIP_MIB_PER_S - 125.2174) < 0.01
    assert TF_CHIP_MIB_PER_S < TF_CHIP_MB_PER_S, "a MiB/s figure must be numerically smaller"
    # The band the conflation mis-graded: above the true boundary, below the mislabelled one.
    assert classify_read_throughput(127.0) == "comfortable"


def test_probe_record_names_the_mount_and_axis():
    record = probe_record(20.0, "/kaggle/input/example")
    assert record["verdict"] == "marginal"
    assert record["mount"] == "/kaggle/input/example"
    assert record["record"] == "gcsfuse-random-read-probe-v1"


def test_probe_record_carries_BOTH_unit_readings_of_the_reference():
    """So a reader cannot mistake which unit system the threshold came in."""
    record = probe_record(20.0, "/m")
    assert record["reference_source_mb_per_s"] == 131.3
    assert abs(record["reference_mibs_tf_chip_inclusive"] - 125.2174) < 0.01


# --- the contracted refusals -------------------------------------------------------------------

def test_require_nested_mounts_REFUSES_when_no_mount_is_found(tmp_path):
    """The contracted test. Reading the input directory's own device reports the loop backing it,
    not the attached data, so an empty result must raise rather than report nothing."""
    empty = tmp_path / "input"
    empty.mkdir()
    with pytest.raises(NoDatasetMountError) as exc:
        require_nested_mounts(str(empty))
    assert "no nested dataset mount" in str(exc.value)


def test_require_nested_mounts_REFUSES_when_the_base_does_not_exist_at_all():
    with pytest.raises(NoDatasetMountError):
        require_nested_mounts("/definitely/not/a/path/on/this/host")


def test_the_refusal_is_NOT_a_zero_throughput_reading():
    """Non-vacuity on the refusal's whole point: zero would grade `binding`, i.e. a real finding
    about a real mount. The refusal must be a different outcome, not a pessimistic number."""
    assert classify_read_throughput(0.0) == "binding"
    with pytest.raises(NoDatasetMountError):
        require_nested_mounts("/definitely/not/a/path/on/this/host")


def test_plan_random_spans_REFUSES_rather_than_reuse_bytes():
    """Re-reading a span measures the page cache at RAM speed and reports it as mount throughput."""
    sizes = {"/m/a": CHUNK_BYTES * 2}          # supplies exactly 2 disjoint spans
    rng = random.Random(0)
    assert len(plan_random_spans(sizes, CHUNK_BYTES, 2, rng)) == 2
    with pytest.raises(InsufficientDistinctBytesError) as exc:
        plan_random_spans(sizes, CHUNK_BYTES, 3, random.Random(0))
    assert "page cache" in str(exc.value)


def test_plan_random_spans_REFUSES_when_every_file_is_below_the_chunk_size():
    sizes = {"/m/small_%d" % i: CHUNK_BYTES - 1 for i in range(100)}
    with pytest.raises(InsufficientDistinctBytesError):
        plan_random_spans(sizes, CHUNK_BYTES, 1, random.Random(0))


def test_plan_random_spans_never_returns_an_overlapping_span():
    sizes = {"/m/a": CHUNK_BYTES * 50, "/m/b": CHUNK_BYTES * 50}
    spans = plan_random_spans(sizes, CHUNK_BYTES, 40, random.Random(7))
    assert len(set(spans)) == 40
    # Structural: offsets are whole multiples of the chunk, so two spans cannot partially overlap.
    for path, offset in spans:
        assert offset % CHUNK_BYTES == 0
        assert offset + CHUNK_BYTES <= sizes[path]


def test_plan_random_spans_excludes_small_files_but_uses_the_large_ones():
    sizes = {"/m/small": CHUNK_BYTES - 1, "/m/big": CHUNK_BYTES * 5}
    spans = plan_random_spans(sizes, CHUNK_BYTES, 5, random.Random(1))
    assert {p for p, _ in spans} == {"/m/big"}


# --- fstype must be read, not assumed ----------------------------------------------------------

PROC_MOUNTS = (
    "overlay / overlay rw,relatime 0 0\n"
    "/dev/loop2 /kaggle/working ext4 rw 0 0\n"
    "gcsfuse-bucket /kaggle/input/wikipedia-structured-contents gcsfuse rw 0 0\n"
)


def test_mount_fstype_reads_the_longest_matching_mount_point():
    assert mount_fstype("/kaggle/input/wikipedia-structured-contents", PROC_MOUNTS) == "gcsfuse"
    assert mount_fstype("/kaggle/working", PROC_MOUNTS) == "ext4"
    assert mount_fstype("/", PROC_MOUNTS) == "overlay"


def test_mount_fstype_resolves_a_path_INSIDE_a_mount_to_that_mount():
    got = mount_fstype("/kaggle/input/wikipedia-structured-contents/enwiki/data", PROC_MOUNTS)
    assert got == "gcsfuse"


def test_mount_fstype_says_unknown_rather_than_guessing_gcsfuse():
    """Labelling a measurement `gcsfuse` on no evidence is the kind of claim this project retracts."""
    assert mount_fstype("/kaggle/input/x", "") == "unknown"
    assert mount_fstype("/somewhere", "malformed line\n") == "unknown"


# --- the summary must report the straggler, not just the average -------------------------------

def test_summarize_rates_reports_median_and_p10():
    rates = [float(x) for x in range(1, 11)]       # 1..10
    got = summarize_rates(rates)
    assert got["n_spans"] == 10
    assert got["median_mibs"] == 5.5
    assert got["p10_mibs"] == 2.0
    assert got["min_mibs"] == 1.0 and got["max_mibs"] == 10.0


def test_summarize_rates_median_is_not_dragged_by_one_fast_read():
    """A single cached-looking outlier must not carry the headline figure."""
    slow = [5.0] * 9 + [5000.0]
    got = summarize_rates(slow)
    assert got["median_mibs"] == 5.0
    assert got["mean_mibs"] > 500.0, "the mean IS dragged, which is why the median is the headline"


def test_summarize_rates_refuses_an_empty_sample():
    with pytest.raises(ValueError):
        summarize_rates([])


def test_is_gcsfuse_accepts_the_NAMESPACED_form_linux_actually_reports():
    """The 2026-11-28 run measured `fuse.gcsfuse` and a strict `== "gcsfuse"` check under-claimed,
    emitting "the record does not claim gcsfuse" about a mount that was gcsfuse."""
    from scripts.kaggle.gcsfuse_random_read_probe import is_gcsfuse

    assert is_gcsfuse("fuse.gcsfuse")
    assert is_gcsfuse("gcsfuse")
    assert not is_gcsfuse("ext4")
    assert not is_gcsfuse("overlay")
    assert not is_gcsfuse("unknown")
    assert not is_gcsfuse("fuse.sshfs"), "another FUSE filesystem is not gcsfuse"
