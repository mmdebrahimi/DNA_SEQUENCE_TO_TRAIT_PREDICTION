from scripts.kaggle.gcsfuse_random_read_probe import (
    MIB,
    SINGLE_EXAMPLE_MIB_PER_S,
    classify_read_throughput,
    probe_record,
    required_mibs,
)


def test_required_mibs_is_pinned():
    got = required_mibs(1028.3, int(9.27 * MIB))
    assert abs(got - 9.010) < 0.02


def test_verdict_boundaries():
    assert classify_read_throughput(SINGLE_EXAMPLE_MIB_PER_S - 0.01) == "binding"
    assert classify_read_throughput(SINGLE_EXAMPLE_MIB_PER_S) == "marginal"
    assert classify_read_throughput(131.3) == "comfortable"


def test_probe_record_names_the_mount_and_axis():
    record = probe_record(20.0, "/kaggle/input/example")
    assert record["verdict"] == "marginal"
    assert record["mount"] == "/kaggle/input/example"
    assert record["record"] == "gcsfuse-random-read-probe-v1"
