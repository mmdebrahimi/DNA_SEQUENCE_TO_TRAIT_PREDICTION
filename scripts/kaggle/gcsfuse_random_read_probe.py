"""Pure helpers plus a manual Kaggle random-read-throughput probe."""
from __future__ import annotations

import os
import shutil
from pathlib import Path

MIB = 1024**2
SINGLE_EXAMPLE_MIB_PER_S = 9.01
TF_CHIP_MIB_PER_S = 131.3


def required_mibs(ms_per_step: float, bytes_per_example: int) -> float:
    if ms_per_step <= 0:
        raise ValueError("ms_per_step must be positive")
    if bytes_per_example <= 0:
        raise ValueError("bytes_per_example must be positive")
    seconds_per_example = ms_per_step / 1000.0
    return (bytes_per_example / MIB) / seconds_per_example


def classify_read_throughput(measured_mibs: float) -> str:
    if not measured_mibs >= 0:
        raise ValueError("measured throughput must be finite and non-negative")
    if measured_mibs < SINGLE_EXAMPLE_MIB_PER_S:
        return "binding"
    if measured_mibs < TF_CHIP_MIB_PER_S:
        return "marginal"
    return "comfortable"


def find_nested_mounts(base: str = "/kaggle/input"):
    base = Path(base)
    if not base.is_dir():
        return {}
    out = {}
    for root, dirs, _ in os.walk(base):
        path = Path(root)
        if os.path.ismount(root) and path != base:
            try:
                usage = shutil.disk_usage(root)
                out[str(path)] = {
                    "free_gib": round(usage.free / 1024**3, 2),
                    "writable": os.access(root, os.W_OK),
                }
            except OSError as exc:
                out[str(path)] = {"error": str(exc)}
            dirs[:] = []
    return out


def probe_record(measured_mibs: float, mount_name: str) -> dict:
    return {
        "record": "gcsfuse-random-read-probe-v1",
        "mount": mount_name,
        "measured_mibs": round(measured_mibs, 4),
        "required_mibs_single_example": SINGLE_EXAMPLE_MIB_PER_S,
        "reference_mibs_tf_chip_inclusive": TF_CHIP_MIB_PER_S,
        "verdict": classify_read_throughput(measured_mibs),
    }
