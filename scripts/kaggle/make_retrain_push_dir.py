"""Assemble a Kaggle push directory for ONE retrain-variance replicate.

WHY THIS EXISTS RATHER THAN A HAND-BUILT DIRECTORY. Stage A's whole design is "two fresh slugs of
IDENTICAL BYTES", and a hand-assembled push dir cannot demonstrate that -- it can only assert it.
This writes both dirs from ONE metadata template plus ONE source kernel and prints the sha256 of the
code it copied, so "identical bytes" is a checkable claim instead of a promise.

WHY THE METADATA IS PINNED HERE AND NOT PULLED AT PUSH TIME. The values are copied from
glm-cds-chain-l1, the last training link that ran to COMPLETE, and verified unchanged against
glm-cds-base-n45 (2026-12-19, also COMPLETE) -- the two differ only in id, title, code_file and the
server-assigned id_no. Pulling live would make the push depend on a network read of a kernel whose
settings could drift.

THE ONE VALUE THAT IS LOAD-BEARING IS machine_shape. `enable_gpu` alone provisions a P100 (sm_60),
which current Kaggle torch cannot run in fp16, and THIS TEMPLATE HAS NO COMPUTE-CAPABILITY CHECK --
unlike its sibling kernels, which carry an explicit "CC < 7.0 -- the P100 trap" warning. So nothing
in the kernel refuses the wrong card. The reconcile gate would eventually catch the wrong numbers,
but it runs in step 6 AFTER training, so a wrong card costs the whole training phase first. The
assertion below is therefore not decoration.
"""
import argparse
import hashlib
import io
import json
import pathlib
import shutil

ROOT = pathlib.Path(__file__).resolve().parents[2]
SOURCE_KERNEL = ROOT / "scripts" / "kaggle" / "glm_cds_retrain_replicate_kernel.py"

#: The raw-byte sha256 of the kernel AS PUSHED FOR a1 (2026-12-23, slug glm-cds-retrain-a1). Every
#: later replicate in this series must be assembled from BYTE-IDENTICAL code, because Stage A's whole
#: premise is that the replicates differ only in their training randomness. Stage A CANNOT detect a
#: violation: it compares trained-adapter digests, which differ between replicates BY DESIGN, so two
#: different kernels produce exactly the result two identical kernels produce. That makes this the
#: only place the identity can be enforced, and it refuses rather than warns -- an earlier version
#: merely PRINTED the digest, which relies on a future session remembering to compare it by eye.
#: Pinned in tests/test_build_glm_cds_capacity_kernel.py::OPEN_SERIES_KERNELS too, so an edit to the
#: kernel fails the suite as well as this script.
A1_PUSHED_CODE_SHA256 = "042a853a03a7b0bf6976bbd5fab4caac0ab09a47c3711fd6f97ae2d982379e36"

#: Copied from glm-cds-chain-l1 and re-verified against glm-cds-base-n45; both ran to COMPLETE on a
#: T4. id / title / code_file are filled per slug. id_no is deliberately ABSENT -- it is assigned by
#: the server and carrying another kernel's would be meaningless at best.
METADATA_TEMPLATE = {
    "language": "python",
    "kernel_type": "script",
    "is_private": True,
    "enable_gpu": True,
    "enable_tpu": False,
    "enable_internet": True,
    "keywords": ["gpu"],
    "dataset_sources": ["emanueleebrahimi/glm-cds-corpus-genomes"],
    "kernel_sources": [],
    "competition_sources": [],
    "model_sources": [],
    "docker_image": (
        "gcr.io/kaggle-private-byod/python@sha256:"
        "fc720c15545eb096a510e1f085b17fc118387a007599424d953a4f327b71cacf"
    ),
    "machine_shape": "NvidiaTeslaT4",
}

OWNER = "emanueleebrahimi"


def build_metadata(slug):
    """Metadata for one slug. PURE -- returns a dict, writes nothing."""
    meta = dict(METADATA_TEMPLATE)
    meta["id"] = "%s/%s" % (OWNER, slug)
    meta["title"] = slug
    meta["code_file"] = "%s.py" % slug
    if meta["machine_shape"] != "NvidiaTeslaT4":
        raise SystemExit("REFUSE: machine_shape is %r, not NvidiaTeslaT4. enable_gpu alone "
                         "provisions a P100 (sm_60) and this template has no capability check, so "
                         "nothing downstream would refuse the wrong card before training is spent."
                         % meta["machine_shape"])
    if not meta["dataset_sources"]:
        raise SystemExit("REFUSE: dataset_sources is empty; the kernel reads its corpus from the "
                         "attached dataset and would fail only after the model is loaded.")
    return meta


def per_slug_diff(slug_a, slug_b):
    """The fields that may differ between two replicate slugs. PURE.

    Stage A compares two runs of IDENTICAL configuration, so anything differing beyond identity is
    a confound. Returns the set of differing keys for the caller to assert on.
    """
    a, b = build_metadata(slug_a), build_metadata(slug_b)
    return {k for k in set(a) | set(b) if a.get(k) != b.get(k)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slug", required=True)
    ap.add_argument("--out", required=True, help="directory to assemble (created if absent)")
    ap.add_argument("--allow-new-series", action="store_true",
                    help="assemble even though the code no longer matches the a1 push. Only for a "
                         "DELIBERATE fresh series -- replicates across the boundary are not comparable.")
    ap.add_argument("--sibling", default=None,
                    help="the other replicate slug; if given, assert the metadata differs ONLY in "
                         "id/title/code_file")
    args = ap.parse_args()

    if not SOURCE_KERNEL.exists():
        raise SystemExit("REFUSE: source kernel missing at %s -- emit it first." % SOURCE_KERNEL)

    if args.sibling:
        differing = per_slug_diff(args.slug, args.sibling)
        allowed = {"id", "title", "code_file"}
        if differing != allowed:
            raise SystemExit("REFUSE: metadata for %s vs %s differs in %r; only %r may differ, "
                             "because Stage A compares two runs of an IDENTICAL configuration and "
                             "anything else is a confound." % (args.slug, args.sibling,
                                                               sorted(differing), sorted(allowed)))

    out = pathlib.Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    meta = build_metadata(args.slug)
    code_dest = out / meta["code_file"]
    shutil.copyfile(SOURCE_KERNEL, code_dest)
    with io.open(out / "kernel-metadata.json", "w", encoding="utf-8", newline="\n") as fh:
        json.dump(meta, fh, indent=2, sort_keys=True)
        fh.write("\n")

    digest = hashlib.sha256(code_dest.read_bytes()).hexdigest()
    if digest != A1_PUSHED_CODE_SHA256 and not args.allow_new_series:
        raise SystemExit(
            "REFUSE: assembled code sha256 is\n  %s\nbut a1 was pushed with\n  %s\n"
            "The source kernel has changed since a1 went out, so this dir would run DIFFERENT code "
            "than the replicate it is supposed to be identical to -- and Stage A could not tell, "
            "because it compares trained-adapter digests, which differ between replicates by design. "
            "Do NOT re-emit to 'fix' this: re-emitting is the change. Revert the kernel (and whatever "
            "template or payloaded source moved under it), or pass --allow-new-series if you have "
            "DECIDED to start a fresh series, in which case a1 is not comparable to it."
            % (digest, A1_PUSHED_CODE_SHA256))
    print("assembled %s" % out)
    print("  code       : %s" % code_dest.name)
    print("  code sha256: %s" % digest)
    print("  machine_shape: %s" % meta["machine_shape"])
    print("  dataset_sources: %s" % ", ".join(meta["dataset_sources"]))
    print("  THE SHA256 IS THE POINT: both replicate dirs must print the SAME value, which is what "
          "'two fresh slugs of identical bytes' means operationally.")


if __name__ == "__main__":
    main()
