# Kaggle session storage and accelerator limits — MEASURED

**Date:** 2026-11-25
**Expires:** constraint `regulatory-training-tensor-vs-unverified-cloud-storage`
**Method:** `scripts/kaggle/kaggle_limits_probe.py` run as a CPU-only kernel
(`emanueleebrahimi/kaggle-limits-probe-v1`) + `kaggle quota` from the API.
**Raw:** `wiki/kaggle_limits_measured_2026-11-25.json`

---

## DECISION: storage does not block the regulatory goal

The sizing memo left one question open — whether a **301.7–603.3 GiB** training tensor fits free-tier
cloud storage. It does, with large margin, and the answer came from **measuring a running session**
rather than from a docs page.

| surface | measured | backing device |
|---|---|---|
| ephemeral scratch (`/`, `/tmp`, `/root`, `/kaggle`) | **8.0 TiB total, 2.5 TiB free** | `overlay` |
| **attached datasets** (`/kaggle/input/datasets/<owner>/<name>`) | **1.0 PiB reported, read-only** | `gcsfuse` (`kkb-production-mirror-us-west1`) |
| persistent output (`/kaggle/working`) | **19.52 GiB total, 19.5 free** | `/dev/loop2` |
| shared memory (`/dev/shm`) | 14.0 GiB | `shm` |
| **GPU allowance** | **30.00 h/week** (29.94 remaining, refreshes 2026-11-28) | `kaggle quota` |
| **TPU allowance** | **20.00 h/week** | `kaggle quota` |

**Reading it.** The tensor fits ephemeral scratch roughly **four to eight times over**. More
importantly, an attached dataset is a **gcsfuse mount streamed from cloud storage**, so it consumes
**no local disk at all** — a large dataset does not have to fit the session's filesystem to be read
by it.

**So the binding limits are not storage.** They are (a) **persistent output at 19.5 GiB**, which
constrains what a run may *keep*, not what it may read, and (b) **30 GPU hours per week**, which at
the measured 31,509 steps per 9-hour session is about **3.3 sessions per week**. For a 134.63M-param
model a checkpoint is roughly 0.5–1.6 GiB, so 19.5 GiB holds a dozen or more.

---

## CORRECTION — my own probe's single number was misleading

**`/kaggle/input` reported 19.52 GiB, and taking that at face value would have manufactured a false
cap.** `shutil.disk_usage` on a mount *point* reports the device backing that **directory**, and
`/kaggle/input` is on the same 20 GiB `/dev/loop2` as `/kaggle/working`. The datasets themselves are
mounted **nested beneath it**, one gcsfuse mount per dataset, and those report 1.0 PiB.

So a probe that printed only `disk_usage("/kaggle/input")` would have concluded that attached data is
capped at ~19.5 GiB — which would have **re-registered a storage wall that does not exist**, days
after retracting a different false wall in the same memo. What disambiguated it was `df -h` and
`/proc/mounts`, captured in the same run precisely because a single figure is not a measurement of a
layered filesystem.

The probe has since been corrected to enumerate nested mounts under `/kaggle/input` directly, so a
future run does not mislead. **This run's verdict rests on the `df` and `/proc/mounts` evidence, not
on the per-path figure.**

---

## Honest limits

1. **The dataset UPLOAD ceiling is still unmeasured.** Per-dataset and per-account upload limits are
   server-side policy and are not visible from inside a kernel. What is established is that a
   *mounted* dataset costs no local disk — not that an arbitrarily large one can be uploaded. The
   largest dataset in this account today is 186 MB, which is evidence about what has been uploaded,
   not about the ceiling.
2. **Scratch is EPHEMERAL.** The 2.5 TiB disappears when the session ends. Data must arrive each run
   — as an attached dataset (free, gcsfuse) or by download (needs internet enabled and spends
   wall-clock against the 9-hour session).
3. **2.5 TiB free of 8.0 TiB is one observation**, on one container in `us-west1-c`, with 70% of the
   overlay already used by the image. It is not a guaranteed allocation and could differ per session.
4. **Reported capacity is not throughput.** A 1.0 PiB gcsfuse mount says nothing about read speed,
   and for a 302 GiB tensor streamed per epoch, **bandwidth is the untested question** — plausibly
   the real constraint, and not one this probe touched.
5. Measured on CPU deliberately, so none of the 30-hour GPU allowance was spent establishing it.

---

## SUPERSEDED 2026-11-28 — honest limit 4 is MEASURED; read `wiki/gcsfuse_read_probe_r2_2026-11-28.json` first

Honest limit 4 above calls read bandwidth over the gcsfuse mount "the untested question" for a
302 GiB tensor streamed per epoch. **It has since been measured twice on a real Kaggle dataset
mount**, and no figure in this memo changes. Read the r2 artifact for every number; the r1 artifact
`wiki/gcsfuse_random_read_probe_2026-11-28.json` withdraws two of its own three readings.

**The 302 GiB-per-epoch question is not a new question — it is the per-example requirement the probe
already reports.** The identity: 9.27 MiB per training example x 34,021 sourced sequences = 307.98
GiB, which is this memo's own 301.7 GiB target tensor plus its 6.2 GiB input sequence to within
0.03%. One epoch IS one pass over every example, so a per-epoch bandwidth requirement and a
per-example one are the same quantity expressed per unit time, and the probe reports the
single-example requirement as cleared on the single-stream median with no concurrency assumed.

**The recorded verdict stays `marginal`.** Do not restate it as "bandwidth does not bind" — the
r1/r2 pair is one mount, one session, and r2's own file flags a defect in its internal
random-versus-sequential ratio.

**What is still unmeasured is honest limit 1, not limit 4:** the per-dataset and per-account UPLOAD
ceiling. A mounted dataset costs no local disk, which is what limit 4's 1.0 PiB figure establishes;
whether a ~302 GiB dataset can be uploaded at all is a separate and still-open question, now
registered as constraint `kaggle-dataset-upload-ceiling-unmeasured`.
