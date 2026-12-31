"""Make exactly the band-prefix embedding rows trainable, and start them at a usable scale.

WHY THIS IS A SEPARATE, TESTED UNIT. Two things here fail SILENTLY, and both produce a run that
trains normally, reports a falling loss, and has learned nothing about the condition:

  1. UNFREEZING THE WRONG THING. `requires_grad` is per-TENSOR, not per-row, so "unfreeze three rows
     of the embedding" is not expressible directly. Making the whole matrix trainable instead lets
     every pretrained DNA-token row drift, which quietly degrades the representation the model was
     chosen for. The fix is a gradient hook that ZEROES every row but the band rows -- and with the
     gradient exactly zero from step 0, Adam's update is 0 as well, so the other rows do not move
     even through momentum.

  2. LEAVING THE BAND ROWS AT THEIR CHECKPOINT VALUE. Measured on the eukaryote checkpoint the arm
     will use (`wiki/band_token_mechanism_2026-12-31.json`): the reserve rows sit at L2 ~0.035 while
     DNA k-mer rows sit at 1.43-1.64 -- about 40x smaller. As an INPUT, a vector that small barely
     perturbs the residual stream, so the condition would start effectively absent and have to be
     grown from near zero through the only rows that receive gradient. Re-initialising them to the
     k-mer scale is standard for a repurposed token and here is close to required.

     This is a DECLARED TRAINING-SETUP CHOICE, not a measured result. `reinit_report` exists so the
     run manifest can record that the band vectors did not start where the checkpoint left them --
     a later reader must not have to infer it.

THE PROKARYOTE CHECKPOINT WOULD HAVE MISLED HERE, and that is why the scale is measured per
checkpoint rather than assumed: there the unused specials sit at 0.80-0.84 against k-mers at
0.94-1.19, the same order of magnitude, so re-initialisation would have looked unnecessary.
"""
from __future__ import annotations

import hashlib
from dataclasses import dataclass, field

from dna_decode.glm.band_prefix import N_SPECIAL, RESERVE_IDS


class BandParamError(ValueError):
    """Refuse a setup that would train the wrong rows or none at all."""


@dataclass
class ReinitReport:
    """What re-initialisation actually did, for the run manifest."""
    row_ids: tuple[int, ...]
    target_norm: float
    norms_before: tuple[float, ...]
    norms_after: tuple[float, ...]
    kmer_norm_median: float
    kmer_rows_sampled: int
    seed: int

    def as_dict(self) -> dict:
        return {
            "row_ids": list(self.row_ids),
            "target_norm": round(self.target_norm, 6),
            "norms_before": [round(x, 6) for x in self.norms_before],
            "norms_after": [round(x, 6) for x in self.norms_after],
            "kmer_norm_median": round(self.kmer_norm_median, 6),
            "kmer_rows_sampled": self.kmer_rows_sampled,
            "seed": self.seed,
            "why": ("the reserve rows start about 40x below the k-mer rows on this checkpoint, so "
                    "an un-reinitialised band vector is an input that barely perturbs the residual "
                    "stream; this is a declared setup choice, not a measured result"),
        }


@dataclass
class TrainableReport:
    """Which tensors carry gradient, grouped, so a wrong setup is visible rather than inferred."""
    total_params: int = 0
    trainable_params: int = 0
    by_group: dict = field(default_factory=dict)
    trainable_names: tuple[str, ...] = ()

    def as_dict(self) -> dict:
        return {"total_params": self.total_params, "trainable_params": self.trainable_params,
                "by_group": dict(self.by_group), "n_trainable_tensors": len(self.trainable_names)}


def reinit_band_rows(weight, row_ids=RESERVE_IDS, *, seed: int = 0,
                     kmer_lo: int = N_SPECIAL, kmer_hi: int | None = None) -> ReinitReport:
    """Rescale the band rows to the MEDIAN k-mer row norm, direction randomised deterministically.

    The median rather than the mean, because a single outlier row should not set the scale for the
    condition signal. The direction is a fresh random unit vector per row so the bands start
    DISTINGUISHABLE -- copying one k-mer row into all three would make the model's first view of
    every band identical, which is the one starting point guaranteed to carry no information.
    """
    import torch

    if weight.dim() != 2:
        raise BandParamError("expected a 2-D embedding weight, got shape %r" % (tuple(weight.shape),))
    n_rows, dim = weight.shape
    hi = n_rows if kmer_hi is None else kmer_hi
    if not 0 <= kmer_lo < hi <= n_rows:
        raise BandParamError("k-mer row range [%d, %d) is not inside 0..%d" % (kmer_lo, hi, n_rows))
    for r in row_ids:
        if not 0 <= r < n_rows:
            raise BandParamError("band row %d outside 0..%d" % (r, n_rows - 1))
        if kmer_lo <= r < hi:
            raise BandParamError(
                "band row %d lies INSIDE the k-mer range [%d, %d); re-initialising it would "
                "overwrite a pretrained DNA token" % (r, kmer_lo, hi))

    with torch.no_grad():
        kmer = weight[kmer_lo:hi].to(torch.float32)
        norms = kmer.norm(dim=1)
        target = float(norms.median().item())
        if not target > 0:
            raise BandParamError("median k-mer row norm is %r; refusing to scale to it" % target)
        before = tuple(float(weight[r].to(torch.float32).norm().item()) for r in row_ids)
        g = torch.Generator(device="cpu").manual_seed(seed)
        for j, r in enumerate(row_ids):
            v = torch.randn(dim, generator=g, dtype=torch.float32)
            v = v / v.norm() * target
            weight[r] = v.to(weight.dtype).to(weight.device)
        after = tuple(float(weight[r].to(torch.float32).norm().item()) for r in row_ids)

    return ReinitReport(row_ids=tuple(row_ids), target_norm=target, norms_before=before,
                        norms_after=after, kmer_norm_median=target,
                        kmer_rows_sampled=hi - kmer_lo, seed=seed)


def unfreeze_only_band_rows(weight, row_ids=RESERVE_IDS):
    """Make `weight` trainable but zero the gradient of every row except `row_ids`.

    Returns the hook handle so a caller can remove it. The hook is registered on the TENSOR, so it
    fires for every backward regardless of which module produced the gradient -- an embedding is
    read from more than one place in a tied or shared setup, and a module-level hook would miss one.
    """
    import torch

    if weight.dim() != 2:
        raise BandParamError("expected a 2-D embedding weight, got shape %r" % (tuple(weight.shape),))
    ids = sorted(set(int(r) for r in row_ids))
    if not ids:
        raise BandParamError("no band rows given; a hook that zeroes everything trains nothing")
    for r in ids:
        if not 0 <= r < weight.shape[0]:
            raise BandParamError("band row %d outside 0..%d" % (r, weight.shape[0] - 1))

    weight.requires_grad_(True)
    keep = torch.zeros(weight.shape[0], dtype=torch.bool)
    keep[ids] = True

    def _mask(grad):
        m = keep.to(grad.device).unsqueeze(1)
        return grad * m

    return weight.register_hook(_mask)


def trainable_report(model, *, band_param_name: str | None = None) -> TrainableReport:
    """Group the trainable tensors so "the right things train" is checkable, not assumed."""
    rep = TrainableReport()
    names = []
    groups: dict[str, int] = {}
    for name, prm in model.named_parameters():
        n = prm.numel()
        rep.total_params += n
        if not prm.requires_grad:
            continue
        rep.trainable_params += n
        names.append(name)
        if band_param_name is not None and name == band_param_name:
            key = "band_embedding"
        elif "lora" in name.lower():
            key = "lora"
        else:
            key = "other"
        groups[key] = groups.get(key, 0) + n
    rep.by_group = groups
    rep.trainable_names = tuple(sorted(names))
    return rep


def trainable_digest(model) -> str:
    """Content hash of the trainable tensors.

    Same notion as the CDS kernel's `_trainable_digest`, reused deliberately: it distinguishes "the
    adapter loaded" from "a module of the right shape came back". Kept here so a non-kernel caller
    can reach it without importing a 2,300-line single-file payload.
    """
    import torch
    h = hashlib.sha256()
    for name, prm in sorted((n, p) for n, p in model.named_parameters() if p.requires_grad):
        h.update(name.encode())
        h.update(prm.detach().to(torch.float32).cpu().numpy().tobytes())
    return h.hexdigest()
