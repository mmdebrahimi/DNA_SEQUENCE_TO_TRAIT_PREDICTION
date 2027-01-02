"""Band-row training setup: the wrong rows moving is the silent failure, so it is tested directly.

Every test here runs a REAL backward and a REAL optimizer step on a small module. A shape assertion
would pass for a setup that trains the entire embedding; only stepping the optimizer and comparing
the other rows afterwards can tell the two apart.
"""
from __future__ import annotations

import pytest

torch = pytest.importorskip("torch")

from dna_decode.glm.band_params import (  # noqa: E402
    BandParamError, reinit_band_rows, trainable_digest, trainable_report, unfreeze_only_band_rows,
)
from dna_decode.glm.band_prefix import N_SPECIAL, RESERVE_IDS  # noqa: E402


def _emb(n_rows=64, dim=8, kmer_scale=1.5, special_scale=0.035, seed=0):
    """An embedding shaped like the real one: tiny specials, larger k-mer rows."""
    g = torch.Generator().manual_seed(seed)
    w = torch.randn(n_rows, dim, generator=g)
    w = w / w.norm(dim=1, keepdim=True)
    w[:N_SPECIAL] *= special_scale
    w[N_SPECIAL:] *= kmer_scale
    return torch.nn.Embedding(n_rows, dim, _weight=w)


def test_reinit_lifts_the_band_rows_to_kmer_scale():
    emb = _emb()
    before = [emb.weight[r].norm().item() for r in RESERVE_IDS]
    rep = reinit_band_rows(emb.weight, RESERVE_IDS, seed=7)
    after = [emb.weight[r].norm().item() for r in RESERVE_IDS]
    assert all(b < 0.1 for b in before), "fixture: band rows must start tiny"
    assert all(abs(a - rep.target_norm) < 1e-4 for a in after)
    assert rep.target_norm == pytest.approx(1.5, abs=1e-5), "target is the k-mer median"
    assert after[0] / before[0] > 10, "the point is a large lift, not a nudge"


def test_reinit_gives_the_bands_DISTINCT_directions():
    """Identical band vectors would make the model's first view of every band the same."""
    emb = _emb()
    reinit_band_rows(emb.weight, RESERVE_IDS, seed=7)
    rows = [emb.weight[r] for r in RESERVE_IDS]
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            cos = torch.nn.functional.cosine_similarity(rows[i], rows[j], dim=0).item()
            assert abs(cos) < 0.95, f"band rows {i},{j} are nearly collinear (cos {cos:.3f})"


def test_reinit_is_deterministic_given_a_seed():
    a, b = _emb(), _emb()
    reinit_band_rows(a.weight, RESERVE_IDS, seed=11)
    reinit_band_rows(b.weight, RESERVE_IDS, seed=11)
    assert torch.allclose(a.weight, b.weight)
    c = _emb()
    reinit_band_rows(c.weight, RESERVE_IDS, seed=12)
    assert not torch.allclose(a.weight[RESERVE_IDS[0]], c.weight[RESERVE_IDS[0]])


def test_reinit_REFUSES_a_row_inside_the_kmer_range():
    emb = _emb()
    with pytest.raises(BandParamError) as e:
        reinit_band_rows(emb.weight, (N_SPECIAL + 1,))
    assert "pretrained DNA token" in str(e.value)


def test_only_the_band_rows_move_under_a_REAL_optimizer_step():
    """THE test. A setup that trains the whole embedding passes every shape check and fails here."""
    emb = _emb()
    reinit_band_rows(emb.weight, RESERVE_IDS, seed=3)
    handle = unfreeze_only_band_rows(emb.weight, RESERVE_IDS)
    snapshot = emb.weight.detach().clone()

    opt = torch.optim.Adam([emb.weight], lr=0.1)
    for _ in range(3):
        opt.zero_grad()
        # touch a DNA token AND a band token, so a leak would have something to leak through
        ids = torch.tensor([[RESERVE_IDS[0], N_SPECIAL + 5, N_SPECIAL + 9]])
        emb(ids).pow(2).sum().backward()
        opt.step()

    delta = (emb.weight.detach() - snapshot).norm(dim=1)
    moved = {int(i) for i in (delta > 1e-8).nonzero().flatten()}
    assert moved == {RESERVE_IDS[0]}, f"expected only the touched band row to move, got {sorted(moved)}"
    assert delta[RESERVE_IDS[0]].item() > 1e-3, "the band row must actually have moved"
    handle.remove()


def test_the_gradient_itself_is_zero_outside_the_band_rows():
    emb = _emb()
    unfreeze_only_band_rows(emb.weight, RESERVE_IDS)
    ids = torch.tensor([[RESERVE_IDS[1], N_SPECIAL + 2]])
    emb(ids).pow(2).sum().backward()
    g = emb.weight.grad
    assert g[RESERVE_IDS[1]].abs().sum().item() > 0
    assert g[N_SPECIAL + 2].abs().sum().item() == 0.0, "a DNA row received gradient"
    nz = {int(i) for i in (g.abs().sum(dim=1) > 0).nonzero().flatten()}
    assert nz == {RESERVE_IDS[1]}


def test_unfreeze_REFUSES_an_empty_row_set():
    emb = _emb()
    with pytest.raises(BandParamError) as e:
        unfreeze_only_band_rows(emb.weight, ())
    assert "trains nothing" in str(e.value)


def test_trainable_report_groups_band_rows_apart_from_lora():
    class M(torch.nn.Module):
        def __init__(self):
            super().__init__()
            self.emb = _emb()
            self.lora_A = torch.nn.Linear(8, 2, bias=False)
            self.frozen = torch.nn.Linear(8, 8)
            self.frozen.requires_grad_(False)

    m = M()
    m.emb.weight.requires_grad_(True)
    rep = trainable_report(m, band_param_name="emb.weight")
    assert rep.by_group["band_embedding"] == 64 * 8
    assert rep.by_group["lora"] == 8 * 2
    assert "other" not in rep.by_group, "the frozen layer must not be counted"
    assert rep.trainable_params == 64 * 8 + 16


def test_trainable_digest_changes_when_a_trainable_tensor_changes():
    emb = _emb()
    unfreeze_only_band_rows(emb.weight, RESERVE_IDS)
    m = torch.nn.Module(); m.e = emb
    d0 = trainable_digest(m)
    with torch.no_grad():
        emb.weight[RESERVE_IDS[0]] += 1.0
    assert trainable_digest(m) != d0
