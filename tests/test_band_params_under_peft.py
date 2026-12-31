"""The band rows must train ALONGSIDE the adapters -- tested against REAL peft, not a mock.

The design (wiki/band_token_mechanism_2026-12-31.json) is LoRA adapters PLUS three embedding rows.
That makes ORDER load-bearing in a way nothing in the loss curve reveals, so these tests run the real
library on a real (tiny) LlamaForCausalLM and prove the failure mode both ways.

Measured 2026-12-31 against peft 0.22.0 / transformers 5.14.1 / torch 2.7.1:
  correct order -> 17 trainable tensors, band row moves, all 16 LoRA tensors move
  peft freeze left -> 16 trainable tensors, ZERO embedding rows move, all 16 LoRA tensors still move
"""
from __future__ import annotations

import pytest

torch = pytest.importorskip("torch")
transformers = pytest.importorskip("transformers")
peft = pytest.importorskip("peft")

from dna_decode.glm.band_params import (  # noqa: E402
    BandParamError, assert_band_gradient_flows, attach_band_training,
)
from dna_decode.glm.band_prefix import RESERVE_IDS, band_prefix_ids, encode_row  # noqa: E402

TINY = dict(vocab_size=4128, hidden_size=32, intermediate_size=64, num_hidden_layers=2,
            num_attention_heads=4, num_key_value_heads=2, tie_word_embeddings=False)


def _wrapped():
    from peft import LoraConfig, get_peft_model
    from transformers import LlamaConfig, LlamaForCausalLM
    torch.manual_seed(0)
    base = LlamaForCausalLM(LlamaConfig(**TINY))
    return get_peft_model(base, LoraConfig(
        r=16, lora_alpha=32, lora_dropout=0.0,
        target_modules=["q_proj", "k_proj", "v_proj", "o_proj"], task_type="CAUSAL_LM")), base


def _batch(band=0, n_bands=5):
    ids, labels = encode_row("ATCGAT" * 33, band=band, n_bands=n_bands)
    return torch.tensor([ids]), torch.tensor([labels]), set(band_prefix_ids(band, n_bands))


def test_peft_freezes_the_embedding_so_order_is_load_bearing():
    pm, base = _wrapped()
    assert pm.get_input_embeddings().weight.requires_grad is False, (
        "if peft ever stops freezing the embedding, the ordering hazard this module guards is gone "
        "and the guard should be revisited rather than left as dead ceremony")


def test_get_input_embeddings_is_the_stable_resolver_across_the_wrap():
    pm, base = _wrapped()
    assert pm.get_input_embeddings().weight is base.model.embed_tokens.weight
    names = [n for n, _ in pm.named_parameters() if "embed_tokens" in n]
    assert names == ["base_model.model.model.embed_tokens.weight"], (
        "the NAME changes under the wrapper, which is why nothing may hardcode it")


def test_attach_after_the_wrap_adds_exactly_the_embedding_tensor():
    pm, _ = _wrapped()
    before = sum(1 for p in pm.parameters() if p.requires_grad)
    attach_band_training(pm, list(RESERVE_IDS), seed=0)
    after = sum(1 for p in pm.parameters() if p.requires_grad)
    assert before == 16 and after == 17


def test_both_groups_actually_move_under_a_real_optimizer_step():
    pm, _ = _wrapped()
    W = pm.get_input_embeddings().weight
    attach_band_training(pm, list(RESERVE_IDS), seed=0)
    snap = W.detach().clone()
    lora_snap = {n: p.detach().clone() for n, p in pm.named_parameters() if "lora_" in n}
    opt = torch.optim.Adam([p for p in pm.parameters() if p.requires_grad], lr=0.1)
    x, y, used = _batch()
    for _ in range(2):
        pm(input_ids=x, labels=y).loss.backward()
        opt.step()
        opt.zero_grad()
    moved = {i for i in range(W.shape[0]) if not torch.equal(W[i], snap[i])}
    lora_moved = sum(1 for n, p in pm.named_parameters()
                     if "lora_" in n and not torch.equal(p.detach(), lora_snap[n]))
    assert moved == used, f"only the band rows this batch uses may move; got {sorted(moved)}"
    assert lora_moved == len(lora_snap) == 16, "every adapter tensor must also be learning"


def test_the_gradient_check_FIRES_when_the_wrapper_refroze_the_embedding():
    """The real bug's ORDER: attach first, wrap second. No call-time assertion can see that."""
    pm, _ = _wrapped()
    x, y, used = _batch()
    with pytest.raises(BandParamError) as e:
        assert_band_gradient_flows(pm, x, y, list(RESERVE_IDS), used_rows=used)
    assert "FROZEN at training time" in str(e.value)


def test_the_gradient_check_PASSES_on_a_correctly_ordered_setup():
    pm, _ = _wrapped()
    attach_band_training(pm, list(RESERVE_IDS), seed=0)
    x, y, used = _batch()
    r = assert_band_gradient_flows(pm, x, y, list(RESERVE_IDS), used_rows=used)
    assert r["non_band_rows_with_gradient"] == 0
    assert set(r["band_rows_with_gradient"]) == used


def test_a_leaking_mask_is_caught_rather_than_trained_through():
    """Unfreeze the embedding WITHOUT the masking hook: pretrained rows would drift."""
    pm, _ = _wrapped()
    W = pm.get_input_embeddings().weight
    W.requires_grad_(True)          # deliberately no hook
    x, y, used = _batch()
    with pytest.raises(BandParamError) as e:
        assert_band_gradient_flows(pm, x, y, list(RESERVE_IDS), used_rows=used)
    assert "NON-band row" in str(e.value)
