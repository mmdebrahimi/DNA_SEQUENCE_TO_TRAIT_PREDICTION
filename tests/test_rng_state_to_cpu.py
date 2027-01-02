"""The RNG-device fix for resuming on a GPU.

This cannot be reproduced on a CPU-only host: torch.load's map_location is cpu there, so the
saved RNG states never move and the bug never fires. These tests therefore prove the MECHANISM --
that every tensor handed back has had .cpu() called on it -- using a stub that records the call,
rather than proving the GPU path end to end. The real verification is a resume on the card.
"""
from __future__ import annotations

import pytest

from scripts.server1.glm_human_diffusion_server1 import rng_state_to_cpu


class _FakeTensor:
    """Stands in for a ByteTensor sitting on a GPU. Records whether .cpu() was called."""

    def __init__(self, tag):
        self.tag = tag
        self.cpu_called = False

    def cpu(self):
        self.cpu_called = True
        moved = _FakeTensor(self.tag)
        moved.is_the_moved_copy = True
        return moved


def test_a_single_state_is_moved_to_cpu():
    t = _FakeTensor("cpu_rng")
    out = rng_state_to_cpu(t)
    assert t.cpu_called, "the whole bug is that .cpu() was never called"
    assert getattr(out, "is_the_moved_copy", False)


def test_every_element_of_a_list_is_moved_not_just_the_first():
    """torch.cuda.get_rng_state_all returns one state PER DEVICE; missing any would fail the same way."""
    ts = [_FakeTensor("d%d" % i) for i in range(3)]
    out = rng_state_to_cpu(ts)
    assert all(t.cpu_called for t in ts)
    assert len(out) == 3


def test_a_tuple_is_handled_like_a_list():
    ts = (_FakeTensor("a"), _FakeTensor("b"))
    out = rng_state_to_cpu(ts)
    assert all(t.cpu_called for t in ts)
    assert len(out) == 2


def test_none_passes_through_because_a_cpu_only_run_saves_none_for_cuda():
    assert rng_state_to_cpu(None) is None


def test_an_object_without_cpu_is_returned_unchanged_rather_than_crashing():
    """An older checkpoint could hold a non-tensor; refusing to crash is the safer branch here."""
    sentinel = object()
    assert rng_state_to_cpu(sentinel) is sentinel


def test_a_list_holding_a_none_does_not_crash():
    ts = [_FakeTensor("a"), None]
    out = rng_state_to_cpu(ts)
    assert ts[0].cpu_called
    assert out[1] is None


def test_the_resume_site_routes_through_the_helper():
    """A fix applied to the helper but not wired in would pass every test above."""
    import inspect
    from scripts.server1 import glm_human_diffusion_server1 as m
    src = inspect.getsource(m.main)
    assert 'torch.set_rng_state(rng_state_to_cpu(rng_resume["torch_cpu"]))' in src
    assert 'set_rng_state_all(rng_state_to_cpu(rng_resume["torch_cuda"]))' in src


def test_the_live_capture_site_is_deliberately_NOT_routed_through_it():
    """The eval site captures state live via torch.get_rng_state(), which is already on the CPU.

    Routing it through the helper would be harmless but would blur the diagnosis: only
    checkpoint-LOADED state is ever on the wrong device.
    """
    import inspect
    from scripts.server1 import glm_human_diffusion_server1 as m
    src = inspect.getsource(m.main)
    assert "torch.set_rng_state(cpu_state)" in src, "the live-capture restore should be untouched"
