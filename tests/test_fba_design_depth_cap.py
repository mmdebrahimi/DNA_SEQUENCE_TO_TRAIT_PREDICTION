"""The enumeration search refuses a depth it cannot reach, instead of truncating in silence.

Measured before the fix: `max_knockouts` of 3, 4 and 7 returned byte-identical results (always
depth 3), the non-MILP record carries no `max_knockouts` key, and the `search` string never
mentioned a cap -- so a LIBRARY caller who asked for quadruples got triples with no way to tell.
The CLI was protected by `choices=[1, 2, 3]`; library callers were not. A depth a caller believes
they searched is worse than one they were denied.
"""
import inspect
import pathlib
import pytest
cobra = pytest.importorskip("cobra")
from dna_decode.fba.design import find_coupled_designs, find_coupled_designs_milp

MODEL = pathlib.Path.home() / ".cache/dna_decode/fba/iML1515.xml.gz"
pytestmark = pytest.mark.skipif(not MODEL.exists(), reason="iML1515 not cached on this host")
POOL = ["PFL", "ALCD2x", "ACALD", "FRD2", "FRD3"]


@pytest.fixture(scope="module")
def model():
    return cobra.io.read_sbml_model(str(MODEL))


@pytest.mark.parametrize("depth", [4, 7, 99])
def test_a_depth_the_enumeration_cannot_reach_is_refused(model, depth):
    with pytest.raises(ValueError) as e:
        find_coupled_designs(model, "EX_lac__D_e", max_knockouts=depth,
                             anaerobic=True, gene_ids=POOL)
    msg = str(e.value)
    assert "SILENTLY truncated" in msg, "the refusal must say WHY, not just refuse"
    assert "find_coupled_designs_milp" in msg, "it must name the path that does handle deeper sets"


@pytest.mark.parametrize("depth", [1, 2, 3])
def test_every_reachable_depth_still_runs(model, depth):
    rec = find_coupled_designs(model, "EX_lac__D_e", max_knockouts=depth,
                               anaerobic=True, gene_ids=POOL)
    deepest = max((len(d["knockouts"]) for d in (rec.get("designs") or [])), default=0)
    assert deepest <= depth, f"returned a {deepest}-knockout design for max_knockouts={depth}"


def test_depth_3_is_byte_for_byte_what_it_was(model):
    """The guard must not change the result at any depth it allows."""
    rec = find_coupled_designs(model, "EX_lac__D_e", max_knockouts=3,
                               anaerobic=True, gene_ids=POOL)
    assert rec["n_coupled_designs"] == 7, "the depth-3 result changed; the guard was not inert"


def test_the_MILP_path_is_NOT_capped(model):
    """Its max_cost goes to the solver, so refusing there would delete a real capability."""
    src = inspect.getsource(find_coupled_designs_milp)
    assert "max_knockouts > 3" not in src
    assert "max_cost=max_knockouts" in src, "the MILP path no longer forwards the depth to the solver"


def test_the_docstring_states_the_cap_rather_than_promising_no_truncation(model):
    doc = find_coupled_designs.__doc__ or ""
    assert "HARD-CAPPED at 3" in doc
    assert "TRIPLES" in doc, "the step list must name the third tier it actually runs"
