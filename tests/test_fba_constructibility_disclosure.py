"""The constructibility disclosure must never report a clean bill it did not earn."""
import pathlib
import pytest
cobra = pytest.importorskip("cobra")
from dna_decode.fba.design import constructibility_disclosure

MODEL = pathlib.Path.home() / ".cache/dna_decode/fba/iML1515.xml.gz"
pytestmark = pytest.mark.skipif(not MODEL.exists(), reason="iML1515 not cached on this host")

@pytest.fixture(scope="module")
def model():
    return cobra.io.read_sbml_model(str(MODEL))

SHIPPED = [{"knockouts": ["PFL", "ALCD2x", "PTAr"]}]

def test_anaerobic_names_the_measured_blockers(model):
    b = constructibility_disclosure(model, SHIPPED, anaerobic=True)
    assert b["state"] == "assessed" and b["condition"] == "glucose_anaerobic"
    hits = b["reactions_touching_an_essential_gene"]
    assert "PFL" in hits and "ALCD2x" in hits
    assert any("pflA" in g for g in hits["PFL"]) and any("adhE" in g for g in hits["ALCD2x"])

def test_aerobic_is_clean_because_the_blockers_are_dispensable_there(model):
    b = constructibility_disclosure(model, SHIPPED, anaerobic=False)
    assert b["state"] == "assessed" and not b["reactions_touching_an_essential_gene"]

def test_an_unmeasured_condition_is_NOT_a_clean_bill(model):
    b = constructibility_disclosure(model, SHIPPED, anaerobic=False, carbon="glycerol")
    assert b["state"] == "not-assessable" and "NOT a clean bill" in b["reason"]

def test_zero_designs_assessed_nothing_so_it_is_not_clean(model):
    b = constructibility_disclosure(model, [], anaerobic=True)
    assert b["state"] == "not-assessable", "an empty design list must not report 'no known blocker'"

def test_a_gene_absent_from_the_screen_is_reported_not_assumed_safe(model):
    b = constructibility_disclosure(model, SHIPPED, anaerobic=True)
    assert "b2297" in b["genes_not_covered_by_the_screen"], "pta is uncovered and must be surfaced"


def test_a_reaction_shared_by_many_designs_lists_each_gene_ONCE(model):
    """The real CLI exercised five designs sharing PFL/ACALD; per-design append repeated
    'b1241 (adhE)' nine times, which reads as nine distinct genes."""
    designs = [{"knockouts": k} for k in (["PTAr", "ACALD", "PFL"], ["ACKr", "ALCD2x", "PFL"],
                                          ["PTAr", "ALCD2x", "PFL"], ["ACKr", "ACALD", "PFL"],
                                          ["FRD2", "ACALD", "PFL"])]
    hits = constructibility_disclosure(model, designs, anaerobic=True)["reactions_touching_an_essential_gene"]
    for rid, genes in hits.items():
        assert len(genes) == len(set(genes)), f"{rid} lists a gene more than once: {genes}"
    assert hits["ACALD"] == ["b1241 (adhE)"]
    assert hits["PFL"] == ["b0902 (pflA)", "b0903 (pflB)"]


def test_ackA_is_surfaced_as_a_blocker_the_shipped_three_never_touched(model):
    """ACKr <- b2296 (ackA) was found only because the real surface ran designs the
    shipped-three constructibility check did not contain."""
    hits = constructibility_disclosure(model, [{"knockouts": ["ACKr"]}], anaerobic=True)
    assert hits["reactions_touching_an_essential_gene"]["ACKr"] == ["b2296 (ackA)"]
    assert not constructibility_disclosure(
        model, [{"knockouts": ["ACKr"]}], anaerobic=False
    )["reactions_touching_an_essential_gene"], "ackA is dispensable aerobically"
