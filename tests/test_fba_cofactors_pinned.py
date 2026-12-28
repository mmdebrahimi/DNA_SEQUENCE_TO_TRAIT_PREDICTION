"""The census runner carries a COPY of COFACTORS because it runs where the package is absent.

This pins the copy to the package definition. Three divergent copies of this set is exactly how the
acetyl-CoA defect shipped (2026-12-29): the copies shared only 24 entries and each was missing what
the other had, so a carbon walk either tunnelled the nucleotide network or pruned the real acyl route.
"""
import ast
from pathlib import Path

from dna_decode.fba.design import COFACTORS

CENSUS = Path(__file__).resolve().parents[1] / "scripts" / "fba_designability_census.py"


def _literal(path, name="COFACTORS"):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and target.id == name:
                    return set(ast.literal_eval(node.value))
    return None


def test_census_copy_matches_the_package_definition():
    copy = _literal(CENSUS)
    assert copy is not None, "census runner no longer declares COFACTORS"
    assert copy == set(COFACTORS), (
        "census COFACTORS drifted from dna_decode.fba.design.COFACTORS; "
        "only-in-copy=%s only-in-package=%s"
        % (sorted(copy - set(COFACTORS)), sorted(set(COFACTORS) - copy))
    )


def test_acyl_carriers_are_NOT_currency():
    """accoa is the carbon backbone of every fatty-acid target, not currency.

    Including it pruned the CoA route and cost the better hexanoate design; this pins the decision so
    a future tidy-up cannot silently restore it.
    """
    for acyl in ("accoa", "accoa_x"):
        assert acyl not in COFACTORS, (
            "%s must NOT be a cofactor: it is a 2-carbon acyl carrier and the grand-precursor of "
            "fatty-acid targets. Measured: including it gave 141 candidates with ACALD and PTAr "
            "absent and a weaker design (1.964642 vs 3.91252)." % acyl
        )
    assert "coa" in COFACTORS, "free coenzyme A genuinely IS currency and should stay"


def test_both_historical_defect_classes_are_covered():
    """The two copies failed in OPPOSITE directions; the canonical set must fix both."""
    for nucleotide in ("gtp", "gdp", "utp", "ctp", "dttp"):   # the under-coverage defect
        assert nucleotide in COFACTORS, "%s missing -> the carbon walk tunnels the nucleotide network" % nucleotide
    for ion in ("mg2", "fe2", "zn2", "thf"):                   # the other copy's omission
        assert ion in COFACTORS, "%s missing -> traversed as if it carried the target's carbon" % ion
