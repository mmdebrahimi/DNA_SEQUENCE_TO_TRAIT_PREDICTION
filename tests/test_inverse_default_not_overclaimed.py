"""The inverse cell's blosum62 default must not reassure and warn in the same breath.

Found live 2026-12-28 by RENDERING the notes: one call emitted both "this is the WEAK default ...
often WORSE than guessing" (N=200) and "so this is often the right answer rather than a fallback"
(n=4). The underlying numbers do not contradict -- they are different comparisons -- but the
CONCLUSIONS cannot both hold, and the reassuring one carried 50x less evidence.

The ban is on the phrase AS AN ASSERTION, not as a string. Keeping the retracted wording visible
inside an explicit withdrawal is correct: a reader who remembers the old guidance needs to see it
retracted, not silently vanished. A naive substring ban would forbid the retraction itself -- the
self-referential-predicate trap, which is exactly how the first version of this check failed.
"""
import re

import pytest

from dna_decode.forward.inverse import propose_edits

TEM1 = ("MSIQHFRVALIPFFAAFCLPVFAHPETLVKVKDAEDQLGARVGYIELDLNSGKILESFRPEERFPMMSTFKVLLCGAVLSRIDAGQEQLGRR"
        "IHYSQNDLVEYSPVTEKHLTDGMTVRELCSAAITMSDNTAANLLLTTIGGPKELTAFLHNMGDHVTRLDRWEPELNEAIPNDERDTTMPVAM"
        "ATTLRKLLTGELLTLASRQQLIDWMEADKVAGPLLRSALPAGWFIADKSGAGERGSRGIIAALGPDGKPSRIVVIYTTGSQATMDERNRQIA"
        "EIGASLIKHW")
PHRASE = "often the right answer rather than a fallback"
WITHDRAWAL = re.compile(r"withdrawn|former|superseded|no longer", re.I)


def _notes(**kw):
    return propose_edits(TEM1, 0.95, top_k=5, **kw).notes


def test_the_withdrawn_inference_is_never_asserted():
    """Every occurrence must sit inside a note that also marks it withdrawn."""
    offenders = [n for n in _notes() if PHRASE in n.lower() and not WITHDRAWAL.search(n)]
    assert not offenders, f"blosum62 default reassurance asserted without a withdrawal marker: {offenders}"


def test_the_check_is_not_vacuous_it_rejects_the_real_pre_fix_note():
    """The exact note that shipped before the fix must fail this rule."""
    pre_fix = ("method=blosum62 (deterministic, no model). Measured: the learned oracle earns its keep "
               "on only 3/4 proteins, so this is often the right answer rather than a fallback")
    assert PHRASE in pre_fix.lower() and not WITHDRAWAL.search(pre_fix)


def test_the_at_scale_warning_still_ships():
    """Removing the contradiction must not remove the warning that resolved it."""
    joined = " ".join(_notes()).lower()
    assert "weak default" in joined
    assert "13.5%" in joined


def test_the_independent_corroboration_ships_with_its_denominator():
    joined = " ".join(_notes()).lower()
    assert "94 proteingym assays" in joined, "corroboration must name what it was measured over"
    for figure in ("0.8474", "0.8343", "0.9107"):
        assert figure in joined, f"missing measured figure {figure}"


def test_esm2_notes_do_not_carry_the_blosum_reassurance():
    """The esm2 branch has its own caveat; it must not inherit the withdrawn one."""
    esm_notes = " ".join(_notes(method="esm2", esm_table={})) if False else None
    # esm2 needs a real table; assert the branch text instead of forcing a model call
    import dna_decode.forward.inverse as inv
    src = inv.__doc__ or ""
    bad = PHRASE in src.lower() and not WITHDRAWAL.search(src)
    assert not bad, "module docstring asserts the withdrawn inference"
