"""A shipped CLI that writes an indented example block into its --help must render it as written.

argparse REWRAPS `description=` unless given a raw formatter, which runs adjacent example
lines together: `dna-motility --genes fliC,motA,motB  # -> NON-MOTILE  dna-motility` reads as
one command. The examples are the most-read part of --help, so a collapsed block is a
user-facing defect, not cosmetics. Scoped to the shipped package CLIs; the ~175 internal
scripts under scripts/ share the pattern and are deliberately out of scope.
"""
import ast
import pathlib
import pytest

PKG = pathlib.Path(__file__).resolve().parents[1] / "dna_decode"
CLIS = sorted(PKG.glob("*/cli.py"))


def _has_indented_example_block(doc: str) -> bool:
    return any(line.startswith("    ") and line.strip() for line in (doc or "").splitlines())


def _uses_raw_formatter(src: str) -> bool:
    return "RawDescriptionHelpFormatter" in src or "RawTextHelpFormatter" in src


def test_there_are_shipped_clis_to_check():
    assert len(CLIS) >= 20, f"expected the shipped CLI surface, found {len(CLIS)}"


@pytest.mark.parametrize("path", CLIS, ids=lambda p: p.parent.name)
def test_an_example_block_in_help_is_not_collapsed_by_argparse(path):
    src = path.read_text(encoding="utf-8")
    doc = ast.get_docstring(ast.parse(src)) or ""
    if "description=__doc__" not in src or not _has_indented_example_block(doc):
        pytest.skip("no indented example block reaches --help")
    assert _uses_raw_formatter(src), (
        f"{path.parent.name}/cli.py puts an indented example block in --help but uses the default "
        "argparse formatter, which rewraps it into one paragraph. Pass "
        "formatter_class=argparse.RawDescriptionHelpFormatter."
    )


def test_the_check_is_not_vacuous():
    """At least one shipped CLI must actually be exercised, or the guard proves nothing."""
    exercised = [p.parent.name for p in CLIS
                 if "description=__doc__" in (s := p.read_text(encoding="utf-8"))
                 and _has_indented_example_block(ast.get_docstring(ast.parse(s)) or "")]
    assert exercised, "every CLI skipped -- the guard would pass over an empty set"
