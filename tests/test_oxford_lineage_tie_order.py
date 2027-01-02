"""The reported top-5 error lineages must not depend on insertion order.

Two runs of `oxford_lineage_metrics` over IDENTICAL data reported different tail
entries -- ('7236', 2) in one, ('95', 2) in the other -- because `Counter.most_common`
breaks ties by insertion order and the insertion order came from iterating a set of
guuids. Same class as this repo's `.genes`-is-a-Python-set lesson: an unsorted tie makes
a published value vary with the hash seed.
"""
from collections import Counter

from scripts.oxford_lineage_metrics import top5_deterministic


def test_ties_break_on_the_sequence_type_string_not_insertion_order():
    a = Counter({"131": 58, "69": 5, "73": 5, "7236": 2, "95": 2, "12": 1})
    b = Counter()
    for k in ["95", "12", "7236", "73", "69", "131"]:   # reversed insertion
        b[k] = a[k]
    assert top5_deterministic(a) == top5_deterministic(b), "insertion order changed the report"


def test_the_bug_this_replaces_really_did_depend_on_insertion_order():
    """Non-vacuity: show `most_common` DOES diverge on the same two counters."""
    a = Counter({"131": 58, "69": 5, "73": 5, "7236": 2, "95": 2})
    b = Counter()
    for k in ["95", "7236", "73", "69", "131"]:
        b[k] = a[k]
    assert a.most_common(5) != b.most_common(5), "if this holds, the guard is pointless"


def test_order_is_count_descending_then_key_ascending():
    got = top5_deterministic(Counter({"9": 3, "10": 3, "2": 7}))
    assert got == [["2", 7], ["10", 3], ["9", 3]]   # "10" < "9" as STRINGS, deliberately


def test_returns_at_most_five():
    assert len(top5_deterministic(Counter({str(i): i for i in range(20)}))) == 5
