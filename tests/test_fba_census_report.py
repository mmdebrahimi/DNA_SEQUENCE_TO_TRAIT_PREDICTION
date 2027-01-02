"""The census aggregator must refuse to overstate, and must not refuse everything."""
import json, subprocess, sys, textwrap
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "fba_census_report.py"

def _rec(target, cap=80, pool=80, designs=5, mn=10.0, status="ok"):
    return {"target": target, "cap": cap, "floor": 0.9, "n_candidates": 900, "pool_size": pool,
            "wt_guaranteed": 0.0, "n_designs": designs, "status": status,
            "best": ({"knockouts": ["A", "B", "C"], "min_product": mn, "growth": 0.1} if designs else None)}

def _run(tmp, recs, cap=80, expected=None, ceilings=None):
    p = tmp / "s.jsonl"
    p.write_text("\n".join(json.dumps(r) for r in recs) + "\n")
    args = [sys.executable, str(SCRIPT), str(p), "--cap", str(cap),
            "--expected", str(expected if expected is not None else len(recs))]
    if ceilings:
        cp = tmp / "c.json"; cp.write_text(json.dumps(ceilings)); args += ["--ceilings", str(cp)]
    r = subprocess.run(args, capture_output=True, text=True)
    return r.returncode, json.loads(r.stdout)

def test_complete_single_cap_input_PRODUCES_a_headline(tmp_path):
    """NON-VACUITY: a checker that only ever refuses is worthless."""
    code, d = _run(tmp_path, [_rec("EX_a_e"), _rec("EX_b_e")])
    assert code == 0 and d["headline"] and "at least 2 of 2" in d["headline"]

def test_partial_input_REFUSES(tmp_path):
    code, d = _run(tmp_path, [_rec("EX_a_e")], expected=85)
    assert code == 3 and d["headline"] is None
    assert any("INCOMPLETE" in x for x in d["REFUSED"])

def test_duplicate_target_across_shards_REFUSES(tmp_path):
    code, d = _run(tmp_path, [_rec("EX_a_e"), _rec("EX_a_e")], expected=2)
    assert code == 3 and any("DUPLICATE" in x for x in d["REFUSED"])

def test_mixed_caps_REFUSE_because_one_headline_cannot_cover_two_widths(tmp_path):
    code, d = _run(tmp_path, [_rec("EX_a_e", cap=80), _rec("EX_b_e", cap=48)])
    assert code == 3 and any("MIXED CAPS" in x for x in d["REFUSED"])
    assert d["caps_seen_in_records"] == [48, 80]

def test_the_record_s_OWN_cap_decides_exhaustive_vs_bound(tmp_path):
    """THE DEFECT THIS PINS, found by running the tool on two real runs' records:

    a record produced at cap 48 has pool_size 48. Classified against a COMMAND-LINE cap of 80 it reads
    'pool below cap, so the search was exhaustive' when it was in fact cap-BOUND. That error runs in the
    direction that OVERSTATES the claim, so the record's own cap must win.
    """
    code, d = _run(tmp_path, [_rec("EX_hxa_e", cap=48, pool=48)], cap=80, expected=1)
    assert code == 0
    assert d["cap_bound_count_is_a_lower_bound"] == 1, "pool 48 at its OWN cap 48 is BOUND, not exhaustive"
    assert d["cap_did_NOT_bind_exhaustive_over_pool"] == 0
    assert "bounded by its own cap 48" in d["designs"][0]["search_was"]

def test_a_genuinely_short_pool_IS_reported_exhaustive(tmp_path):
    """The other direction: pool strictly below its own cap really is exhaustive over the pool."""
    code, d = _run(tmp_path, [_rec("EX_c_e", cap=80, pool=31)], expected=1)
    assert code == 0 and d["cap_did_NOT_bind_exhaustive_over_pool"] == 1
    assert "exhaustive over the scorable pool" in d["designs"][0]["search_was"]

def test_zero_design_target_is_never_called_impossible(tmp_path):
    code, d = _run(tmp_path, [_rec("EX_a_e", designs=5), _rec("EX_z_e", designs=0)])
    assert d["zero_designs"] == 1
    note = d["READING_RULES"]["a_zero_is_never_a_theorem"]
    assert "never" in note and "cannot be forced" in note

def test_no_pool_derivable_is_excluded_from_searchable(tmp_path):
    recs = [_rec("EX_a_e"), dict(_rec("EX_n_e"), status="no_pool_derivable", n_designs=None, best=None)]
    code, d = _run(tmp_path, recs)
    assert d["searchable"] == 1 and d["no_pool_derivable"] == 1
    assert "at least 1 of 1" in d["headline"]

def test_minimum_is_reported_against_its_own_wild_type_ceiling(tmp_path):
    code, d = _run(tmp_path, [_rec("EX_a_e", mn=15.0)], ceilings={"EX_a_e": 20.0})
    assert d["designs"][0]["fraction_of_wt_ceiling"] == 0.75

def test_a_meaningless_ceiling_is_flagged(tmp_path):
    code, d = _run(tmp_path, [_rec("EX_dxylnt_e", mn=1e-5)], ceilings={"EX_dxylnt_e": 0.000105})
    assert "PRACTICALLY_MEANINGLESS" in d["designs"][0]


# ---- the zero split: a bare zero count cannot distinguish settled from unsearched ----

def _zero_rec(target, n_cand, pool, cap=80):
    return {"target": target, "cap": cap, "floor": 0.9, "n_candidates": n_cand,
            "pool_size": pool, "wt_guaranteed": 0.0, "n_designs": 0, "best": None,
            "pool_source": "capacity", "status": "ok", "seconds": 1.0}


def test_a_settled_zero_reports_no_scorable_candidate_unreached(tmp_path):
    """Cap did NOT bind -> the pool IS the scorable set, so nothing scorable went unsearched.

    The excluded candidates are UNSCORABLE and must not be reported under a name that implies
    the search missed them -- that was the live defect this test pins.
    """
    _, rep = _run(tmp_path, [_zero_rec("EX_a_e", 61, 28)], expected=1)
    z = rep["zero_designs_detail"][0]
    assert z["SETTLED_complete_search_over_the_scorable_set"] is True
    assert z["scorable_candidates_never_reached"] == 0
    assert z["candidates_excluded_as_unscorable"] == 33
    assert "candidates_not_in_pool_UPPER_bound_on_cap_eviction" not in z


def test_a_cap_bound_zero_reports_an_upper_bound_and_refuses_a_scorable_count(tmp_path):
    """Cap BOUND -> the excluded set mixes unscorable with evicted, so the count is an UPPER
    bound, and the scorable-unreached figure is honestly unmeasured rather than guessed."""
    _, rep = _run(tmp_path, [_zero_rec("EX_b_e", 451, 89)], expected=1)
    z = rep["zero_designs_detail"][0]
    assert z["SETTLED_complete_search_over_the_scorable_set"] is False
    assert z["candidates_not_in_pool_UPPER_bound_on_cap_eviction"] == 362
    assert isinstance(z["scorable_candidates_never_reached"], str)
    assert "candidates_excluded_as_unscorable" not in z


def test_pool_may_EXCEED_the_cap_and_still_classify_as_cap_bound(tmp_path):
    """Measured on real data: the tolerance-extended cut gave pool 118 against cap 80. A rule
    written as `pool_size == cap` would have mis-classified it as exhaustive."""
    _, rep = _run(tmp_path, [_zero_rec("EX_c_e", 909, 118)], expected=1)
    z = rep["zero_designs_detail"][0]
    assert z["SETTLED_complete_search_over_the_scorable_set"] is False


def test_zero_split_counts_both_kinds_and_is_not_vacuous(tmp_path):
    _, rep = _run(tmp_path, [_zero_rec("EX_a_e", 61, 28), _zero_rec("EX_b_e", 451, 89),
                             _zero_rec("EX_c_e", 70, 30)], expected=3)
    assert rep["zero_split"]["settled_complete_search"] == 2
    assert rep["zero_split"]["truncated_weak_evidence"] == 1


def test_all_settled_reports_zero_truncated_so_the_split_can_come_out_either_way(tmp_path):
    _, rep = _run(tmp_path, [_zero_rec("EX_a_e", 61, 28), _zero_rec("EX_c_e", 70, 30)], expected=2)
    assert rep["zero_split"]["truncated_weak_evidence"] == 0
    assert rep["zero_split"]["settled_complete_search"] == 2


# ---- --interim: read a RUNNING census without letting it read as the finished one ----

def _run_i(tmp, recs, cap=80, expected=85):
    p = tmp / "s.jsonl"
    p.write_text("\n".join(json.dumps(r) for r in recs) + "\n")
    r = subprocess.run([sys.executable, str(SCRIPT), str(p), "--cap", str(cap),
                        "--expected", str(expected), "--interim"], capture_output=True, text=True)
    return r.returncode, json.loads(r.stdout)


def test_without_interim_a_partial_run_still_REFUSES(tmp_path):
    """The default must be unchanged -- interim is opt-in, never the fallback."""
    code, d = _run(tmp_path, [_rec("EX_a_e")], expected=85)
    assert code == 3 and d["headline"] is None
    assert any("INCOMPLETE" in x for x in d["REFUSED"])


def test_interim_redenominates_the_headline_over_what_was_MEASURED(tmp_path):
    """The claim must say 'of 2', never 'of 85' -- the denominator is the measured set."""
    code, d = _run_i(tmp_path, [_rec("EX_a_e"), _rec("EX_b_e")], expected=85)
    assert code == 0 and d["headline"]
    assert "of 2" in d["headline"] and "of 85" not in d["headline"]
    assert d["INTERIM"]["n_measured"] == 2 and d["INTERIM"]["n_not_yet_measured"] == 83


def test_interim_does_NOT_lift_the_duplicate_refusal(tmp_path):
    """A duplicate is a DEFECT, not incompleteness -- interim must not be a way past it."""
    code, d = _run_i(tmp_path, [_rec("EX_a_e"), _rec("EX_a_e")], expected=85)
    assert code == 3 and d["headline"] is None
    assert any("DUPLICATE" in x for x in d["REFUSED"])


def test_interim_does_NOT_lift_the_mixed_cap_refusal(tmp_path):
    a, b = _rec("EX_a_e"), _rec("EX_b_e")
    b["cap"] = 48
    code, d = _run_i(tmp_path, [a, b], expected=85)
    assert code == 3 and d["headline"] is None
    assert any("MIXED CAPS" in x for x in d["REFUSED"])


def test_a_refusal_under_interim_names_only_the_REAL_cause(tmp_path):
    """Incompleteness is not why it refused, so listing it states a true fact as a false
    reason. Pins the degraded-branch-must-name-its-condition rule at this surface."""
    code, d = _run_i(tmp_path, [_rec("EX_a_e"), _rec("EX_a_e")], expected=85)
    assert not any("INCOMPLETE" in x for x in d["REFUSED"])
    assert "INTERIM" in d   # the data IS incomplete and still says so, in its own block


def test_interim_on_a_COMPLETE_run_is_a_no_op(tmp_path):
    """Passing --interim when nothing is missing must change nothing -- no INTERIM block,
    no altered headline. Otherwise the flag would taint a finished census."""
    recs = [_rec("EX_a_e"), _rec("EX_b_e")]
    code_i, di = _run_i(tmp_path, recs, expected=2)
    code_s, ds = _run(tmp_path, recs, expected=2)
    assert code_i == 0 and code_s == 0
    assert "INTERIM" not in di
    assert di["headline"] == ds["headline"]


# ---- --unrealisable: a design can couple and still not be a genome edit ----

def _design_rec(target, knockouts):
    r = _rec(target)
    r["n_designs"] = 1
    r["best"] = {"knockouts": list(knockouts), "min_product": 5.0, "growth": 0.1,
                 "max_product": 9.0}
    return r


def _unreal_file(tmp, ids):
    p = tmp / "u.json"
    p.write_text(json.dumps({"unrealisable_union": list(ids)}))
    return p


def _run_u(tmp, recs, unreal_ids, expected=None):
    p = tmp / "s.jsonl"
    p.write_text("\n".join(json.dumps(r) for r in recs) + "\n")
    r = subprocess.run([sys.executable, str(SCRIPT), str(p), "--cap", "80",
                        "--expected", str(expected if expected is not None else len(recs)),
                        "--unrealisable", str(_unreal_file(tmp, unreal_ids))],
                       capture_output=True, text=True)
    return r.returncode, json.loads(r.stdout)


def test_a_design_containing_an_unrealisable_reaction_is_FLAGGED(tmp_path):
    """LALDO3 has no gene rule and was MEASURED surviving capacity ranking into a real pool."""
    code, d = _run_u(tmp_path, [_design_rec("EX_a_e", ["PTAr", "LALDO3", "PFL"])], ["LALDO3"])
    assert code == 0
    row = d["designs"][0]
    assert row["unrealisable_knockouts"] == ["LALDO3"]
    assert "NOT_A_GENOME_EDIT" in row
    assert d["genome_realisability"]["n_designs_flagged"] == 1


def test_a_gene_closable_design_is_NOT_flagged(tmp_path):
    """Non-vacuity in the other direction -- a flag that fires on everything says nothing."""
    code, d = _run_u(tmp_path, [_design_rec("EX_a_e", ["PTAr", "ACALD", "PFL"])], ["LALDO3"])
    row = d["designs"][0]
    assert "NOT_A_GENOME_EDIT" not in row and "unrealisable_knockouts" not in row
    assert d["genome_realisability"]["n_designs_flagged"] == 0


def test_the_flag_DOES_NOT_DROP_the_record_or_change_the_headline(tmp_path):
    """Load-bearing: the reaction-level result is still a valid answer to the reaction-level
    question. Flagging must not silently delete it, or the headline would move."""
    recs = [_design_rec("EX_a_e", ["PTAr", "LALDO3", "PFL"])]
    _, flagged = _run_u(tmp_path, recs, ["LALDO3"])
    _, plain = _run(tmp_path, recs)
    assert flagged["headline"] == plain["headline"]
    assert len(flagged["designs"]) == len(plain["designs"]) == 1
    assert flagged["designs"][0]["min_product"] == plain["designs"][0]["min_product"]


def test_without_the_flag_there_is_NO_realisability_block(tmp_path):
    """Opt-in: the default report is byte-comparable to before this feature existed."""
    _, d = _run(tmp_path, [_design_rec("EX_a_e", ["PTAr", "LALDO3", "PFL"])])
    assert "genome_realisability" not in d
    assert "NOT_A_GENOME_EDIT" not in d["designs"][0]


def test_a_zero_design_record_reports_CHECKED_ZERO_not_a_clean_bill(tmp_path):
    """The real 4-record run checked 0 designs. That must read as 'examined nothing', never
    as 'nothing wrong' -- the passed-while-checking-nothing trap."""
    _, d = _run_u(tmp_path, [_rec("EX_a_e", designs=0)], ["LALDO3"])
    g = d["genome_realisability"]
    assert g["n_designs_checked"] == 0 and g["n_designs_flagged"] == 0
