"""Aggregate the FBA designability census shards into a headline that cannot overstate itself.

Every rule below was FIXED BY MEASUREMENT during the census build, and each is encoded here rather
than left as prose, because prose silently omits one:

 (a) pool_size < cap  => the cap did NOT bind => the search was EXHAUSTIVE over the scorable pool,
     which is a STRONGER claim than "at least N". pool_size >= cap => it bound, and the count is a
     lower bound.
 (b) A zero is ALWAYS a failed search, never a theorem. Measured: 0 of 85 targets are impossible by
     construction at the run's own 0.90 floor, so no zero may be read as "cannot be forced".
 (c) Each guaranteed minimum is ITSELF a lower bound -- a better design may sit above the cap.
 (d) Report each minimum against that target's own wild-type ceiling. A target topping out at 1e-4
     can carry an arithmetically real and practically meaningless design.
 (e) The wild type guarantees ZERO of all 85 at the 0.90 floor, so every design is a gain from zero,
     never an improvement on a nonzero baseline.
 (f) Each reported triple is ONE REPRESENTATIVE of an equivalence class (FUM/MDH are interchangeable
     at identical flux), never the unique answer.

And it REFUSES a final headline on incomplete input, because the one thing that must not happen is a
partial run being reported as the finished census.
"""
import argparse, json, sys, os

def load(paths):
    rows, dupes = [], []
    seen = {}
    for p in paths:
        if not os.path.exists(p):
            continue
        with open(p) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                r = json.loads(line)
                t = r.get("target")
                if t in seen:
                    dupes.append(t)          # two shards wrote the same target -- a split defect
                seen[t] = r
                rows.append(r)
    return rows, sorted(set(dupes))

def classify(rows, declared_cap):
    """Classify each record against ITS OWN recorded cap, never the command-line one.

    Found by running this on real records from two different runs: a record produced at --cap 48 has
    pool_size 48, which against a declared cap of 80 reads as "pool below cap => exhaustive" when it
    was in fact cap-BOUND. That error runs in the direction that OVERSTATES the claim, so the record's
    own `cap` field is authoritative and a mixed-cap input is reported rather than averaged over.
    """
    out = {"designed": [], "zero": [], "no_pool": [], "error": [], "exhaustive": [], "cap_bound": [],
           "caps_seen": set(), "mixed_cap": False}
    for r in rows:
        out["caps_seen"].add(r.get("cap"))
        st = r.get("status")
        if st == "no_pool_derivable":
            out["no_pool"].append(r); continue
        if st != "ok":
            out["error"].append(r); continue
        n = r.get("n_designs")
        (out["designed"] if n else out["zero"]).append(r)
        ps = r.get("pool_size") or 0
        rc = r.get("cap", declared_cap)          # the RECORD's cap, authoritative
        (out["cap_bound"] if ps >= rc else out["exhaustive"]).append(r)
    out["mixed_cap"] = len({c for c in out["caps_seen"] if c is not None}) > 1
    out["caps_seen"] = sorted(c for c in out["caps_seen"] if c is not None)
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("shards", nargs="+")
    ap.add_argument("--cap", type=int, required=True)
    ap.add_argument("--unrealisable",
                    help="JSON from scripts/fba_unrealisable_reactions.py. FLAGS any design whose "
                         "knockouts include a reaction that cannot be a genome edit (no gene rule, "
                         "or a biomass pseudo-reaction). It FLAGS, never drops -- the reaction-level "
                         "result stays a valid answer to the reaction-level question.")
    ap.add_argument("--interim", action="store_true",
                    help="read a RUNNING census: re-denominate the headline over the records that "
                         "exist instead of refusing. The claim becomes 'of the N measured so far', "
                         "never 'of 85'. Does NOT lift the duplicate / status / mixed-cap refusals, "
                         "which are defects rather than incompleteness. Stamps NOT_THE_CENSUS.")
    ap.add_argument("--expected", type=int, required=True,
                    help="how many targets the run was launched over; a shortfall REFUSES the headline")
    ap.add_argument("--ceilings", default="", help="JSON {target: wt_max_at_floor} for rule (d)")
    ap.add_argument("--out", default="")
    a = ap.parse_args()

    rows, dupes = load(a.shards)
    c = classify(rows, a.cap)
    searchable = len(c["designed"]) + len(c["zero"])
    ceil = json.load(open(a.ceilings)) if a.ceilings and os.path.exists(a.ceilings) else {}

    rep = {
        "schema": "fba-census-report-v1", "cap": a.cap,
        "n_records": len(rows), "n_expected": a.expected,
        "duplicate_targets_across_shards": dupes,
        "searchable": searchable,
        "with_designs": len(c["designed"]), "zero_designs": len(c["zero"]),
        "no_pool_derivable": len(c["no_pool"]), "errors": len(c["error"]),
        "cap_did_NOT_bind_exhaustive_over_pool": len(c["exhaustive"]),
        "cap_bound_count_is_a_lower_bound": len(c["cap_bound"]),
        "caps_seen_in_records": c["caps_seen"],
    }

    # (a) the headline, and WHICH claim it supports
    incomplete = len(rows) < a.expected
    if a.interim and incomplete:
        # Re-denominate rather than refuse. The headline must never imply the full census:
        # it names the measured count as its own denominator and carries a loud marker.
        rep["INTERIM"] = {
            "NOT_THE_CENSUS": ("this is a RUNNING census read mid-flight -- %d of %d targets have "
                               "finished. Every figure below is denominated over those %d, never "
                               "over %d, and a target still running may yet admit a design."
                               % (len(rows), a.expected, len(rows), a.expected)),
            "n_measured": len(rows), "n_expected": a.expected,
            "n_not_yet_measured": a.expected - len(rows),
            "the_remainder_is_not_a_zero": ("an unmeasured target is NOT a zero-design target -- it "
                                            "is unmeasured. Do not add the two."),
            "cheap_targets_finish_first_is_FALSE_here": ("targets are not ordered by cost, so the "
                                                         "measured set is NOT a cheap-biased sample "
                                                         "and NOT a random one either -- it is "
                                                         "whatever the shard order reached."),
        }
    if (incomplete and not a.interim) or dupes or c["error"] or c["mixed_cap"]:
        rep["headline"] = None
        rep["REFUSED"] = []
        # Under --interim incompleteness is NOT a refusal reason -- the refusal came from a
        # DEFECT (duplicate / bad status / mixed cap). Listing it anyway states a true fact
        # about the data as a false reason for the verdict.
        if incomplete and not a.interim:
            rep["REFUSED"].append("INCOMPLETE: %d of %d records -- a partial run is not the census"
                                  % (len(rows), a.expected))
        if dupes:
            rep["REFUSED"].append("DUPLICATE targets across shards: %s -- the split is defective" % dupes)
        if c["mixed_cap"]:
            rep["REFUSED"].append("MIXED CAPS across records %s -- one headline cannot describe searches "
                                  "of different widths" % c["caps_seen"])
        if c["error"]:
            rep["REFUSED"].append("%d record(s) with status != ok" % len(c["error"]))
    else:
        rep["headline"] = ("at least %d of %d searchable targets admit a growth-coupled design at "
                           "<=3 knockouts" % (len(c["designed"]), searchable))

    # (d) each minimum against its OWN ceiling, flagging the arithmetically-real-but-meaningless
    best = []
    for r in sorted(c["designed"], key=lambda x: -(x["best"] or {}).get("min_product", 0)):
        b = r["best"]; t = r["target"]
        cap_t = ceil.get(t)
        row = {"target": t, "min_product": b["min_product"], "growth": b["growth"],
               "knockouts": b["knockouts"], "n_designs": r["n_designs"],
               "pool_size": r.get("pool_size"),
               "cap_used_for_this_record": r.get("cap"),
               "search_was": ("exhaustive over the scorable pool"
                              if (r.get("pool_size") or 0) < r.get("cap", a.cap)
                              else "bounded by its own cap %s, so this is a LOWER bound" % r.get("cap", a.cap)),
               "representative_of_an_equivalence_class": True}
        if cap_t is not None:
            row["wt_ceiling_at_floor"] = cap_t
            row["fraction_of_wt_ceiling"] = round(b["min_product"] / cap_t, 4) if cap_t > 0 else None
            if cap_t < 1e-3:
                row["PRACTICALLY_MEANINGLESS"] = ("wild-type ceiling is %g -- a design here is "
                                                  "arithmetically real and practically meaningless" % cap_t)
        best.append(row)
    # Flag designs that cannot be realised as a GENOME edit. The census filters candidates on
    # graph topology and capacity but NOT on "could you actually delete this in a cell" -- a filter
    # design.py has at two sites ("A strain design must be a GENETIC edit"). Measured 2026-12-29:
    # capacity ranking incidentally removes MOST orphans (8 candidates -> 1 pool member on one
    # target, 0 biomass survivors on two), so the impact is far below the candidate rate.
    if a.unrealisable:
        with open(a.unrealisable) as f:
            unreal = set(json.load(f)["unrealisable_union"])
        n_flagged = 0
        for row in best:
            bad = sorted(set(row.get("knockouts") or []) & unreal)
            if bad:
                n_flagged += 1
                row["NOT_A_GENOME_EDIT"] = (
                    "knockout(s) %s cannot be realised by any gene deletion (no gene rule, or a "
                    "biomass pseudo-reaction), so this representative is not a strain design"
                    % ", ".join(bad))
                row["unrealisable_knockouts"] = bad
        rep["genome_realisability"] = {
            "source": a.unrealisable, "n_unrealisable_reactions": len(unreal),
            "n_designs_flagged": n_flagged, "n_designs_checked": len(best),
            "THIS_FLAGS_THE_REPRESENTATIVE_ONLY": (
                "each row is ONE representative of an equivalence class; a target whose "
                "representative is flagged may still have a realisable sibling design that this "
                "census did not record. A flag is therefore NOT a zero."),
            "direction_of_the_defect": (
                "the missing filter can only ADD candidates, so it can only OVER-count "
                "designability -- the dangerous direction, which is why this flag exists"),
        }
    rep["designs"] = best

    # (f) SPLIT THE ZEROS. A bare zero count is uninterpretable: a zero whose cap did NOT bind is
    # a COMPLETE search over the scorable set and is as settled as this instrument can make it,
    # while a zero whose cap BOUND left candidates unreached and is weak evidence. Reported as the
    # EXACT count of candidates never reached, NOT as a coverage percentage -- the percentage needs
    # a scorable denominator nobody measured, and against n_candidates it reads 9.7% for a target
    # whose search was in fact COMPLETE, i.e. it understates exactly the case we are sure about.
    zdet, settled, unsearched = [], 0, 0
    for r in sorted(c["zero"], key=lambda x: -(x.get("n_candidates") or 0)):
        rc = r.get("cap", a.cap)
        ps, nc = r.get("pool_size") or 0, r.get("n_candidates")
        is_settled = ps < rc
        zdet.append({"target": r["target"], "n_candidates": nc, "pool_size": ps,
                     "cap_used_for_this_record": r.get("cap"),
                     # n_candidates - pool_size means DIFFERENT things on the two branches, and
                     # one field for both would imply the settled search missed something:
                     #   settled  -> the excluded ones are UNSCORABLE (capacity <= 1e-9). Correctly
                     #               excluded, not missed. Nothing scorable went unreached.
                     #   cap-bound-> the excluded set MIXES unscorable with scorable-but-evicted, so
                     #               the count is an UPPER bound on what the cap actually cost.
                     ("candidates_excluded_as_unscorable" if is_settled
                      else "candidates_not_in_pool_UPPER_bound_on_cap_eviction"):
                         (nc - ps) if nc is not None else None,
                     "scorable_candidates_never_reached": 0 if is_settled else "unmeasured -- the "
                         "scorable count is not recorded for a cap-bound target",
                     "SETTLED_complete_search_over_the_scorable_set": is_settled,
                     "reading": ("the cap did NOT bind, so every scorable candidate was searched -- "
                                 "no design exists at <=3 knockouts in this pool, under this floor "
                                 "and condition")
                                if is_settled else
                                ("the cap BOUND, so %s candidate(s) were never reached -- this zero "
                                 "is WEAK evidence and is a pass-2 candidate"
                                 % ((nc - ps) if nc is not None else "an unrecorded number of"))})
        settled += 1 if is_settled else 0
        unsearched += 0 if is_settled else 1
    rep["zero_designs_detail"] = zdet
    rep["zero_split"] = {"settled_complete_search": settled, "truncated_weak_evidence": unsearched,
                         "note": ("only the TRUNCATED zeros are pass-2 candidates; re-running a settled "
                                  "zero at a wider cap reproduces a known answer")}

    rep["READING_RULES"] = {
        "the_search_is_REACTION_level_not_GENE_level": (
            "every knockout here is a REACTION knockout. A GENOME edit is a GENE deletion, and "
            "closing one reaction usually needs SEVERAL gene deletions because of isozymes -- "
            "measured 2026-12-29 on the published D-lactate designs, a 3-reaction design is SIX "
            "gene deletions (wiki/fba_gene_level_realisation_2026-12-29.json). Translation was "
            "FAVOURABLE for that one target (all 8 designs survived, 2 got stronger because a gene "
            "also closes a sibling reaction the reaction-level design left open) -- but that is ONE "
            "target, and nothing here licenses assuming it for the others. Never quote a knockout "
            "count as a genome-edit count."),
        "a_zero_is_never_a_theorem": ("0 of 85 targets are impossible by construction at the run's 0.90 "
            "floor, so a zero means NO DESIGN FOUND IN THE SEARCHED POOL AT DEPTH <=3 under this one "
            "condition and floor -- never 'this product cannot be forced'"),
        "each_minimum_is_itself_a_lower_bound": ("a better design may sit above the cap; the measured "
            "requirement on the one target where it is known was rank 77 of 756"),
        "baseline_is_zero": "the wild type guarantees NONE of any of these products at the 0.90 floor",
        "triples_are_representatives": "FUM and MDH are interchangeable at identical flux; others may be too",
        "depth_limit": ("<=3 knockouts. A target needing 4+ reports ZERO and a higher cap will NOT fix it "
            "-- a depth failure and a breadth failure are INDISTINGUISHABLE in this output"),
        "no_pool_derivable_is_not_a_measured_zero": "those targets were never searched",
    }
    s = json.dumps(rep, indent=1)
    print(s)
    if a.out:
        open(a.out, "w").write(s)
    return 0 if rep.get("headline") else 3

if __name__ == "__main__":
    sys.exit(main())
