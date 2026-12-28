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
    if len(rows) < a.expected or dupes or c["error"] or c["mixed_cap"]:
        rep["headline"] = None
        rep["REFUSED"] = []
        if len(rows) < a.expected:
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
    rep["designs"] = best

    rep["READING_RULES"] = {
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
