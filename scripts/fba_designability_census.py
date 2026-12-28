"""Per-target designability census. Self-contained: cobra only.

For each target: derive a competitor pool by FVA-CAPACITY rank over a depth-3
carbon neighbourhood (flux rank is retired -- non-reproducible on zero-flux
rivals), then search all k<=3 knockout subsets for coupled designs that
guarantee product at a growth floor.

RESUMABLE: appends one JSON line per finished target; a rerun skips any target
already present, so a killed run loses at most the target in flight.
"""
import argparse, itertools, json, os, sys, time
import cobra

BIOMASS = "BIOMASS_Ec_iML1515_core_75p37M"

# How close to the cap-th capacity a candidate may be and still be kept. Sits ~30x above the
# MEASURED 3.4e-07 same-process solver drift, so jitter cannot decide pool membership.
_CUT_TOL = 1e-5
COFACTORS = {  # PINNED to dna_decode.fba.design.COFACTORS by tests/test_fba_cofactors_pinned.py.
    # This file runs on a host without the package, so it carries a COPY. The test is what keeps
    # the copy honest -- three divergent copies of this set is exactly how the accoa defect shipped.
    "2dmmq8", "2dmmql8", "5mthf", "adp", "amp", "atp", "ca2", "cdp", "cl", "cmp", "co2", "coa",
    "cobalt2", "ctp", "cu2", "dadp", "damp", "datp", "dcdp", "dcmp", "dctp", "dgdp", "dgmp",
    "dgtp", "dtdp", "dtmp", "dttp", "fad", "fadh2", "fe2", "fe3", "fmn", "fmnh2", "gdp", "gmp",
    "gtp", "h", "h2o", "h2s", "hco3", "idp", "imp", "itp", "k", "mg2", "mlthf", "mn2", "mobd",
    "mql8", "mqn8", "na1", "nad", "nad_p", "nadh", "nadp", "nadph", "nh4", "ni2", "nmn", "no2",
    "no3", "o2", "pheme", "pi", "ppi", "pppi", "q8", "q8h2", "so4", "thf", "thmpp", "udp", "ump",
    "utp", "zn2",
}

def base(mid):
    for suf in ("_c","_p","_e"):
        if mid.endswith(suf):
            return mid[:-2]
    return mid

def _can_produce(r, tgt):
    """Can this reaction make `tgt`, in EITHER direction its bounds allow?

    The obvious test -- `r.metabolites[tgt] > 0` -- reads the direction the MODEL HAPPENS TO WRITE
    the reaction in, which is a convention, not a capability. MEASURED 2026-12-29: iML1515 writes
    the amino-acid transaminases DEGRADATIVELY, so the genuine biosynthetic producer carries a
    NEGATIVE coefficient on its own product --
        PHETA1  akg_c + phe__L_c <=> glu__L_c + phpyr_c   coef -1, bounds (-1000, 1000)
        TYRTA   akg_c + tyr__L_c <=> 34hpp_c + glu__L_c   coef -1, bounds (-1000, 1000)
        ILETA   akg_c + ile__L_c <=> 3mop_c  + glu__L_c   coef -1, bounds (-1000, 1000)
        HSDy    hom__L_c + nadp_c <=> aspsa_c + h_c + nadph_c  coef -1, bounds (-1000, 1000)
    -- and the written-direction test therefore skipped the reaction by which E. coli MAKES
    phenylalanine, tyrosine, isoleucine and homoserine. Those four landed in a set of 15 of 85
    census targets whose candidate pool came out EMPTY, which the runner would have written as a
    clean "0 designs" -- a false negative on a fifth of the census, for a reason that is a
    bookkeeping convention rather than biology.
    """
    coef = r.metabolites[tgt]
    return (coef > 0 and r.upper_bound > 0) or (coef < 0 and r.lower_bound < 0)

def neighbourhood(m, met_id, depth=3):
    tgt = m.metabolites.get_by_id(met_id)
    prod = [r for r in tgt.reactions
            if not r.id.startswith("EX_") and _can_produce(r, tgt)]
    tb = base(met_id)
    carbon = lambda r: [x for x in r.metabolites
                        if base(x.id) not in COFACTORS and base(x.id) != tb]
    frontier, seen, rx = set(), set(), set()
    for r in prod:
        frontier |= set(carbon(r))
    for _ in range(depth):
        nxt = set()
        for met in frontier:
            if met.id in seen:
                continue
            seen.add(met.id)
            for r in met.reactions:
                if r.id.startswith("EX_"):
                    continue
                rx.add(r.id)
                for m2 in carbon(r):
                    if m2.id not in seen:
                        nxt.add(m2)
        frontier = nxt
    keep = []
    for rid in rx - {r.id for r in prod}:
        r = m.reactions.get_by_id(rid)
        if len({base(x.id) for x in r.metabolites
                if base(x.id) not in COFACTORS}) <= 1:
            continue
        keep.append(rid)
    return keep

def capacity_rank(m, cands, cap):
    scored = []
    for rid in cands:
        r = m.reactions.get_by_id(rid)
        with m:
            m.objective = r
            m.objective_direction = "max"; hi = m.slim_optimize()
            m.objective_direction = "min"; lo = m.slim_optimize()
        hi = 0.0 if hi != hi else hi
        lo = 0.0 if lo != lo else lo
        c = max(abs(hi), abs(lo))
        if c > 1e-9:
            scored.append((c, rid))
    scored.sort(key=lambda t: (-t[0], t[1]))   # deterministic tiebreak by exact ties
    if len(scored) <= cap:
        return [rid for _, rid in scored]
    # TOLERANCE-EXTENDED CUT, not a hard top-N.
    #
    # Measured 2026-12-29 on server2: scoring the SAME 975 candidates TWICE in ONE process gives
    # different ranks -- max absolute drift 3.4e-07, but capacities cluster so densely near the
    # boundary that this reorders neighbours. ALCD2x and LDH_D swapped across the 72/73 boundary,
    # and ALCD2x is a member of the best lactate design, so a hard cut can silently drop a winning
    # candidate and the census would miss a design NON-DETERMINISTICALLY.
    #
    # Rounding the sort key was tried first and is NOT sufficient: it does not remove the
    # discontinuity, it relocates it, so a capacity sitting on a rounding boundary still flips.
    # (A synthetic test built from the measured drift failed against that version.)
    #
    # A tolerance comparison is robust instead: keep everything within _CUT_TOL of the cap-th
    # capacity. Jitter of 3.4e-07 against a tolerance of 1e-05 cannot move a candidate across the
    # boundary, because anything that close to the cut is kept either way. The pool only GROWS.
    cut = scored[cap - 1][0]
    return [rid for c, rid in scored if c >= cut - _CUT_TOL]

def search(m, ex_id, pool, floor, wt_guar):
    tgt = m.reactions.get_by_id(ex_id)
    best, n_designs = None, 0
    for k in (1, 2, 3):
        for sub in itertools.combinations(pool, k):
            with m:
                for rid in sub:
                    m.reactions.get_by_id(rid).knock_out()
                g = m.slim_optimize()
                if g != g or g <= 1e-9:
                    continue
                m.reactions.get_by_id(BIOMASS).lower_bound = floor * g
                m.objective = tgt
                m.objective_direction = "min"; lo = m.slim_optimize()
                if lo != lo or lo <= max(1e-6, wt_guar):
                    continue
                n_designs += 1
                # Compare LIKE FOR LIKE. The stored value is rounded, so comparing a RAW lo
                # against it let a 1e-7 solver difference read as a genuine improvement, which is
                # how two runs over an IDENTICAL pool reported different "best" designs.
                lo_r = round(lo, 6)
                # On an EXACT tie prefer the lexicographically smaller knockout tuple, so the
                # reported representative is deterministic. Without this the winner is whichever
                # tied design the pool ORDER reaches first, and pool order jitters: two real runs
                # over an IDENTICAL 72-reaction pool reported PFL+FUM+ALCD2x and PFL+MDH+ALCD2x,
                # both at exactly 15.63643, because FUM and MDH are consecutive steps on the same
                # blocked branch and are interchangeable here.
                cur = tuple(sorted(sub))
                if best is None or (lo_r, ) > (best["min_product"], ) or (
                        lo_r == best["min_product"] and cur < tuple(best["knockouts"])):
                    best = {"knockouts": list(cur), "min_product": lo_r, "growth": round(g, 6)}
    return n_designs, best

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default=r"D:\fba_census\iML1515.xml.gz")
    ap.add_argument("--targets", default="", help="comma-separated EX_ ids")
    ap.add_argument("--targets-file", default="",
                    help="file with one EX_ id per line. Preferred over --targets for a shard: "
                         "building a comma string over ssh means nested quoting, and a PowerShell "
                         "command with nested escaped quotes returns a parser error rather than output.")
    ap.add_argument("--cap", type=int, default=48)
    ap.add_argument("--floor", type=float, default=0.90)
    ap.add_argument("--out", required=True)
    ap.add_argument("--crash-after", type=int, default=-1,
                    help="TEST ONLY: hard-exit mid-target after N targets have been written, "
                         "simulating a kill. Exercises the resume path, which is otherwise unreachable.")
    ap.add_argument("--pool", default="", help="comma-separated reaction ids; OVERRIDES capacity derivation. Used to self-test search() against a known control.")
    a = ap.parse_args()

    if bool(a.targets) == bool(a.targets_file):
        ap.error("give exactly one of --targets or --targets-file")
    if a.targets_file:
        with open(a.targets_file, encoding="utf-8") as fh:
            target_list = [ln.strip() for ln in fh if ln.strip()]
        if not target_list:
            ap.error("--targets-file %s is empty" % a.targets_file)
    else:
        target_list = [t for t in a.targets.split(",") if t]
    print("targets: %d" % len(target_list), flush=True)

    done = set()
    if os.path.exists(a.out):
        for line in open(a.out, encoding="utf-8"):
            line = line.strip()
            if line:
                try:
                    done.add(json.loads(line)["target"])
                except Exception:
                    pass
    print("resume: %d target(s) already done" % len(done), flush=True)

    m = cobra.io.read_sbml_model(a.model)
    m.reactions.get_by_id("EX_o2_e").lower_bound = 0.0
    wt = m.slim_optimize()
    print("wt_growth %.6f  reactions %d" % (wt, len(m.reactions)), flush=True)

    n_written = 0
    for ex_id in target_list:
        if ex_id in done:
            print("skip %s (done)" % ex_id, flush=True)
            continue
        t0 = time.time()
        rec = {"target": ex_id, "cap": a.cap, "floor": a.floor}
        try:
            met_id = ex_id[3:-2] + "_c" if ex_id.startswith("EX_") else ex_id
            if met_id not in m.metabolites:
                met_id = ex_id[3:]          # already carries a compartment
            if a.pool:
                pool = [r for r in a.pool.split(",") if r in m.reactions]
                cands = pool
            else:
                cands = neighbourhood(m, met_id)
                pool = capacity_rank(m, cands, a.cap)
            # the wild type's own guaranteed product -- a design must BEAT it
            tgt = m.reactions.get_by_id(ex_id)
            with m:
                m.reactions.get_by_id(BIOMASS).lower_bound = a.floor * wt
                m.objective = tgt
                m.objective_direction = "min"; wtg = m.slim_optimize()
            wtg = 0.0 if wtg != wtg else wtg
            if not pool:
                # NO POOL COULD BE DERIVED -- the search never ran. This is NOT "no design exists";
                # writing it as n_designs=0 would be a false negative, and MEASURED 2026-12-29 it
                # would have hit 6 of 85 targets (15 before the producing-capability fix). The six
                # are metal chelates (fe3dcit, feenter) and outer-membrane macromolecules (enlipa,
                # eca4colipa) reached only by ABC transporters, so a reader must be able to tell
                # them apart from a target that WAS searched and came back empty.
                rec.update(n_candidates=len(cands), pool_size=0, n_designs=None, best=None,
                           pool_source=("override" if a.pool else "capacity"),
                           status="no_pool_derivable")
            else:
                if a.crash_after >= 0 and n_written == a.crash_after:
                    print("CRASH_INJECTED mid-target %s after %d written" % (ex_id, n_written),
                          flush=True)
                    os._exit(137)   # no cleanup, no except -- exactly what a kill does
                n, best = search(m, ex_id, pool, a.floor, wtg)
                rec.update(n_candidates=len(cands), pool_size=len(pool),
                           wt_guaranteed=round(wtg, 6), n_designs=n, best=best,
                           pool_source=("override" if a.pool else "capacity"), status="ok")
        except Exception as e:
            rec.update(status="error", error="%s: %s" % (type(e).__name__, e))
        rec["seconds"] = round(time.time() - t0, 1)
        with open(a.out, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec) + "\n")
        n_written += 1
        print(json.dumps(rec)[:220], flush=True)

if __name__ == "__main__":
    main()
