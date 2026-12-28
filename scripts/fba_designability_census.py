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

def neighbourhood(m, met_id, depth=3):
    tgt = m.metabolites.get_by_id(met_id)
    prod = [r for r in tgt.reactions
            if not r.id.startswith("EX_") and r.metabolites[tgt] > 0]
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
    scored.sort(key=lambda t: (-t[0], t[1]))   # deterministic tiebreak by id
    return [rid for _, rid in scored[:cap]]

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
                if best is None or lo > best["min_product"]:
                    best = {"knockouts": list(sub), "min_product": round(lo, 6),
                            "growth": round(g, 6)}
    return n_designs, best

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default=r"D:\fba_census\iML1515.xml.gz")
    ap.add_argument("--targets", required=True, help="comma-separated EX_ ids")
    ap.add_argument("--cap", type=int, default=48)
    ap.add_argument("--floor", type=float, default=0.90)
    ap.add_argument("--out", required=True)
    ap.add_argument("--crash-after", type=int, default=-1,
                    help="TEST ONLY: hard-exit mid-target after N targets have been written, "
                         "simulating a kill. Exercises the resume path, which is otherwise unreachable.")
    ap.add_argument("--pool", default="", help="comma-separated reaction ids; OVERRIDES capacity derivation. Used to self-test search() against a known control.")
    a = ap.parse_args()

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
    for ex_id in [t for t in a.targets.split(",") if t]:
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
