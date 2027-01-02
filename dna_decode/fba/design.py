"""Growth-COUPLED strain design — the DESIGN direction of the FBA cell.

The rest of `fba/` answers "given an edit, what happens?" (edit -> growth / essentiality). This module
answers the inverse, which is what strain engineering actually needs:

    given a PRODUCT, which gene knockouts make producing it NECESSARY for the cell to grow?

That property is **growth coupling**, and it is the thing that makes an engineered strain stable: if the
product can only be made when the cell grows, then selection for growth selects for production, instead
of fighting it. The test is a two-sided LP at a fixed growth floor:

    fix   biomass >= growth_frac * THIS STRAIN'S OWN maximum growth   (near-optimal, e.g. 90%)
    then  MINIMISE the product exchange   -> `min_flux`
    and   MAXIMISE the product exchange   -> `max_flux`

`min_flux > 0` means **every** flux distribution that grows at that rate also secretes the product —
production is obligatory, not merely allowed. `max_flux > 0` with `min_flux == 0` means the cell *can*
make it and *can* avoid it; that is the un-engineered case and is NOT a design.

Honest scope, stated once and stamped into every record:
  * This is a stoichiometric prediction. A coupled design is a **hypothesis for the bench**, never a
    validated strain. FBA sees mass balance and reaction knockouts; it does not see regulation, enzyme
    kinetics, toxicity, burden, or whether the knockout strain is actually constructible.
  * Coupling is evaluated at the model's default medium/exchange bounds unless the caller changes them.

`cobra.design`'s OptKnock was removed from cobrapy (absent in 0.31), so the search here is an explicit
bounded enumeration rather than a MILP: exhaustive single knockouts, then pairs and triples over the most
promising singles. Slower asymptotically but transparent, and it never truncates without saying so.

**Three settings are load-bearing, each verified against a known design on 2026-08-07.** Get any one wrong
and the search silently returns zero designs while appearing to work:
  1. **REACTION-level knockouts** (default). GPR isozymes mean a single gene deletion often leaves the
     reaction fully open (`apply_knockout`).
  2. **A NEAR-OPTIMAL growth floor, relative to each strain's OWN maximum** (default 0.9). At a low floor
     the cell has enough slack to avoid producing, so `min_flux` collapses to ~0 for everything
     (`evaluate_knockouts`).
  3. **Depth 3.** The classic fermentation-route designs need three knockouts (`find_coupled_designs`).
End-to-end gate: with all three, the search recovers the OptKnock-lineage anaerobic succinate design
`PFL + LDH_D + ALCD2x` at a guaranteed 9.26 mmol/gDW/h against a wild-type floor of 0.047
(`tests/test_fba_design.py::test_reproduces_the_literature_anaerobic_succinate_design`).
"""
from __future__ import annotations

from dataclasses import dataclass, field

# A flux below this is numerically zero (LP tolerances put "no flux" at ~1e-9, not exactly 0).
FLUX_TOL = 1e-6

OBLIGATORY = "OBLIGATORY"   # min_flux > tol -> growth REQUIRES production (a growth-coupled design)
POSSIBLE = "POSSIBLE"       # max_flux > tol but min_flux ~ 0 -> can produce, can also avoid it
INFEASIBLE = "INFEASIBLE"   # max_flux ~ 0 -> cannot produce at this growth floor at all



# --- canonical currency-metabolite set -------------------------------------------------
# ONE definition. It existed in THREE copies (two scripts declaring it, one importing), and the
# copies DIVERGED into complementary defects measured 2026-12-29: they shared only 24 entries,
# the older copy was missing the whole non-adenine NUCLEOTIDE pool (which let a carbon walk tunnel
# the nucleotide-interconversion network and put two nucleotide kinases at the top of a capacity
# ranking), while the newer copy was missing the METAL IONS and one-carbon FOLATES (which the walk
# then traversed as if they carried the target's carbon).
#
# `accoa` and `accoa_x` are DELIBERATELY ABSENT. Acetyl-CoA is a 2-carbon ACYL CARRIER and the
# grand-precursor of every fatty-acid target, so excluding it prunes the entire CoA route: measured
# on hexanoate, including it gave 141 candidates with ACALD and PTAr absent and the search returned
# only a weaker design (1.964642) instead of the recorded 3.91252. Free `coa` IS currency and stays.
#
# HONEST LIMIT: whether a metabolite is "currency" is TARGET-DEPENDENT. This set is correct for the
# carbon-route targets measured so far; a sweep over heterogeneous products will be wrong for some
# of them whatever single set it carries.
COFACTORS = {
    "2dmmq8", "2dmmql8", "5mthf", "adp", "amp", "atp", "ca2", "cdp", "cl", "cmp", "co2", "coa",
    "cobalt2", "ctp", "cu2", "dadp", "damp", "datp", "dcdp", "dcmp", "dctp", "dgdp", "dgmp",
    "dgtp", "dtdp", "dtmp", "dttp", "fad", "fadh2", "fe2", "fe3", "fmn", "fmnh2", "gdp", "gmp",
    "gtp", "h", "h2o", "h2s", "hco3", "idp", "imp", "itp", "k", "mg2", "mlthf", "mn2", "mobd",
    "mql8", "mqn8", "na1", "nad", "nad_p", "nadh", "nadp", "nadph", "nh4", "ni2", "nmn", "no2",
    "no3", "o2", "pheme", "pi", "ppi", "pppi", "q8", "q8h2", "so4", "thf", "thmpp", "udp", "ump",
    "utp", "zn2",
}


def classify_coupling(min_flux: float | None, max_flux: float | None, tol: float = FLUX_TOL) -> str:
    """PURE: (min,max) product flux at a growth floor -> the coupling verdict.

    A None/NaN bound means the LP was infeasible at that growth floor, which is not "no production" —
    it is "cannot grow", so it cannot be a design either. Treated as INFEASIBLE.
    """
    if min_flux is None or max_flux is None:
        return INFEASIBLE
    if min_flux != min_flux or max_flux != max_flux:  # NaN
        return INFEASIBLE
    if max_flux <= tol:
        return INFEASIBLE
    return OBLIGATORY if min_flux > tol else POSSIBLE


@dataclass
class Design:
    """One candidate strain design: a knockout set + what it does to product flux and growth."""
    knockouts: tuple[str, ...]
    min_product: float
    max_product: float
    growth: float
    coupling: str
    notes: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {
            "knockouts": list(self.knockouts),
            "n_knockouts": len(self.knockouts),
            "min_product_flux": round(self.min_product, 6),
            "max_product_flux": round(self.max_product, 6),
            "growth_per_h": round(self.growth, 6),
            "coupling": self.coupling,
            "notes": self.notes,
        }


def improves_on_baseline(design_min: float, baseline_min: float, tol: float = FLUX_TOL) -> bool:
    """PURE: does this knockout set actually RAISE the guaranteed product floor above wild type?

    Load-bearing, and learned the hard way (2026-08-07): anaerobic *E. coli* already secretes a little
    succinate obligatorily, so the wild type is OBLIGATORY before any edit. Counting "is OBLIGATORY" as
    "is a design" then reported **2096 of 2096 evaluated knockouts as growth-coupled designs** — every
    one of them merely inheriting the baseline. A design is only a design if it beats the baseline.
    """
    return design_min > baseline_min + tol


def rank_designs(designs: list[Design]) -> list[Design]:
    """PURE: best design first.

    Ranked by GUARANTEED product (`min_product`) before anything else — a design's whole value is the
    floor it enforces, not the ceiling it permits. Ties break toward higher growth (a coupled strain
    that barely grows is not useful), then toward FEWER knockouts (each one is real bench work).
    """
    return sorted(designs, key=lambda d: (-d.min_product, -d.growth, len(d.knockouts)))


def biomass_reaction(model):
    """The model's objective (biomass) reaction. Raises if the objective is not a single reaction."""
    from cobra.util.solver import linear_reaction_coefficients  # noqa: PLC0415 (lazy heavy import)

    coeffs = linear_reaction_coefficients(model)
    rxns = [r for r, c in coeffs.items() if c != 0]
    if len(rxns) != 1:
        raise ValueError(
            f"expected exactly one objective reaction, found {len(rxns)}: {[r.id for r in rxns]}. "
            "Set a single biomass objective before running a design search."
        )
    return rxns[0]


def resolve_target(model, target: str):
    """Resolve a product target to a reaction. Accepts a reaction id or a bare metabolite-ish name.

    Tries, in order: exact reaction id -> `EX_<target>_e` -> `EX_<target>` -> a unique case-insensitive
    substring match among EXCHANGE reactions. Raises with candidates rather than guessing ambiguously.
    """
    for candidate in (target, f"EX_{target}_e", f"EX_{target}"):
        if candidate in model.reactions:
            return model.reactions.get_by_id(candidate)
    t = target.lower()
    hits = [r for r in model.reactions if r.id.startswith("EX_") and t in r.id.lower()]
    if len(hits) == 1:
        return hits[0]
    if not hits:
        raise ValueError(f"no exchange reaction matches target '{target}'")
    raise ValueError(
        f"target '{target}' is ambiguous across {len(hits)} exchanges: {[r.id for r in hits[:8]]}"
    )


def product_range_at_growth(model, target_rxn, growth_frac: float, wt_growth: float) -> tuple:
    """Two-sided product flux with growth pinned at >= growth_frac x wild-type. Returns (min,max,growth).

    Caller is responsible for any knockouts already applied. Restores all bounds on exit.
    """
    bio = biomass_reaction(model)
    floor = growth_frac * wt_growth
    with model:
        bio.lower_bound = floor
        model.objective = target_rxn
        model.objective_direction = "min"
        mn = model.slim_optimize()
        model.objective_direction = "max"
        mx = model.slim_optimize()
        # the growth actually achieved while producing at the ceiling
        model.objective = bio
        model.objective_direction = "max"
        gr = model.slim_optimize()
    return mn, mx, gr


def apply_knockout(model, ident: str, level: str = "gene") -> None:
    """Knock out a gene or a reaction, in place (caller supplies the `with model:` context).

    **GENE level is strictly weaker than REACTION level, and not by a little.** iML1515's GPRs carry
    isozymes — `PFL` is `(b0902 and b0903) or (b0902 and b3114) or (b3951 and b3952) or ...` — so
    deleting one gene leaves the reaction fully open. Verified 2026-08-07: knocking out `b0903` (pflB)
    left PFL at bounds (0, 1000) and anaerobic growth unchanged at 0.15754 /h. Any search bounded to
    1-2 GENE deletions therefore cannot reach designs that require disabling an isozyme-backed reaction,
    which is most of the classic fermentation-route designs.
    """
    if level == "reaction":
        model.reactions.get_by_id(ident).knock_out()
    else:
        model.genes.get_by_id(ident).knock_out()


def evaluate_knockouts(
    model, target_rxn, knockouts, growth_frac: float, wt_growth: float, level: str = "gene"
) -> Design:
    """Apply `knockouts` and evaluate coupling of `target_rxn` at NEAR-OPTIMAL growth. Non-mutating.

    The growth floor is `growth_frac` x **the mutant's OWN maximum growth**, not the wild type's. This
    is the standard growth-coupling definition and it is load-bearing (verified 2026-08-07): a floor
    taken relative to the wild type is unreachable for any knockout that slows the cell, and a LOW floor
    leaves so much metabolic slack that the minimum product is ~0 for every design. On anaerobic
    succinate, the literature design `PFL+LDH_D+ALCD2x` guarantees 0.0027 at 10% of the mutant optimum
    and **12.28 at 99%** — same strain, same model; only the floor differs.
    """
    with model:
        for k in knockouts:
            apply_knockout(model, k, level)
        mutant_max = model.slim_optimize()
        if mutant_max is None or mutant_max != mutant_max or mutant_max <= 0:
            return Design(tuple(knockouts), 0.0, 0.0, 0.0, INFEASIBLE, ["knockout is lethal"])
        mn, mx, gr = product_range_at_growth(model, target_rxn, growth_frac, mutant_max)
    return Design(
        knockouts=tuple(knockouts),
        min_product=0.0 if (mn is None or mn != mn) else mn,
        max_product=0.0 if (mx is None or mx != mx) else mx,
        growth=0.0 if (gr is None or gr != gr) else gr,
        coupling=classify_coupling(mn, mx),
        notes=[f"floor = {growth_frac:.0%} of this strain's own max growth ({mutant_max:.4f} /h)"],
    )


def set_anaerobic(model) -> bool:
    """Close O2 uptake in place. Returns False if the model has no O2 exchange.

    Condition matters enormously for coupling: with respiration available a cell can oxidise substrate
    fully to CO2 and never has to secrete a fermentation product, so aerobic coupling is rare. Anaerobic
    growth forces redox balancing through secreted products, which is why the classic growth-coupled
    designs in the literature are anaerobic or micro-aerobic.
    """
    if "EX_o2_e" not in model.reactions:
        return False
    model.reactions.get_by_id("EX_o2_e").lower_bound = 0.0
    return True


def competition_ranking(model, target_rxn, growth_frac: float = 0.9, processes: int = 1) -> dict:
    """DIAGNOSTIC ONLY — a MEASURED-NEGATIVE pool heuristic. **Not the default; do not trust it to rank.**

    Score every reaction by how much its flux CAPACITY collapses when the product is maximised.

    **Verdict 2026-08-07: this does NOT solve the pool problem, and neither does its obvious repair.**
    Kept because the two failures are informative and cheaply re-checkable, not because it works:

    * **As written (product maximised with growth free):** ranks `ALCD2x` 3rd but `LDH_D` 63rd and `PFL`
      74th, and the top of the list is junk — `EX_etoh_e`/`ETOHtex`/`ETOHtrpp` (the same ethanol pathway
      counted three times), potassium/magnesium/calcium/chloride transporters, and the BIOMASS reaction
      itself. Cause: at maximum product growth is ~0, so *every* growth-associated flux collapses. The
      score measures "is growth-associated", not "competes with the product".
    * **Matched-growth repair (pin growth in BOTH passes, force product high in the second):** removes
      the confound — `LDH_D` rises to rank 12 and the ion transporters drop out — but now `PFL` and
      `ALCD2x` fall to ranks ~1466 and ~1452, because the most product reachable *while still growing at
      90%* is only 3.675, far too weak a constraint to force those routes off.

    Neither variant puts all three members of the known design in a usable pool. This is exactly why the
    literature solves strain design with a **MILP** (OptKnock) that searches the knockout space against
    the coupling objective directly, rather than pre-ranking candidates — a greedy/heuristic pool is
    blind to a design whose members are individually unremarkable. `cobra.design` was removed from
    cobrapy, so the MILP is a future build and the pool limitation stands, NAMED, in the meantime.

    What it computes (two flux-variability passes):

        capacity_growth  = widest |flux| the reaction can carry while growing near-optimally
        capacity_product = widest |flux| it can carry while the product is near-maximal
        score            = capacity_growth / (capacity_product + eps)

    It does correctly separate the succinate-PRODUCING pathway (FRD2/PPC score ~1, capacity *increases*)
    from the fermentation routes; it just does not rank the three design members together.

    FVA rather than a single optimum is deliberate and IS worth keeping: FBA reports one arbitrary
    solution among many optima, and `LDH_D` is zero in the max-growth solution while still being a real
    alternative fermentation route. A single-solution test misses it entirely; the variability range
    does not.
    """
    from cobra.flux_analysis import flux_variability_analysis  # noqa: PLC0415 (lazy heavy import)

    eps = 1e-6
    g = flux_variability_analysis(model, fraction_of_optimum=growth_frac, processes=processes)
    with model:
        model.objective = target_rxn
        model.objective_direction = "max"
        p = flux_variability_analysis(model, fraction_of_optimum=0.99, processes=processes)
    scores = {}
    for rid in g.index:
        cap_g = max(abs(g.minimum[rid]), abs(g.maximum[rid]))
        cap_p = max(abs(p.minimum[rid]), abs(p.maximum[rid])) if rid in p.index else 0.0
        if cap_g <= eps:
            continue                       # carries nothing while growing -> nothing to delete
        scores[rid] = cap_g / (cap_p + eps)
    return scores


#: What a single deletion does to the TARGET, with growth judged against the mutant's own ceiling.
#: `lethal` is deliberately its OWN state and NOT a product claim -- see `single_deletion_role`.
DELETION_ROLES = ("lethal", "collapsed", "reduced", "unaffected")

#: Only this role means "the pool must keep this reaction OPEN or the product becomes unmakeable".
#: `lethal` is excluded on purpose: a lethal knockout cannot appear in any viable design anyway, and
#: `find_coupled_designs` already filters those itself (it reports `n_nonviable_at_floor`). Treating
#: lethal as product-load-bearing is exactly the confound measured on 2026-11-19.
PRODUCT_ESSENTIAL_ROLES = ("collapsed",)


def single_deletion_role(
    model, target_rxn, rid: str, growth_frac: float, *, level: str = "reaction",
    reduced_frac: float = 0.5, tol: float = FLUX_TOL,
) -> dict:
    """What does deleting `rid` alone do to `target_rxn`? Judged at the MUTANT'S OWN growth ceiling.

    **The floor basis is the whole point, and a wildtype-relative floor gets this measurably wrong.**
    `evaluate_knockouts` above already documents why: a floor taken relative to the wild type is
    unreachable for any knockout that slows the cell. Measured consequence when that mistake is made
    (`wiki/fba_pool_rule_diagnosis_2026-11-19.json`): every major fermentative deletion reports
    "product infeasible" because it cannot reach 90% of WILD-TYPE growth, so the result is IDENTICAL
    across five unrelated products and is really a growth-essentiality measurement wearing a product
    label. Mirroring `evaluate_knockouts` -- take `mutant_max` AFTER the deletion and judge the
    product range against that -- separates the two questions.

    Returns a dict carrying the role plus the numbers it was derived from, so a caller can audit the
    classification rather than trust it. Non-mutating: the deletion is confined to `with model:`.
    """
    if rid not in {r.id for r in model.reactions}:
        return {"reaction": rid, "present_in_model": False, "role": None}

    with model:
        apply_knockout(model, rid, level)
        mutant_max = model.slim_optimize()
        lethal = (mutant_max is None or mutant_max != mutant_max or mutant_max <= 0)
        if lethal:
            return {
                "reaction": rid, "present_in_model": True, "role": "lethal",
                "mutant_max_growth": None if mutant_max is None or mutant_max != mutant_max
                else float(mutant_max),
                "why": "deleting this reaction leaves no growth at all, so it is GROWTH-essential; "
                       "this says nothing about whether the target product depends on it",
            }
        # Intact ceiling at the SAME floor fraction, so `reduced` is a like-for-like comparison.
        mutant_max = float(mutant_max)
        _dmn, deleted_max, _dgr = product_range_at_growth(model, target_rxn, growth_frac, mutant_max)

    with model:
        wt_own = model.slim_optimize()
        wt_own = None if (wt_own is None or wt_own != wt_own) else float(wt_own)
        intact_max = None
        if wt_own is not None and wt_own > 0:
            _imn, intact_max, _igr = product_range_at_growth(model, target_rxn, growth_frac, wt_own)
            intact_max = None if (intact_max is None or intact_max != intact_max) else float(intact_max)

    dmax = None if (deleted_max is None or deleted_max != deleted_max) else float(deleted_max)
    if dmax is None:
        role = "collapsed"          # grows, yet no product is achievable at its own floor
    elif dmax <= tol:
        role = "collapsed"
    elif intact_max is not None and intact_max > tol and dmax < intact_max * reduced_frac:
        role = "reduced"
    else:
        role = "unaffected"

    return {
        "reaction": rid, "present_in_model": True, "role": role,
        "mutant_max_growth": mutant_max,
        "intact_max_product": intact_max,
        "max_product_after_deletion": dmax,
        "floor_basis": "mutant_own_maximum",
    }


def build_candidate_pool(
    model, target_rxn, routes, *, growth_frac: float = 0.9, level: str = "reaction",
    reduced_frac: float = 0.5,
) -> dict:
    """`routes` minus the reactions the TARGET cannot be made without. Returns pool + its audit.

    Replaces picking producers by stoichiometric SIGN, which is invalid for a reversible reaction
    written in the consuming direction -- measured 2026-11-19: `ACKr`/`PTAr`/`PTA2` are absent from
    the 14 sign-detected producers of `ac_c`, and `LDH_D` from those of `lac__D_c`, because each runs
    both ways. Role is decided by what a deletion DOES, at the mutant's own growth ceiling.

    REFUSES rather than returning something misleading: an empty `routes`, and a pool that would come
    back empty because every route is product-essential. An empty pool makes `find_coupled_designs`
    return zero designs, which is indistinguishable from "no design exists" -- the exact shape of the
    bug this function was written to remove.
    """
    routes = list(dict.fromkeys(routes))
    if not routes:
        raise ValueError("build_candidate_pool: `routes` is empty; there is no pool to construct")

    roles = {}
    for rid in routes:
        r = single_deletion_role(model, target_rxn, rid, growth_frac,
                                 level=level, reduced_frac=reduced_frac)
        roles[rid] = r

    product_essential = sorted(k for k, v in roles.items() if v.get("role") in PRODUCT_ESSENTIAL_ROLES)
    lethal = sorted(k for k, v in roles.items() if v.get("role") == "lethal")
    absent = sorted(k for k, v in roles.items() if not v.get("present_in_model"))
    pool = [r for r in routes if r not in set(product_essential) and r not in set(absent)]

    if not pool:
        raise ValueError(
            "build_candidate_pool: every route is product-essential or absent, so the pool is empty "
            "(%d product-essential, %d absent of %d routes). An empty pool makes the search return "
            "zero designs, which cannot be told apart from 'no design exists'."
            % (len(product_essential), len(absent), len(routes)))

    return {
        "pool": pool,
        "n_routes_in": len(routes),
        "n_pool_out": len(pool),
        "excluded_product_essential": product_essential,
        "retained_though_lethal": lethal,
        "excluded_absent_from_model": absent,
        "roles": roles,
        "floor_basis": "mutant_own_maximum",
        "growth_frac": growth_frac,
        "why_lethal_is_retained": (
            "A lethal deletion is GROWTH-essential, not product-essential. It cannot appear in a "
            "viable design, and `find_coupled_designs` already filters non-viable candidates itself "
            "(reported as `n_nonviable_at_floor`). Excluding it here would re-import the growth "
            "confound that a wildtype-relative floor produces."),
    }


def find_coupled_designs_milp(
    model,
    target: str,
    *,
    growth_floor_frac_of_wt: float = 0.5,
    max_knockouts: int = 3,
    anaerobic: bool = False,
    candidates: list[str] | None = None,
    time_limit: int = 1800,
    product_tol: float = 0.05,
    solver: str = "scip",
) -> dict:
    """Solve the design problem as a MILP instead of enumerating — closes the bounded-pool limitation.

    The enumeration in `find_coupled_designs` is exhaustive only at depth 1; pairs and triples come from a
    pre-ranked pool, and a pre-ranking cannot see a design whose members are individually unremarkable
    (`competition_ranking` documents two measured attempts to fix that and why both failed). This path
    hands the real bilevel problem to `straindesign`, which searches the knockout space directly:

        SUPPRESS   growth >= floor  AND  product <= tol     ("growing without producing" must be impossible)
        PROTECT    growth >= floor                          (the cell must still actually grow)

    **The PROTECT module is not optional.** Without it the MILP returns hundreds of "designs" that simply
    kill the cell — if it cannot grow, "grows without producing" is trivially suppressed. Measured
    2026-08-07: SUPPRESS alone gave 278 solutions topped by `CYSS`, `UPP3S` and heme biosynthesis.

    **The floor here is a fraction of WILD-TYPE growth — NOT the mutant-relative floor `evaluate_knockouts`
    uses.** A MILP needs one absolute bound, so it cannot express "90% of whatever this particular strain
    can manage". Getting this wrong is silent and total: at 0.9x wild type the known anaerobic succinate
    design is `infeasible` by construction, because that design only grows at 0.0816 /h (52% of the
    anaerobic wild type). Measured on the fermentation candidate set: **50% and 30% of wild type both
    return exactly `PFL + LDH_D + ALCD2x` in ~23s; 10% is infeasible** (too much slack — the cell can grow
    that slowly without producing, so no small knockout set can force it).

    Every returned knockout set is RE-EVALUATED with this module's own `evaluate_knockouts`, so the
    reported guarantee is measured here rather than taken on the solver's word, and is directly comparable
    to the enumeration path's numbers.
    """
    try:
        import straindesign as sd  # noqa: PLC0415 (optional heavy extra)
    except ImportError as e:  # pragma: no cover - env-dependent
        raise ImportError(
            "MILP strain design needs the [design] extra: `pip install 'dna-decode[design]'` "
            "(straindesign + pyscipopt). SCIP is required, not optional — GLPK has no indicator "
            "constraints and its big-M fallback returned `unbounded` on iML1515."
        ) from e

    with model:
        condition = "model default (aerobic if O2 uptake is open)"
        if anaerobic:
            if not set_anaerobic(model):
                raise ValueError("anaerobic requested but the model has no EX_o2_e exchange")
            condition = "ANAEROBIC (O2 uptake closed)"
        target_rxn = resolve_target(model, target)
        bio = biomass_reaction(model)
        wt_growth = model.slim_optimize()
        floor = growth_floor_frac_of_wt * wt_growth
        if candidates is None:
            candidates = [
                r.id for r in model.reactions
                if not r.id.startswith(("EX_", "DM_", "SK_"))
                and r.id not in (bio.id, target_rxn.id)
                and (r.gene_reaction_rule or "").strip()
            ]
        modules = [
            sd.SDModule(model, sd.names.SUPPRESS,
                        constraints=[f"{bio.id} >= {floor}", f"{target_rxn.id} <= {product_tol}"]),
            sd.SDModule(model, sd.names.PROTECT, constraints=[f"{bio.id} >= {floor}"]),
        ]
        sols = sd.compute_strain_designs(
            model, sd_modules=modules, max_cost=max_knockouts,
            ko_cost={r: 1 for r in candidates}, solution_approach=sd.names.ANY,
            solver=solver, time_limit=time_limit,
        )
        # Re-derive the guarantee ourselves; never report the solver's word as the measured number.
        verified = []
        for s in sols.reaction_sd:
            kos = sorted(s.keys())
            d = evaluate_knockouts(model, target_rxn, kos, 0.9, wt_growth, "reaction")
            rec = d.as_dict()
            rec["verified_by"] = "fba.design.evaluate_knockouts (mutant-relative 90% floor)"
            verified.append(rec)

    return {
        "record": "fba-strain-design-milp-v1",
        "method": "MILP bilevel strain design (straindesign SUPPRESS+PROTECT); mechanistic, deterministic",
        "solver": solver,
        "condition": condition,
        "target_reaction": target_rxn.id,
        "wildtype_growth_per_h": round(wt_growth, 6),
        "growth_floor_frac_of_wt": growth_floor_frac_of_wt,
        "growth_floor_per_h": round(floor, 6),
        "growth_floor_basis": (
            "fraction of WILD-TYPE growth (a MILP needs one absolute bound; this is NOT the "
            "mutant-relative floor the enumeration path uses)"
        ),
        "max_knockouts": max_knockouts,
        "n_candidates": len(candidates),
        "status": str(sols.status),
        "n_designs": len(verified),
        "designs": verified[:20],
        "scope": (
            "STOICHIOMETRIC prediction. A coupled design is a HYPOTHESIS FOR THE BENCH, not a validated "
            "strain: FBA does not model regulation, enzyme kinetics, toxicity, metabolic burden, or "
            "whether the knockout strain is constructible."
        ),
    }


def find_coupled_designs(
    model,
    target: str,
    *,
    growth_frac: float = 0.9,
    max_knockouts: int = 3,
    wt_growth: float | None = None,
    pair_pool: int = 40,
    triple_pool: int = 18,
    gene_ids: list[str] | None = None,
    anaerobic: bool = False,
    level: str = "reaction",
    min_growth_frac_of_wt: float = 0.05,
    pool_strategy: str = "single_effect",
) -> dict:
    """Search knockout sets that make `target` production obligatory for growth.

    Strategy (explicit, and reported so it is never a silent truncation):
      1. Baseline: the wild-type coupling. If already OBLIGATORY there is nothing to design.
      2. Exhaustive SINGLE knockouts over every gene that leaves the cell viable at the growth floor.
      3. PAIRS over the top `pair_pool` singles, ranked by guaranteed product. This is a bounded
         heuristic, NOT an exhaustive double search — the returned dict says so in `search`.
      4. TRIPLES over the top `triple_pool` of those, the same bounded shape.

    The enumeration has exactly THREE tiers and `max_knockouts` is HARD-CAPPED at 3. Passing more
    used to be SILENTLY IGNORED: 3, 4 and 7 returned byte-identical results, the record carries no
    `max_knockouts` key, and the `search` string never mentioned a cap, so a caller who asked for
    quadruples got triples with no way to tell. The CLI is protected by `choices=[1, 2, 3]`;
    LIBRARY callers were not. It now REFUSES rather than truncating, because a depth a caller
    BELIEVES they searched is worse than one they were denied. For deeper sets use
    `find_coupled_designs_milp`, whose `max_cost` is handed to the solver and does handle >3.
    """
    if max_knockouts > 3:
        raise ValueError(
            f"find_coupled_designs enumerates at most 3 knockouts (singles, pairs, triples); "
            f"max_knockouts={max_knockouts} would be SILENTLY truncated to 3. Use "
            f"find_coupled_designs_milp(..., max_knockouts={max_knockouts}), whose max_cost goes "
            f"to the solver, or lower max_knockouts to 3."
        )
    target_rxn = resolve_target(model, target)
    # The whole search runs inside ONE context so a condition change (anaerobic) applies to every
    # knockout evaluation and is unwound exactly once, on exit.
    with model:
        condition = "model default (aerobic if O2 uptake is open)"
        if anaerobic:
            if not set_anaerobic(model):
                raise ValueError("anaerobic requested but the model has no EX_o2_e exchange")
            condition = "ANAEROBIC (O2 uptake closed)"
            wt_growth = None  # a passed-in aerobic WT would be the wrong reference under anaerobiosis
        if wt_growth is None:
            wt_growth = model.slim_optimize()
        if wt_growth is None or wt_growth != wt_growth or wt_growth <= 0:
            raise ValueError(f"model cannot grow under this condition ({condition}); no design possible")
        floor = growth_frac * wt_growth

        base = evaluate_knockouts(model, target_rxn, [], growth_frac, wt_growth, level)
        base.notes.append("wild type (no knockouts)")

        if gene_ids is not None:
            candidates = list(gene_ids)
        elif level == "reaction":
            bio_id = biomass_reaction(model).id
            # A strain design must be a GENETIC edit, so every candidate must have an associated gene.
            # Requiring a non-empty GPR excludes, in one rule, all the things that are not constructible:
            # exchanges/demands/sinks (boundary pseudo-reactions), spontaneous reactions, and -- the one
            # that actually bit on 2026-08-07 -- ATPM, the non-growth-associated ATP MAINTENANCE
            # pseudo-reaction, which the unguarded search ranked as its TOP succinate "design". You
            # cannot delete a maintenance requirement with a knockout; there is no gene for it.
            candidates = [
                r.id for r in model.reactions
                if not r.id.startswith(("EX_", "DM_", "SK_"))
                and r.id not in (bio_id, target_rxn.id)
                and (r.gene_reaction_rule or "").strip()
            ]
        else:
            candidates = [g.id for g in model.genes]

        viable_floor = min_growth_frac_of_wt * wt_growth   # a design that barely grows is not a design

        # Candidate PRE-RANKING. "competition" asks which routes must switch off for the product to be
        # made (see `competition_ranking`); it is the default because ranking by single-knockout effect
        # is blind to designs whose members are individually unremarkable -- which is most real ones.
        pool_note = f"all {len(candidates)} candidates scanned exhaustively as singles"
        if pool_strategy == "competition" and gene_ids is None:
            scores = competition_ranking(model, target_rxn, growth_frac=growth_frac)
            ranked = sorted(
                (c for c in candidates if c in scores), key=lambda c: -scores[c]
            )[: max(pair_pool * 3, 60)]
            pool_note = (
                f"candidates pre-ranked by flux-capacity COLLAPSE under product maximisation "
                f"(FVA growth-vs-product); top {len(ranked)} of {len(candidates)} taken forward"
            )
            candidates = ranked

        singles: list[Design] = []
        n_nonviable = 0
        for cid in candidates:
            with model:
                apply_knockout(model, cid, level)
                g = model.slim_optimize()
            if g is None or g != g or g < viable_floor:
                n_nonviable += 1
                continue
            singles.append(evaluate_knockouts(model, target_rxn, [cid], growth_frac, wt_growth, level))

        ranked_singles = rank_designs(singles)
        pairs: list[Design] = []
        triples: list[Design] = []
        n_pairs_tested = n_triples_tested = 0
        viable_ids = {d.knockouts[0] for d in singles}
        if pool_strategy == "competition" and gene_ids is None:
            # keep the competition order -- re-sorting by single-knockout effect would undo the point
            pool = [c for c in candidates if c in viable_ids][:pair_pool]
        else:
            pool = [d.knockouts[0] for d in ranked_singles[:pair_pool]]
        if max_knockouts >= 2:
            for i, a in enumerate(pool):
                for b in pool[i + 1:]:
                    n_pairs_tested += 1
                    pairs.append(
                        evaluate_knockouts(model, target_rxn, [a, b], growth_frac, wt_growth, level)
                    )
        if max_knockouts >= 3:
            # Triples are where the classic fermentation-route designs live (anaerobic succinate needs
            # PFL + LDH_D + ALCD2x -- unreachable at 2). Pool is trimmed because C(n,3) grows fast.
            tri_pool = pool[:triple_pool]
            for i, a in enumerate(tri_pool):
                for j in range(i + 1, len(tri_pool)):
                    for c in tri_pool[j + 1:]:
                        n_triples_tested += 1
                        triples.append(evaluate_knockouts(
                            model, target_rxn, [a, tri_pool[j], c], growth_frac, wt_growth, level))

    all_designs = rank_designs(singles + pairs + triples)
    # A design must BEAT the wild-type guarantee, not merely inherit it (see `improves_on_baseline`).
    coupled = [
        d for d in all_designs
        if d.coupling == OBLIGATORY and improves_on_baseline(d.min_product, base.min_product)
    ]
    n_inherit = sum(
        1 for d in all_designs
        if d.coupling == OBLIGATORY and not improves_on_baseline(d.min_product, base.min_product)
    )

    def _with_gain(d: Design) -> dict:
        rec = d.as_dict()
        rec["improvement_over_wildtype"] = round(d.min_product - base.min_product, 6)
        return rec

    return {
        "target_reaction": target_rxn.id,
        "target_name": getattr(target_rxn, "name", "") or target_rxn.id,
        "condition": condition,
        "knockout_level": level,
        "growth_floor_frac": growth_frac,
        "growth_floor_basis": "fraction of EACH strain's OWN maximum growth (standard coupling definition)",
        "min_growth_frac_of_wt": min_growth_frac_of_wt,
        "growth_floor_per_h": round(floor, 6),
        "wildtype_growth_per_h": round(wt_growth, 6),
        "baseline": base.as_dict(),
        "n_candidates_scanned": len(candidates),
        "n_nonviable_at_floor": n_nonviable,
        "n_singles_evaluated": len(singles),
        "n_pairs_evaluated": n_pairs_tested,
        "n_triples_evaluated": n_triples_tested,
        "pool_strategy": pool_strategy,
        "pool_note": pool_note,
        "search": (
            f"{pool_note}; single {level} knockouts over {len(candidates)}; "
            + (
                f"pairs are a BOUNDED heuristic over the top {min(pair_pool, len(ranked_singles))} "
                f"singles: {n_pairs_tested} pairs, {n_triples_tested} triples. NOT exhaustive at depth>1"
                if max_knockouts >= 2 else "only single knockouts searched (max_knockouts=1)"
            )
        ),
        "wildtype_already_coupled": base.coupling == OBLIGATORY,
        "n_coupled_designs": len(coupled),
        "n_inheriting_baseline_only": n_inherit,
        "designs": [_with_gain(d) for d in coupled[:20]],
        "best_uncoupled": [_with_gain(d) for d in all_designs[:5]] if not coupled else [],
        "scope": (
            "STOICHIOMETRIC prediction. A coupled design is a HYPOTHESIS FOR THE BENCH, not a validated "
            "strain: FBA does not model regulation, enzyme kinetics, toxicity, metabolic burden, or "
            "whether the knockout strain is constructible."
        ),
    }


# --- constructibility disclosure (added 2026-12-29, rows 796/797) --------------------------------
# The `scope` string above says FBA "does not see whether the knockout strain is actually
# constructible". That was an EPISTEMIC statement -- unknown. It is now ANSWERED for the measured
# targets: every shipped anaerobic design requires deleting a gene that is experimentally essential
# in exactly the regime the design is computed in, with no essential-free alternative at any size
# (wiki/fba_edit_constructibility_2026-12-29.json, wiki/fba_regime_sweep_2026-12-29.json).
#
# This is a DISCLOSURE, never a block: the call, the designs and every number are unchanged. It
# reports only what is cheap and TRUE for an arbitrary target -- that a knocked-out reaction's gene
# rule contains an experimentally essential gene -- and cites the artifact for the stronger
# exhaustive claim rather than restating it as if it had been re-derived here.
_CONSTRUCTIBILITY_ARTIFACTS = (
    "wiki/fba_edit_constructibility_2026-12-29.json",
    "wiki/fba_regime_sweep_2026-12-29.json",
)


def constructibility_disclosure(model, designs, *, anaerobic: bool, carbon: str = "glucose") -> dict:
    """Which proposed knockouts touch an EXPERIMENTALLY essential gene in the regime in force?

    Three states, never collapsed (the doubt-layer discipline): `not-assessable` when no measured
    condition matches the regime, `assessed` with hits, `assessed` clean. Reporting "no blocker" for
    an unmatched condition would be a false clean bill.
    """
    cond = f"{carbon}_{'anaerobic' if anaerobic else 'aerobic'}"
    try:
        from dna_decode.fba.conditional_essentiality import load_labels, CONDITIONS
    except Exception as exc:                                    # fail-soft: a disclosure never breaks a call
        return {"state": "not-assessable", "reason": f"essentiality labels unavailable ({exc})",
                "condition": cond, "artifacts": list(_CONSTRUCTIBILITY_ARTIFACTS)}
    if cond not in CONDITIONS:
        return {"state": "not-assessable",
                "reason": (f"no experimental essentiality set for '{cond}'; measured conditions are "
                           f"{sorted(CONDITIONS)}. Absence of a hit here is NOT a clean bill."),
                "condition": cond, "artifacts": list(_CONSTRUCTIBILITY_ARTIFACTS)}
    if not designs:
        # Nothing was proposed, so nothing was assessed. Reporting "no known blocker" here would be a
        # clean bill for a search that examined zero knockouts -- the same false-clean shape as a
        # universal quantifier over an empty set.
        return {"state": "not-assessable", "reason": "no designs to assess",
                "condition": cond, "artifacts": list(_CONSTRUCTIBILITY_ARTIFACTS)}
    recs = load_labels()
    ess = {r.gene_id: r.gene for r in recs if r.experimental.get(cond)}
    covered = {r.gene_id for r in recs}
    hits, uncovered = {}, set()
    for d in designs or []:
        for rid in d.get("knockouts", []):
            try:
                genes = {g.id for g in model.reactions.get_by_id(rid).genes}
            except Exception:
                continue
            for g in sorted(genes & set(ess)):
                # DEDUPE: several designs share a reaction, so appending per design repeated
                # "b1241 (adhE)" nine times on the real CLI -- which reads as nine distinct genes.
                label = f"{g} ({ess[g]})"
                if label not in hits.setdefault(rid, []):
                    hits[rid].append(label)
            uncovered |= (genes - covered)
    return {"state": "assessed", "condition": cond,
            "n_essential_in_condition": len(ess),
            "coverage": f"{len(covered)} of {len(model.genes)} model genes measured",
            "reactions_touching_an_essential_gene": hits,
            "genes_not_covered_by_the_screen": sorted(uncovered)[:12],
            "reading": ("a hit means the reaction's gene rule CONTAINS an experimentally essential gene; "
                        "whether EVERY minimal gene set must include one was measured separately and, for "
                        "the shipped anaerobic designs, the answer was yes at every size"
                        if hits else
                        "no knocked-out reaction's gene rule contains an experimentally essential gene in "
                        "this condition -- single-gene only, so a combination of individually-deletable "
                        "genes could still be lethal"),
            "artifacts": list(_CONSTRUCTIBILITY_ARTIFACTS)}
