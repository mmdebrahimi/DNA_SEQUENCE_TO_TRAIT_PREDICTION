"""The rule gate: this project's standing rules as deterministic, runnable checks.

A rule written in prose is a record. A reader has to find it, believe it, and remember it, and
this repo has measured all three failing -- an orientation line that drifted from the code it
described, a currency field that went stale for a day, a question answered in one surface and
still called open in four others, and four guards that passed vacuously the moment the thing
they were keyed on stopped being read.

So the rules live here as code with an exit status. `registry` is the DENOMINATOR -- every rule
this repo enforces, or has explicitly decided not to, with a reason. `checks` are the Tier 0
implementations: pure Python, no pytest, seconds, so they can sit in front of every run.

Read `dna_decode/rules/rules.json` for the live set; do not restate its contents in prose.
"""

from dna_decode.rules.registry import (  # noqa: F401
    Rule,
    RegistryError,
    load_registry,
    answered_questions,
)
from dna_decode.rules.checks import (  # noqa: F401
    CheckResult,
    TIER0_CHECKS,
    run_tier0,
)
