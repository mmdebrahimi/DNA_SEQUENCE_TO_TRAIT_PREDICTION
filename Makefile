# dna-decode — common commands (agent- and human-friendly). Recipes use TABs.
.PHONY: install test rules rules-all hooks smoke example-amr example-observed list

install:
	pip install -e ".[dev]"

test:
	pytest tests/ -q

# The rule gate. Tier 0 is pure Python in ~3-5 s (measured); `rules-all` adds the pytest node
# ids (~2 min). Tier 0 also runs automatically at pre-push via .githooks/pre-push.
rules:
	uv run python scripts/check_rules.py

rules-all:
	uv run python scripts/check_rules.py --tier1

# Enable the tracked pre-push rule gate. NEEDED ONCE PER CLONE: the hook FILE is tracked but
# core.hooksPath is local git config and does not travel with the repo, so a fresh clone has
# the hook on disk and inert until this runs.
hooks:
	git config core.hooksPath .githooks
	@echo "pre-push rule gate enabled (core.hooksPath=.githooks)"

smoke list:
	dna-decode list

# Verified zero-dependency example (wheel-only; no Docker / no GPU / no DB)
example-observed:
	dna-decode amr --drug efavirenz --observed RT:K103N

# Verified example from committed AMRFinder run data (bacterial path; no Docker needed)
example-amr:
	dna-decode amr --drug ciprofloxacin --amrfinder-run data/amrfinder_runs/GCA_000492655.1
