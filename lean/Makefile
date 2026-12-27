# Source correspondence and captured output only. Neither target builds Lean.
PYTHON ?= nix shell nixpkgs\#python3 -c python3
.PHONY: formal formal-audit

formal:
	$(PYTHON) -B verification/check_formal_artifact.py --source-only
	$(PYTHON) -B verification/test_formal_artifact.py

formal-audit:
	@test -n "$(AXIOM_LOG)" || { echo 'Set AXIOM_LOG to the captured Lean audit output'; exit 1; }
	$(PYTHON) -B verification/check_formal_artifact.py --axiom-log "$(AXIOM_LOG)"
