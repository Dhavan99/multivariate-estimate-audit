.PHONY: help test data figures verify clean

export PQCRYPT_DATAPORT_OUT ?= $(CURDIR)/data
export PQCRYPT_PAPERGEN_OUT ?= $(CURDIR)/generated
export PYTHONPATH := $(CURDIR)/src

help:
	@echo "Recomputation of four NIST multivariate signature candidates"
	@echo ""
	@echo "  make verify   regenerate the CSVs and check they match what is committed"
	@echo "  make test     the suite pinning every numerical claim  (needs pytest)"
	@echo "  make data     regenerate data/*.csv from the estimator"
	@echo "  make figures  regenerate the article's tables and figures under generated/"
	@echo "  make clean    remove caches and generated/"
	@echo ""
	@echo "No dependencies beyond Python 3.10+; pytest only for 'make test'."

data:
	@python3 -m pqcrypt.dataport

figures:
	@python3 -m pqcrypt.papergen

verify:
	@tmp=$$(mktemp -d) && PQCRYPT_DATAPORT_OUT=$$tmp python3 -m pqcrypt.dataport >/dev/null && \
	  ok=1; for f in audited-entries snova-offset-brackets convention-effects; do \
	    if cmp -s $$tmp/$$f.csv data/$$f.csv; then echo "  ok        $$f.csv"; \
	    else echo "  DIFFERS   $$f.csv"; ok=0; fi; done; \
	  rm -rf $$tmp; \
	  if [ $$ok -eq 1 ]; then echo "committed CSVs reproduce exactly"; \
	  else echo "committed CSVs do NOT reproduce -- run 'make data'"; exit 1; fi

test:
	@python3 -m pytest tests/

clean:
	@rm -rf generated .pytest_cache
	@find . -name __pycache__ -type d -prune -exec rm -rf {} +
	@find . -name '*.pyc' -delete
