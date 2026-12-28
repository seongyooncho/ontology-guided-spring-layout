PYTHON ?= python3

.PHONY: check test build full site weights papers partners

check test build full site weights papers partners:
	$(PYTHON) run.py $@

.PHONY: experiments
experiments:
	node experiments/pilot/run.cjs
	sh experiments/historical/run.sh
