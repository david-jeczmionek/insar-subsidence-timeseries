# One-command reproduction: make all  (reads about 1.1 GB from the LiCSAR server on first run)
# Needs Python >= 3.11: make venv PYTHON=/path/to/python3.11
PYTHON ?= python3.11
PY ?= .venv/bin/python
CONFIG ?= config/mexico_city.toml
export OMP_NUM_THREADS ?= 3

.PHONY: help all venv fetch process fit sensitivity validate figures test lint format

help:  ## list targets
	@grep -hE '^[a-z]+:.*## ' $(MAKEFILE_LIST) | awk -F':.*## ' '{printf "  %-12s %s\n", $$1, $$2}'

all: fetch process fit sensitivity validate figures  ## full reproduction (about 1.1 GB download)

venv:  ## create .venv with the pinned dependencies
	$(PYTHON) -m venv .venv
	$(PY) -m pip install -c requirements-lock.txt -e ".[data,dev]"

fetch:  ## download LiCSAR crops and select the network
	$(PY) -m insar_ts fetch --config $(CONFIG)

process:  ## SBAS inversion per run
	$(PY) -m insar_ts process --config $(CONFIG)

fit:  ## trajectory model, velocity map, point table
	$(PY) -m insar_ts fit --config $(CONFIG)

sensitivity:  ## sensitivity runs
	$(PY) -m insar_ts sensitivity --config $(CONFIG)

validate:  ## validation numbers
	$(PY) -m insar_ts validate --config $(CONFIG)

figures:  ## regenerate docs/images
	$(PY) -m insar_ts figures --config $(CONFIG)

test:  ## run the synthetic-stack tests
	$(PY) -m pytest -q

lint:  ## ruff check and format check
	$(PY) -m ruff check insar_ts tests
	$(PY) -m ruff format --check insar_ts tests

format:  ## apply ruff formatting
	$(PY) -m ruff format insar_ts tests
