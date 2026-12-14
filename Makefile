# One-command reproduction: make all  (reads about 1.1 GB from the LiCSAR server on first run)
# Needs Python >= 3.11: make venv PYTHON=/path/to/python3.11
PYTHON ?= python3.11
PY ?= .venv/bin/python
CONFIG ?= config/mexico_city.toml
export OMP_NUM_THREADS ?= 3

.PHONY: all venv fetch process fit sensitivity validate figures test lint

all: fetch process fit sensitivity validate figures

venv:
	$(PYTHON) -m venv .venv
	$(PY) -m pip install -c requirements-lock.txt -e ".[data,dev]"

fetch:
	$(PY) -m insar_ts fetch --config $(CONFIG)

process:
	$(PY) -m insar_ts process --config $(CONFIG)

fit:
	$(PY) -m insar_ts fit --config $(CONFIG)

sensitivity:
	$(PY) -m insar_ts sensitivity --config $(CONFIG)

validate:
	$(PY) -m insar_ts validate --config $(CONFIG)

figures:
	$(PY) -m insar_ts figures --config $(CONFIG)

test:
	$(PY) -m pytest -q

lint:
	$(PY) -m ruff check insar_ts tests
