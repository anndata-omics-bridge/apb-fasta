VENV_BIN := .venv/bin

.DEFAULT_GOAL := help
.PHONY: help sync format format-check lint architecture typecheck deps test docs build check check-full clean

help:  ## Show developer commands
	@grep -E '^[a-zA-Z_-]+:.*?## ' $(MAKEFILE_LIST) \
		| awk 'BEGIN{FS=":.*?## "}{printf "  \033[36m%-14s\033[0m %s\n", $$1, $$2}'

sync:  ## Synchronize the locked development environment
	uv sync --group dev --group docs

format:  ## Format and autofix source and tests
	$(VENV_BIN)/ruff format src tests
	$(VENV_BIN)/ruff check --fix src tests

format-check:  ## Check formatting without changing files
	$(VENV_BIN)/ruff format --check src tests

lint:  ## Run Ruff lint checks
	$(VENV_BIN)/ruff check src tests

architecture:  ## Enforce the declared import direction
	$(VENV_BIN)/lint-imports

typecheck:  ## Run standard Pyright in strict mode
	$(VENV_BIN)/pyright

deps:  ## Validate dependency declarations
	$(VENV_BIN)/deptry .

test:  ## Run tests with branch coverage
	$(VENV_BIN)/pytest --cov --cov-branch

docs:  ## Build the documentation with warnings as errors
	uv run --group docs zensical build --clean --strict

build:  ## Build and validate source and wheel distributions
	uv build
	$(VENV_BIN)/twine check dist/*

check:  ## Run every merge-blocking quality gate
	$(MAKE) format-check lint architecture typecheck deps test docs build

check-full: check  ## Read a FASTA file using the installed wheel outside the checkout
	@set -eu; \
	wheel="$(CURDIR)/dist/apb_fasta-$$(uv version --short)-py3-none-any.whl"; \
	tmp=$$(mktemp -d); \
	trap 'rm -f "$$tmp/example.fasta"; rmdir "$$tmp"' EXIT; \
	cd "$$tmp"; \
	printf '%s\n' '>sp|P1|ONE_HUMAN Protein one OS=Homo sapiens OX=9606 PE=1 SV=1' MPEPTIDEK > example.fasta; \
	uv run --isolated --no-project --python "$(CURDIR)/$(VENV_BIN)/python" --with "$$wheel" --with "$(CURDIR)/../prozor" \
		python -I -c "from pathlib import Path; from apb_fasta.api import FastaAnnotator; \
			proteins = FastaAnnotator.read((Path('example.fasta'),)).proteins; \
			assert proteins['sequence'].to_list() == ['MPEPTIDEK']"

clean:  ## Remove generated build and quality artifacts
	$(VENV_BIN)/python -c "import shutil; [shutil.rmtree(path, ignore_errors=True) for path in ('build', 'dist', 'public', '.pytest_cache', '.ruff_cache')]"
