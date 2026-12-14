# Contributing to APB FASTA

## Ask for help or report a bug

Use [APB FASTA issues](https://github.com/anndata-omics-bridge/apb-fasta/issues) for usage questions, bug reports and feature requests. For help interpreting a result, tell us which operation you ran, which APB2 levels you have and what you expected to see.

For a bug, include your Python, apb-fasta and apb2 versions, the command or Python call, and the error or unexpected result. For a matching problem, a synthetic FASTA header, sequence and peptide or protein identifier are usually enough. Keep private sequences, patient information and confidential files out of public issues.

Everyone participating follows the [code of conduct](CODE_OF_CONDUCT.md). Use the private reporting address there for conduct concerns.

## Set up and test

Use Git, Make, [uv](https://docs.astral.sh/uv/) and Python 3.13 or later. Fork [apb-fasta](https://github.com/anndata-omics-bridge/apb-fasta/fork) and replace YOUR-USERNAME below with your GitHub username. Keep the four checkouts side by side. The local dependency for protein-fasta uses the directory name `protein_fasta`.

```bash
git clone https://github.com/anndata-omics-bridge/apb2.git
git clone https://github.com/anndata-omics-bridge/protein-fasta.git protein_fasta
git clone https://github.com/anndata-omics-bridge/prozor.git
git clone https://github.com/YOUR-USERNAME/apb-fasta.git
cd apb-fasta
git switch -c improve-annotation
uv sync --python 3.13 --group dev --group docs
make test
```

## Submit a change

1. Add a small test that reproduces the problem. For annotation changes, check the values and the order of features against the input. Update the [workflow examples](docs/workflow.md) when usage changes.
2. Run `make check-full`. This runs `make check` for the tests, static checks, documentation and package build. It then installs the wheel in isolation and reads a small FASTA file outside the checkout, just as CI does on each pull request.
3. Commit your changes and run `git push -u origin HEAD`. Open a [pull request](https://github.com/anndata-omics-bridge/apb-fasta/compare) to `main` describing the change, the expected result and the tests you ran. Link the issue if there is one.
