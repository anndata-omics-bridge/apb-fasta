# apb-fasta

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23151458.svg)](https://doi.org/10.5281/zenodo.23151458)
[![PyPI](https://img.shields.io/pypi/v/apb-fasta.svg)](https://pypi.org/project/apb-fasta/)

FASTA verification and protein annotation for APB2 results.

**[Online documentation](https://anndata-omics-bridge.github.io/apb-fasta/)** or its [source index](https://github.com/anndata-omics-bridge/apb-fasta/blob/main/docs/index.md).

APB FASTA exposes four operations:

- verify that APB2's modification-stripped peptide sequences occur in the supplied FASTA database;
- merge FASTA annotations for every reported protein-group member without collapsing the group to its leading accession;
- add sequence-derived peptide properties to every peptide-derived level with `add_peptide_properties`, which needs no FASTA database and is available from Python only.

- infer protein groups from verified peptides using Prozor, preserving all vendor assignments.

```bash
apb-fasta infer-proteins verified.h5mu --output inferred.h5mu
apb-fasta run input.h5mu proteins.fasta --infer-proteins --output annotated.h5mu
```

In Python, call `apb_fasta.api.infer_proteins(verified.parsed)`. Use `include_relations=False` for standalone H5AD. Inference uses stored matches and needs no second FASTA read.

## Installation

APB FASTA requires Python 3.13 or later.

```bash
pip install apb-fasta
```

## Python API

Read the FASTA files once and load the APB2 result:

```python
from pathlib import Path

from apb2.api import read_parsed_levels, write_parsed_levels
from apb_fasta.api import FastaAnnotator

annotator = FastaAnnotator.read((Path("human.fasta"), Path("contaminants.fasta")))
parsed = read_parsed_levels(Path("input.h5mu"))
```

Verify peptides only:

```python
verified = annotator.verify_peptides(parsed)
print(verified.reports.peptide_levels)
write_parsed_levels(verified.parsed, Path("verified.h5mu"))
```

Merge protein annotations only:

```python
annotated = annotator.merge_annotations(parsed)
print(annotated.reports.protein_groups)
write_parsed_levels(annotated.parsed, Path("annotated.h5mu"))
```

Apply both operations in memory:

```python
complete = annotator.annotate(parsed)
write_parsed_levels(complete.parsed, Path("complete.h5mu"))
```

The operations can also be chained explicitly without an intermediate file:

```python
verified = annotator.verify_peptides(parsed)
complete = annotator.merge_annotations(verified.parsed)
```

The annotator validates and binds the reusable protein frame once. Every method accepts one canonical `ParsedLevels` value and returns an immutable `FastaAnnotationResult` containing its replacement plus typed operation reports. `apb_fasta` neither opens result files nor receives raw AnnData or MuData objects.

To calculate [peptide properties](https://anndata-omics-bridge.github.io/apb-fasta/workflow/#peptide-properties) without a FASTA file, use an APB2 result that contains a peptide level.

```python
from apb_fasta.api import add_peptide_properties

enriched = add_peptide_properties(parsed)
print(enriched.levels["peptide"].varm["peptide_properties"].head())
```

## CLI

Verify peptides only:

```bash
apb-fasta verify-peptides input.h5mu human.fasta contaminants.fasta --output verified.h5mu
```

Merge protein annotations only:

```bash
apb-fasta merge-annotations input.h5mu human.fasta contaminants.fasta --output annotated.h5mu
```

Apply both operations together:

```bash
apb-fasta run input.h5mu human.fasta contaminants.fasta --output complete.h5mu
```

Peptide verification adds feature-aligned `varm["fasta_validation"]` tables. Its coverage counts matched and unmatched targets apart from decoys, the rows apb2 marks `apb_Decoy`, which every checked level must carry. Protein-group annotation adds `varm["fasta"]` to every level declaring the `fasta_accessions` role, the protein level and peptide-derived levels alike, with a lossless member table and its directed relation to that level's axis.

## Help and contributions

Witold Wolski maintains APB FASTA. [Ask a usage question or report a bug](https://github.com/anndata-omics-bridge/apb-fasta/issues) on GitHub. [Contributing](https://github.com/anndata-omics-bridge/apb-fasta/blob/main/CONTRIBUTING.md) covers development setup, local tests and pull requests. All participants follow the [code of conduct](https://github.com/anndata-omics-bridge/apb-fasta/blob/main/CODE_OF_CONDUCT.md).
