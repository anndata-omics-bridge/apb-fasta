# APB FASTA

FASTA verification and protein annotation for [APB2](https://anndata-omics-bridge.github.io/apb2/) results.

`apb-fasta` takes one APB2 result and FASTA files, or their parsed protein database, and returns a replacement result. It never opens result files itself, and it never receives raw AnnData or MuData objects — [`protein_fasta`](https://anndata-omics-bridge.github.io/protein-fasta/) owns FASTA reading and header interpretation, [Prozor](https://anndata-omics-bridge.github.io/prozor/) owns peptide matching, and APB2 owns result persistence.

## Three independent operations

| Operation | What it does |
| --- | --- |
| `verify_peptides` | Confirms every modification-stripped peptide sequence occurs in the supplied FASTA database |
| `merge_annotations` | Merges FASTA annotations for every reported protein-group member, without collapsing the group to its leading accession |
| `add_peptide_properties` | Adds sequence-derived peptide properties to every peptide-derived level; needs no FASTA database and has no CLI command |

Each operation is independently callable and independently persistable. `FastaAnnotator.annotate()` applies the first two in memory without an intermediate file; the CLI retains the concise `run` command.

- infer protein groups from verified peptides using Prozor, preserving all vendor assignments.

```bash
apb-fasta infer-proteins verified.h5mu --output inferred.h5mu
apb-fasta run input.h5mu proteins.fasta --infer-proteins --output annotated.h5mu
```

In Python, call `apb_fasta.api.infer_proteins(verified.parsed)`. Use `include_relations=False` for standalone H5AD. Inference uses stored matches and needs no second FASTA read.

## Install

Users: `pip install apb-fasta`. Contributors: `uv sync` resolves APB2, protein_fasta and Prozor from sibling folders, so clone all four side by side:

```bash
git clone https://github.com/anndata-omics-bridge/apb2.git
git clone https://github.com/anndata-omics-bridge/protein-fasta.git protein_fasta
git clone https://github.com/anndata-omics-bridge/prozor.git
git clone https://github.com/anndata-omics-bridge/apb-fasta.git
cd apb-fasta
uv sync --group dev --group docs
```

## Next

- [Verify peptides and annotate proteins](workflow.md) — the end-to-end guide
- [Result layout](results.md) — what the operations write into the result
- [Command-line interface](cli.md) and [Python API](api.md)
- [Architecture](architecture.md) — module boundaries and the import direction

## Help and contributions

Witold Wolski maintains APB FASTA. [Ask a usage question or report a bug](https://github.com/anndata-omics-bridge/apb-fasta/issues) on GitHub. [Contributing](https://github.com/anndata-omics-bridge/apb-fasta/blob/main/CONTRIBUTING.md) covers development setup, local tests and pull requests. All participants follow the [code of conduct](https://github.com/anndata-omics-bridge/apb-fasta/blob/main/CODE_OF_CONDUCT.md).
