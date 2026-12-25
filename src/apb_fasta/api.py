"""Public in-memory FASTA annotation API."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from importlib.metadata import version
from pathlib import Path

import polars as pl
from apb2.api import ParsedLevels
from protein_fasta.api import ProteinDatabase, ProteinFormat
from prozor.api import resolve_backend

from apb_fasta.calculation.inference import fit
from apb_fasta.calculation.matching import match_peptide_levels
from apb_fasta.calculation.peptide_properties import peptide_level_properties
from apb_fasta.calculation.protein_groups import match_protein_groups
from apb_fasta.calculation.results import FastaAnnotationReports
from apb_fasta.configuration import (
    DEFAULT_FASTA_ANNOTATION_PARAMETERS,
    FastaAnnotationParameters,
)
from apb_fasta.errors import FastaAnnotationError
from apb_fasta.integration import (
    apply_inference,
    apply_peptide_matches,
    apply_peptide_properties,
    apply_protein_group_matches,
    inference_inputs,
    peptide_inputs,
    protein_frame_metadata,
    protein_group_inputs,
    validate_protein_frame,
)

_NO_PEPTIDE_LEVEL = (
    "result contains no peptide-derived level with canonical ProForma_peptide values"
)
_NO_ACCESSION_LEVEL = "result contains no level declaring column_roles.fasta_accessions"


@dataclass(frozen=True, slots=True)
class FastaAnnotationResult:
    """A replacement APB2 result and its FASTA reports."""

    parsed: ParsedLevels
    reports: FastaAnnotationReports


class FastaAnnotator:
    """Bind one protein database and its FASTA annotation behavior."""

    __slots__ = ("_parameters", "_proteins")

    def __init__(
        self,
        proteins: pl.DataFrame,
        parameters: FastaAnnotationParameters = DEFAULT_FASTA_ANNOTATION_PARAMETERS,
    ) -> None:
        """Validate and bind a reusable protein database and configuration."""
        validate_protein_frame(proteins)
        self._proteins = proteins
        self._parameters = parameters

    @classmethod
    def read(
        cls,
        fasta: Sequence[Path],
        formats: Sequence[str] = ("uniprotkb", "refseq"),
        parameters: FastaAnnotationParameters = DEFAULT_FASTA_ANNOTATION_PARAMETERS,
    ) -> FastaAnnotator:
        """Read FASTA files, or the protein-fasta database Parquet written from them."""
        if not fasta:
            raise ValueError("at least one FASTA path is required")
        database = ProteinDatabase(*(ProteinFormat(name) for name in formats))
        return cls(database.parse(tuple(fasta)), parameters)

    @property
    def proteins(self) -> pl.DataFrame:
        """The bound protein table, one row per FASTA entry in file order."""
        return self._proteins

    def verify_peptides(self, parsed: ParsedLevels) -> FastaAnnotationResult:
        """Verify every canonical stripped peptide against the protein sequences."""
        inputs = peptide_inputs(parsed)
        if not inputs:
            raise FastaAnnotationError(_NO_PEPTIDE_LEVEL)
        peptide_levels = match_peptide_levels(
            inputs,
            self._proteins,
            backend=self._parameters.matcher_backend,
        )
        replacement, reports = apply_peptide_matches(
            parsed,
            peptide_levels,
            requested_backend=self._parameters.matcher_backend,
            resolved_backend=resolve_backend(self._parameters.matcher_backend),
            protein_metadata=protein_frame_metadata(self._proteins),
        )
        return FastaAnnotationResult(parsed=replacement, reports=reports)

    def merge_annotations(
        self, parsed: ParsedLevels, *, include_relations: bool = True
    ) -> FastaAnnotationResult:
        """Merge FASTA annotations for every protein-group member each level reports.

        Every level whose features name FASTA accessions through apb2's ``fasta_accessions``
        role is annotated: the protein level and peptide-derived levels alike, so a result
        without a protein level is annotated too. Set ``include_relations=False`` to keep only
        aligned annotations for standalone H5AD.

        Raises:
            FastaAnnotationError: If no level declares the role, or a level already contains
                the output, or the result already records the operation.
        """
        inputs = protein_group_inputs(parsed)
        if not inputs:
            raise FastaAnnotationError(_NO_ACCESSION_LEVEL)
        matches = {
            name: match_protein_groups(source, self._proteins) for name, source in inputs.items()
        }
        replacement, reports = apply_protein_group_matches(
            parsed,
            matches,
            include_relations=include_relations,
            protein_metadata=protein_frame_metadata(self._proteins),
        )
        return FastaAnnotationResult(parsed=replacement, reports=reports)

    def annotate(
        self, parsed: ParsedLevels, *, include_relations: bool = True
    ) -> FastaAnnotationResult:
        """Verify peptides and then merge protein-group annotations in memory.

        A result whose only level is ``protein`` has no peptides to verify and takes the merge
        alone. Set ``include_relations=False`` for standalone H5AD.
        """
        if set(parsed.levels) == {"protein"}:
            return self.merge_annotations(parsed, include_relations=include_relations)
        verified = self.verify_peptides(parsed)
        annotated = self.merge_annotations(verified.parsed, include_relations=include_relations)
        return FastaAnnotationResult(
            parsed=annotated.parsed,
            reports=FastaAnnotationReports(
                peptide_levels=verified.reports.peptide_levels,
                protein_groups=annotated.reports.protein_groups,
            ),
        )


def add_peptide_properties(parsed: ParsedLevels) -> ParsedLevels:
    """Attach sequence-derived properties to every peptide-derived level.

    Writes a feature-aligned ``varm["peptide_properties"]`` computed by
    ``protein_fasta.api.peptide_property_frame`` from each level's ``ProForma_peptide``.
    No protein database is needed. A feature without a sequence, or with a residue outside the 20
    standard amino acids, has null properties.

    Raises:
        FastaAnnotationError: If the result has no peptide-derived level, already contains the
            output, or already records the operation.
        ValueError: If a sequence is not stripped upper-case letters.
    """
    inputs = peptide_inputs(parsed)
    if not inputs:
        raise FastaAnnotationError(_NO_PEPTIDE_LEVEL)
    properties = {
        name: peptide_level_properties(level.frame, level.sequence_column)
        for name, level in inputs.items()
    }
    return apply_peptide_properties(
        parsed, properties, protein_fasta_version=version("protein-fasta")
    )


__all__ = [
    "FastaAnnotationParameters",
    "FastaAnnotationReports",
    "FastaAnnotationResult",
    "FastaAnnotator",
    "add_peptide_properties",
]


def infer_proteins(
    parsed: ParsedLevels, *, include_relations: bool = True
) -> FastaAnnotationResult:
    """Infer groups once from verified peptides. Omit collection links for standalone H5AD."""
    source, inputs = inference_inputs(parsed)
    inference = fit(inputs[source])
    annotated = apply_inference(
        parsed, source, inputs, inference, version("prozor"), include_relations
    )
    return FastaAnnotationResult(annotated, FastaAnnotationReports({}, {}, inference.counts))
