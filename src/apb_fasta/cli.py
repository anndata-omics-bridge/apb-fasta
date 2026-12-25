"""Thin command-line composition for independent APB2 FASTA operations."""

from __future__ import annotations

import sys
from pathlib import Path
from time import perf_counter
from typing import Literal

from apb2.api import ParsedLevels, read_parsed_levels, write_parsed_levels
from cyclopts import App
from loguru import logger

from apb_fasta.api import (
    FastaAnnotationParameters,
    FastaAnnotationResult,
    FastaAnnotator,
)
from apb_fasta.api import (
    infer_proteins as infer,
)

app = App(
    name="apb-fasta",
    help="Verify peptides, annotate and infer protein groups",
    help_on_error=True,
)


@app.command
def verify_peptides(
    source: Path,
    *fasta_paths: Path,
    output: Path,
    formats: tuple[str, ...] = ("uniprotkb", "refseq"),
    backend: Literal["auto", "ahocorapy", "ahocorasick_rs"] = "auto",
) -> int:
    """Verify stripped peptide sequences in SOURCE against FASTA_PATHS."""
    try:
        _require_new_target(source, output)
        annotator = FastaAnnotator.read(
            fasta_paths,
            formats,
            FastaAnnotationParameters(matcher_backend=backend),
        )
        result = annotator.verify_peptides(read_parsed_levels(source))
        _write_result(result, output)
        _report_peptide_verification(result)
    except (OSError, ValueError) as error:
        logger.error(str(error))
        return 1
    logger.info("wrote peptide-verified APB2 result to {}", output)
    return 0


@app.command
def merge_annotations(
    source: Path,
    *fasta_paths: Path,
    output: Path,
    formats: tuple[str, ...] = ("uniprotkb", "refseq"),
) -> int:
    """Merge FASTA annotations into the reported protein groups in SOURCE."""
    try:
        _require_new_target(source, output)
        annotator = FastaAnnotator.read(fasta_paths, formats)
        result = annotator.merge_annotations(
            read_parsed_levels(source), include_relations=output.suffix != ".h5ad"
        )
        _write_result(result, output)
        _report_protein_annotations(result)
    except (OSError, ValueError) as error:
        logger.error(str(error))
        return 1
    logger.info("wrote FASTA-annotated APB2 result to {}", output)
    return 0


def _infer(result: ParsedLevels, output: Path) -> FastaAnnotationResult:
    start = perf_counter()
    inferred = infer(result, include_relations=output.suffix != ".h5ad")
    logger.info(
        "Protein inference {} seconds={:.3f}", inferred.reports.inference, perf_counter() - start
    )
    return inferred


@app.command
def infer_proteins(source: Path, *, output: Path) -> int:
    """Infer protein groups from an APB result already processed by verify-peptides."""
    try:
        _require_new_target(source, output)
        _write_result(_infer(read_parsed_levels(source), output), output)
    except (OSError, ValueError) as error:
        logger.error(str(error))
        return 1
    return 0


@app.command
def run(
    source: Path,
    *fasta_paths: Path,
    output: Path,
    formats: tuple[str, ...] = ("uniprotkb", "refseq"),
    backend: Literal["auto", "ahocorapy", "ahocorasick_rs"] = "auto",
    infer_proteins: bool = False,
) -> int:
    """Verify peptides, annotate and optionally infer proteins in one run."""
    try:
        _require_new_target(source, output)
        annotator = FastaAnnotator.read(
            fasta_paths,
            formats,
            FastaAnnotationParameters(matcher_backend=backend),
        )
        result = annotator.annotate(
            read_parsed_levels(source), include_relations=output.suffix != ".h5ad"
        )
        _report_peptide_verification(result)
        _report_protein_annotations(result)
        if infer_proteins:
            if set(result.parsed.levels) == {"protein"}:
                logger.info("No peptide evidence for inference on a protein-only result")
            else:
                result = _infer(result.parsed, output)
        _write_result(result, output)
    except (OSError, ValueError) as error:
        logger.error(str(error))
        return 1
    logger.info("wrote peptide-verified and FASTA-annotated APB2 result to {}", output)
    return 0


def _require_new_target(source: Path, target: Path, /) -> None:
    if source.resolve() == target.resolve():
        raise ValueError("output must differ from source")
    if target.exists():
        raise ValueError(f"output already exists: {target}")


def _write_result(result: FastaAnnotationResult, output: Path) -> None:
    write_parsed_levels(result.parsed, output)


def _report_peptide_verification(result: FastaAnnotationResult) -> None:
    for level, coverage in result.reports.peptide_levels.items():
        logger.info(
            "level={} peptides_in_fasta={}/{} il_only={} unmatched={} decoys={} "
            "unique_sequences={} match_sites={}",
            level,
            coverage.matched_feature_count,
            coverage.feature_count - coverage.decoy_feature_count,
            coverage.il_only_matched_feature_count,
            coverage.unmatched_feature_count,
            coverage.decoy_feature_count,
            coverage.unique_sequence_count,
            coverage.match_site_count,
        )


def _report_protein_annotations(result: FastaAnnotationResult) -> None:
    for level, coverage in result.reports.protein_groups.items():
        logger.info(
            "level={} protein_groups={} members_in_fasta={}/{} unmatched={} ambiguous={}",
            level,
            coverage.group_count,
            coverage.matched_member_count,
            coverage.member_count,
            coverage.unmatched_member_count,
            coverage.ambiguous_member_count,
        )


def main() -> int:
    """Run the console application."""
    result = app()
    return int(result) if result is not None else 0


if __name__ == "__main__":
    sys.exit(main())
