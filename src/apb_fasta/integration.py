"""Translate between APB2 result values and FASTA calculations."""

from __future__ import annotations

from collections.abc import Iterable
from copy import deepcopy
from dataclasses import asdict
from pathlib import PurePath
from typing import cast

import polars as pl
from apb2.api import JsonValue, ParsedLevel, ParsedLevels

from apb_fasta.calculation.inference import GROUP, STATUS, Inference, evidence, project
from apb_fasta.calculation.matching import PeptideLevelInput
from apb_fasta.calculation.protein_groups import ProteinGroupInput
from apb_fasta.calculation.results import (
    FastaAnnotationReports,
    PeptideCoverage,
    PeptideLevelMatch,
    ProteinGroupCoverage,
    ProteinGroupMatch,
)
from apb_fasta.errors import FastaAnnotationError

FASTA_SCHEMA_VERSION = "5"
FASTA_VALIDATION_NAME = "fasta_validation"
FASTA_SUMMARY_NAME = "fasta"
MEMBER_TABLE_NAME = "fasta_protein_group_members"
MEMBER_RELATION_NAME = "fasta_protein_group_membership"
PEPTIDE_PROPERTIES_NAME = "peptide_properties"
PEPTIDE_VERIFICATION_OPERATION = "peptide_verification"
PROTEIN_ANNOTATION_OPERATION = "protein_annotation"
PEPTIDE_PROPERTIES_OPERATION = "peptide_properties"
_PEPTIDE_COLUMN = "ProForma_peptide"
_DECOY_COLUMN = "apb_Decoy"
_RESERVED_MEMBER_COLUMNS = frozenset({"source_level", "member_ordinal", "match_ordinal"})


def validate_protein_frame(proteins: pl.DataFrame, /) -> None:
    """Require the stable protein-fasta columns used by both calculations."""
    required = {
        "id",
        "description",
        "sequence",
        "fasta_source_path",
        "fasta_source_checksum",
        "fasta_source_ordinal",
        "fasta_record_ordinal",
    }
    missing = sorted(required.difference(proteins.columns))
    if missing:
        raise FastaAnnotationError(f"protein frame is missing required columns {missing}")
    if proteins.get_column("id").null_count():
        raise FastaAnnotationError("protein frame contains a missing id")
    if proteins.get_column("sequence").null_count():
        raise FastaAnnotationError("protein frame contains a missing sequence")


def peptide_inputs(parsed: ParsedLevels, /) -> dict[str, PeptideLevelInput]:
    """Extract every peptide-derived level carrying APB2's canonical sequence."""
    result: dict[str, PeptideLevelInput] = {}
    for name, level in parsed.levels.items():
        if name == "protein" or _PEPTIDE_COLUMN not in level.var.frame.columns:
            continue
        if _DECOY_COLUMN not in level.var.frame.columns:
            raise FastaAnnotationError(f"level {name!r} lacks apb2's {_DECOY_COLUMN} marking")
        result[name] = PeptideLevelInput(
            frame=level.var.frame,
            sequence_column=_PEPTIDE_COLUMN,
            accession_column=_role_column(level.var.roles, level.var.frame, "fasta_accessions"),
            decoy_column=_DECOY_COLUMN,
            protein_assignment_column=_role_column(
                level.var.roles, level.var.frame, "protein_assignment"
            ),
        )
    return result


def protein_group_inputs(parsed: ParsedLevels, /) -> dict[str, ProteinGroupInput]:
    """Extract every level whose features name FASTA accessions through apb2's role.

    The protein level and peptide-derived levels alike; a level without the role is left out.
    """
    result: dict[str, ProteinGroupInput] = {}
    for name, level in parsed.levels.items():
        accession_column = _role_column(level.var.roles, level.var.frame, "fasta_accessions")
        if accession_column is None:
            continue
        collisions = _RESERVED_MEMBER_COLUMNS.intersection(level.var.key_columns)
        if collisions:
            raise FastaAnnotationError(
                f"level {name!r} variable keys collide with FASTA member columns "
                f"{sorted(collisions)}"
            )
        result[name] = ProteinGroupInput(
            level=name,
            frame=level.var.frame,
            key_columns=level.var.key_columns,
            accession_column=accession_column,
        )
    return result


def member_table_name(level: str, /) -> str:
    """The member table of one annotated level; the protein level's carries no suffix."""
    return MEMBER_TABLE_NAME if level == "protein" else f"{MEMBER_TABLE_NAME}_{level}"


def member_relation_name(level: str, /) -> str:
    """The membership relation of one annotated level; the protein level's carries no suffix."""
    return MEMBER_RELATION_NAME if level == "protein" else f"{MEMBER_RELATION_NAME}_{level}"


def validate_peptide_output_names(
    parsed: ParsedLevels,
    matches: dict[str, PeptideLevelMatch],
    /,
) -> None:
    """Reject peptide-verification collisions before constructing a replacement."""
    _validate_operation_metadata(parsed, PEPTIDE_VERIFICATION_OPERATION)
    for name in matches:
        level_name = name
        if FASTA_VALIDATION_NAME in parsed.levels[level_name].varm:
            raise FastaAnnotationError(
                f"level {name!r} already contains varm[{FASTA_VALIDATION_NAME!r}]"
            )
        _level_record(parsed.levels[level_name], name)


def validate_protein_output_names(parsed: ParsedLevels, levels: Iterable[str], /) -> None:
    """Reject protein-annotation collisions before constructing a replacement."""
    _validate_operation_metadata(parsed, PROTEIN_ANNOTATION_OPERATION)
    for name in levels:
        level = parsed.levels[name]
        _level_record(level, name)
        if FASTA_SUMMARY_NAME in level.varm:
            raise FastaAnnotationError(
                f"level {name!r} already contains varm[{FASTA_SUMMARY_NAME!r}]"
            )
        table = member_table_name(name)
        if table in parsed.annotation_tables:
            raise FastaAnnotationError(f"result already contains annotation table {table!r}")
        relation = member_relation_name(name)
        if relation in parsed.feature_relations:
            raise FastaAnnotationError(f"result already contains feature relation {relation!r}")


def apply_peptide_matches(
    parsed: ParsedLevels,
    matches: dict[str, PeptideLevelMatch],
    /,
    *,
    requested_backend: str,
    resolved_backend: str,
    protein_metadata: dict[str, JsonValue],
) -> tuple[ParsedLevels, FastaAnnotationReports]:
    """Attach peptide verification to a deep replacement of the APB2 result."""
    validate_peptide_output_names(parsed, matches)
    result = deepcopy(parsed)
    for name, match in matches.items():
        level_name = name
        result.levels[level_name].varm[FASTA_VALIDATION_NAME] = match.summary.clone()
        level = result.levels[level_name]
        level.metadata["fasta"] = _merged(
            _level_record(level, level_name), _peptide_record(match.coverage)
        )
    _record_operation_metadata(
        result,
        PEPTIDE_VERIFICATION_OPERATION,
        {
            "requested_backend": requested_backend,
            "resolved_backend": resolved_backend,
            **protein_metadata,
        },
    )
    reports = FastaAnnotationReports(
        peptide_levels={name: match.coverage for name, match in matches.items()},
        protein_groups={},
    )
    return result, reports


def apply_protein_group_matches(
    parsed: ParsedLevels,
    matches: dict[str, ProteinGroupMatch],
    /,
    *,
    include_relations: bool,
    protein_metadata: dict[str, JsonValue],
) -> tuple[ParsedLevels, FastaAnnotationReports]:
    """Attach each level's FASTA annotations to a deep replacement of the APB2 result."""
    validate_protein_output_names(parsed, matches)
    result = deepcopy(parsed)
    for name, match in matches.items():
        level = result.levels[name]
        level.varm[FASTA_SUMMARY_NAME] = match.summary.clone()
        level.metadata["fasta"] = _merged(
            _level_record(level, name), _protein_record(name, match.coverage, include_relations)
        )
        if not include_relations:
            continue
        table = member_table_name(name)
        result = result.with_annotation_table(
            table,
            match.members.clone(),
            match.member_key_columns,
            {"producer": "apb-fasta", "schema_version": "1"},
        ).with_feature_relation(
            member_relation_name(name),
            match.relation.select(
                source=pl.lit(table),
                row=pl.col("row"),
                target=pl.lit(name),
                column=pl.col("column"),
                value=pl.col("value"),
            ),
            {"producer": "apb-fasta", "semantic": "member_of"},
        )
    _record_operation_metadata(
        result,
        PROTEIN_ANNOTATION_OPERATION,
        protein_metadata,
    )
    return result, FastaAnnotationReports(
        peptide_levels={},
        protein_groups={name: match.coverage for name, match in matches.items()},
    )


def apply_peptide_properties(
    parsed: ParsedLevels,
    properties: dict[str, pl.DataFrame],
    /,
    *,
    protein_fasta_version: str,
) -> ParsedLevels:
    """Attach feature-aligned peptide properties to a deep replacement of the APB2 result."""
    _validate_operation_metadata(parsed, PEPTIDE_PROPERTIES_OPERATION)
    for name in properties:
        if PEPTIDE_PROPERTIES_NAME in parsed.levels[name].varm:
            raise FastaAnnotationError(
                f"level {name!r} already contains varm[{PEPTIDE_PROPERTIES_NAME!r}]"
            )
    result = deepcopy(parsed)
    for name, frame in properties.items():
        result.levels[name].varm[PEPTIDE_PROPERTIES_NAME] = frame.clone()
        level = result.levels[name]
        level.metadata["fasta"] = _merged(
            _level_record(level, name),
            {"details": [{"slot": "varm", "name": PEPTIDE_PROPERTIES_NAME}]},
        )
    _record_operation_metadata(
        result,
        PEPTIDE_PROPERTIES_OPERATION,
        {"protein_fasta_version": protein_fasta_version},
    )
    return result


def protein_frame_metadata(proteins: pl.DataFrame, /) -> dict[str, JsonValue]:
    """Return bounded source and schema provenance for one protein frame."""
    sources = (
        proteins.select(
            "fasta_source_ordinal",
            "fasta_source_path",
            "fasta_source_checksum",
        )
        .unique(maintain_order=True)
        .sort("fasta_source_ordinal")
        .to_dicts()
    )
    return {
        "protein_count": proteins.height,
        "protein_columns": list(proteins.columns),
        "sources": {
            str(_json_scalar(source["fasta_source_ordinal"])): {
                "ordinal": _json_scalar(source["fasta_source_ordinal"]),
                "file_name": PurePath(str(source["fasta_source_path"])).name,
                "checksum": _json_scalar(source["fasta_source_checksum"]),
            }
            for source in sources
        },
    }


def _validate_operation_metadata(parsed: ParsedLevels, operation: str) -> None:
    metadata = parsed.metadata.get("fasta")
    if metadata is None:
        return
    if not isinstance(metadata, dict):
        raise FastaAnnotationError("result metadata 'fasta' section is not an object")
    provenance = metadata.get("provenance", {})
    if not isinstance(provenance, dict):
        raise FastaAnnotationError("result FASTA provenance is not an object")
    if operation in provenance:
        raise FastaAnnotationError(f"result already contains FASTA operation {operation!r}")


def _record_operation_metadata(
    parsed: ParsedLevels,
    operation: str,
    operation_metadata: dict[str, JsonValue],
) -> None:
    existing = parsed.metadata.get("fasta")
    metadata: dict[str, JsonValue]
    if existing is None:
        metadata = {"schema_version": FASTA_SCHEMA_VERSION, "provenance": {}}
    else:
        metadata = cast(dict[str, JsonValue], deepcopy(existing))
    provenance = metadata.setdefault("provenance", {})
    if not isinstance(provenance, dict):
        raise FastaAnnotationError("result FASTA provenance is not an object")
    provenance[operation] = operation_metadata
    parsed.metadata["fasta"] = metadata


def _level_record(level: ParsedLevel, name: str) -> dict[str, JsonValue]:
    """One level's FASTA record so far; absent until an operation writes it."""
    record = level.metadata.get("fasta", {})
    if not isinstance(record, dict):
        raise FastaAnnotationError(f"level {name!r} FASTA record is not an object")
    return record


def _merged(record: dict[str, JsonValue], addition: dict[str, JsonValue]) -> dict[str, JsonValue]:
    """A level's FASTA record with one more operation's result, summary and tables."""
    merged = dict(record)
    for field, value in addition.items():
        previous = record.get(field)
        if previous is None:
            merged[field] = value
        elif isinstance(previous, dict) and isinstance(value, dict):
            merged[field] = {**previous, **value}
        elif isinstance(previous, list) and isinstance(value, list):
            merged[field] = [*previous, *value]
        else:
            raise FastaAnnotationError(f"level FASTA record field {field!r} has another type")
    return merged


def _peptide_record(coverage: PeptideCoverage) -> dict[str, JsonValue]:
    """A peptide level's FASTA record: the verification result, its summary and its table."""
    return {
        "result": {PEPTIDE_VERIFICATION_OPERATION: cast(dict[str, JsonValue], asdict(coverage))},
        "summary": [
            _count("matched_features", "Peptides in the FASTA", coverage.matched_feature_count),
            _count(
                "unmatched_features",
                "Unmatched peptides",
                coverage.unmatched_feature_count,
                problem=True,
            ),
            _count("decoy_features", "Decoy peptides", coverage.decoy_feature_count),
        ],
        "details": [{"slot": "varm", "name": FASTA_VALIDATION_NAME}],
    }


def _protein_record(
    level: str, coverage: ProteinGroupCoverage, include_relations: bool
) -> dict[str, JsonValue]:
    """An annotated level's FASTA record: member coverage, its summary and its tables."""
    return {
        "result": {PROTEIN_ANNOTATION_OPERATION: cast(dict[str, JsonValue], asdict(coverage))},
        "summary": [
            _count(
                "matched_members",
                "Protein-group members in the FASTA",
                coverage.matched_member_count,
                unit="members",
            ),
            _count(
                "unmatched_members",
                "Protein-group members absent from the FASTA",
                coverage.unmatched_member_count,
                unit="members",
                problem=True,
            ),
            _count(
                "ambiguous_members",
                "Ambiguous protein-group members",
                coverage.ambiguous_member_count,
                unit="members",
                problem=True,
            ),
        ],
        "details": [
            {"slot": "varm", "name": FASTA_SUMMARY_NAME},
            *(
                [
                    {"slot": "annotation_tables", "name": member_table_name(level)},
                    {"slot": "feature_relations", "name": member_relation_name(level)},
                ]
                if include_relations
                else []
            ),
        ],
    }


def _count(
    name: str, label: str, value: int, *, unit: str = "features", problem: bool = False
) -> JsonValue:
    """One count; a count of problems is ``attention`` above zero."""
    status = "attention" if problem and value else "ok"
    return {"name": name, "label": label, "value": value, "unit": unit, "status": status}


def _role_column(roles: dict[str, str], frame: pl.DataFrame, role: str) -> str | None:
    value = roles.get(role)
    return value if isinstance(value, str) and value in frame.columns else None


def _json_scalar(value: object) -> bool | int | float | str | None:
    if value is None or isinstance(value, bool | int | float | str):
        return value
    raise FastaAnnotationError(f"protein source provenance contains {type(value).__name__}")


INFERENCE_OPERATION = "protein_inference"
INFERENCE_NAME = "fasta_inference"
GROUP_TABLE = "fasta_inferred_protein_groups"
GROUP_LINKS = "fasta_inferred_protein_membership"


def inference_inputs(parsed: ParsedLevels) -> tuple[str, dict[str, pl.DataFrame]]:
    """Read the recorded verification and reject a second inference on the same result."""
    _validate_operation_metadata(parsed, INFERENCE_OPERATION)
    source = next(
        (k for k in ("peptidoform_ion", "peptidoform", "peptide") if k in parsed.levels), None
    )
    if source is None:
        raise FastaAnnotationError("Protein inference requires a peptide-derived level")
    fasta = parsed.metadata.get("fasta")
    provenance = fasta.get("provenance") if isinstance(fasta, dict) else None
    if not isinstance(provenance, dict) or PEPTIDE_VERIFICATION_OPERATION not in provenance:
        raise FastaAnnotationError("Run apb-fasta verify-peptides before protein inference")
    inputs: dict[str, pl.DataFrame] = {}
    for name, level in parsed.levels.items():
        if INFERENCE_NAME in level.varm:
            raise FastaAnnotationError(f"{name} already contains {INFERENCE_NAME}")
        if name != source and FASTA_VALIDATION_NAME not in level.varm:
            continue
        if _PEPTIDE_COLUMN not in level.var.frame:
            raise FastaAnnotationError(f"{name} lacks {_PEPTIDE_COLUMN}")
        if FASTA_VALIDATION_NAME not in level.varm:
            raise FastaAnnotationError(f"Run apb-fasta verify-peptides on {name}")
        inputs[name] = evidence(level.var.frame, level.varm[FASTA_VALIDATION_NAME])
    return source, inputs


def apply_inference(
    parsed: ParsedLevels,
    source: str,
    inputs: dict[str, pl.DataFrame],
    inference: Inference,
    prozor_version: str,
    include_relations: bool,
) -> ParsedLevels:
    """Write the same canonical identities in feature tables and collection relations."""
    result = deepcopy(parsed)
    links: list[pl.DataFrame] = []
    for name, frame in inputs.items():
        level = result.levels[name]
        aligned, coords = project(frame, inference)
        level.varm[INFERENCE_NAME] = aligned
        counts = {
            key: int((aligned[STATUS] == key).sum())
            for key in ("assigned", "decoy", "contaminant", "unmatched", "absent_evidence")
        }
        metrics = {**inference.counts, **counts}
        level.metadata["fasta"] = _merged(
            _level_record(level, name),
            {
                "result": {INFERENCE_OPERATION: cast(dict[str, JsonValue], metrics)},
                "summary": [
                    _count(
                        "inference_" + key,
                        key.replace("_", " ").capitalize(),
                        value,
                        unit="count",
                        problem=key == "unassigned_eligible_peptides",
                    )
                    for key, value in metrics.items()
                ],
                "details": [{"slot": "varm", "name": INFERENCE_NAME}],
            },
        )
        if include_relations:
            links.append(
                coords.select(
                    pl.lit(name).alias("source"),
                    "row",
                    pl.lit(GROUP_TABLE).alias("target"),
                    "column",
                    pl.lit(1.0).alias("value"),
                )
            )
    if include_relations:
        result = result.with_annotation_table(
            GROUP_TABLE,
            inference.groups,
            (GROUP,),
            {"producer": "apb-fasta", "schema_version": "1"},
        ).with_feature_relation(
            GROUP_LINKS, pl.concat(links), {"producer": "apb-fasta", "semantic": "assigned_to"}
        )
    _record_operation_metadata(
        result,
        INFERENCE_OPERATION,
        {
            "algorithm": "prozor.greedy_parsimony",
            "prozor_version": prozor_version,
            "evidence_level": source,
            "sequence": _PEPTIDE_COLUMN,
            "subsume": True,
            "verification": "fasta.provenance.peptide_verification",
            "exclude": "apb_Decoy,apb_Contaminant,fasta_matches_contaminant",
            "group_id": "sorted winning FASTA IDs joined by semicolon",
            "varm": INFERENCE_NAME,
            "counts": cast(dict[str, JsonValue], inference.counts),
            **({"group_table": GROUP_TABLE, "relation": GROUP_LINKS} if include_relations else {}),
        },
    )
    return result
