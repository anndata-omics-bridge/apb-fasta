"""Public FASTA annotation lifecycle and APB2 persistence."""

from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
from typing import Any

import polars as pl
import pytest
from apb2.api import JsonValue, ParsedLevel, ParsedLevels, read_parsed_levels, write_parsed_levels
from protein_fasta.api import ProteinDatabase, refseq, uniprotkb

from apb_fasta.api import FastaAnnotator, add_peptide_properties
from apb_fasta.cli import app
from apb_fasta.errors import FastaAnnotationError


def _level(
    name: str,
    var: pl.DataFrame,
    key_columns: tuple[str, ...],
    column_roles: dict[str, str],
) -> ParsedLevel:
    return ParsedLevel.build(
        pl.DataFrame({"Run": ["run1"]}),
        ("Run",),
        var,
        key_columns,
        column_roles,
        primary_layer="Intensity",
        abundance={
            "Intensity": pl.DataFrame({"obs_0": [float(index + 1) for index in range(var.height)]})
        },
        uns={"quantification_level": name},
    )


def _parsed() -> ParsedLevels:
    peptide = _level(
        "peptide",
        pl.DataFrame(
            {
                "ProForma_peptide": ["PEPTIDE", "OTHER", "MISSING"],
                "Proteins": ["P1;P2", "P2", "P9"],
                "apb_Decoy": [False, False, False],
            }
        ),
        ("ProForma_peptide",),
        {"fasta_accessions": "Proteins", "protein_assignment": "Proteins"},
    )
    protein = _level(
        "protein",
        pl.DataFrame(
            {
                "ProteinGroup": ["P1;P2", "P3", "P9"],
                "Proteins": ["P1;P2", "P3", "P9"],
            }
        ),
        ("ProteinGroup",),
        {"fasta_accessions": "Proteins"},
    )
    return ParsedLevels(levels={"peptide": peptide, "protein": protein}, uns={})


def _proteins() -> pl.DataFrame:
    return pl.DataFrame(
        {
            "id": ["sp|P1|ONE", "sp|P2|TWO", "REV_sp|P2|TWO"],
            "description": ["Protein one", "Protein two", "Decoy protein two"],
            "sequence": ["MPEPTIDEK", "XXPEPTIDEXX", "MOTHERK"],
            "accession": ["P1", "P2", "P2"],
            "protein_name": ["One", "Two", "Two decoy"],
            "gene_name": ["G1", "G2", "G2"],
            "organism_name": ["Human", "Human", "Human"],
            "is_decoy": [False, False, True],
            "is_contaminant": [False, False, False],
            "fasta_source_path": ["human.fasta", "human.fasta", "decoy.fasta"],
            "fasta_source_checksum": ["a", "a", "b"],
            "fasta_source_ordinal": [0, 0, 1],
            "fasta_record_ordinal": [0, 1, 0],
        }
    )


def test_annotate_verifies_peptides_and_merges_annotations_without_mutating_input() -> None:
    source = _parsed()

    result = FastaAnnotator(_proteins()).annotate(source)

    assert source.levels["peptide"].varm == {}
    assert source.levels["protein"].varm == {}
    assert "fasta_validation" in result.parsed.levels["peptide"].varm
    assert "fasta" in result.parsed.levels["protein"].varm
    assert "fasta_protein_group_members" in result.parsed.annotation_tables
    assert "fasta_protein_group_membership" in result.parsed.feature_relations
    assert result.reports.peptide_levels["peptide"].matched_feature_count == 2
    validation = result.parsed.levels["peptide"].varm["fasta_validation"]
    # P2 names a target and a decoy record; the leading protein is the first in the FASTA.
    assert validation["reported_leading_description"].to_list() == [
        "Protein one",
        "Protein two",
        None,
    ]
    assert set(result.reports.protein_groups) == {"peptide", "protein"}
    assert result.reports.protein_groups["protein"].member_count == 4
    assert result.reports.protein_groups["protein"].matched_member_count == 2
    assert result.reports.protein_groups["protein"].ambiguous_member_count == 1
    metadata = result.parsed.metadata["fasta"]
    assert isinstance(metadata, dict)
    assert set(metadata) == {"schema_version", "provenance"}
    assert metadata["schema_version"] == "5"
    assert isinstance(metadata["provenance"], dict)
    assert set(metadata["provenance"]) == {"peptide_verification", "protein_annotation"}
    coverage = result.reports.peptide_levels["peptide"]
    peptide = result.parsed.levels["peptide"].metadata["fasta"]
    assert isinstance(peptide, dict)
    assert peptide["details"] == [
        {"slot": "varm", "name": "fasta_validation"},
        {"slot": "varm", "name": "fasta"},
        {"slot": "annotation_tables", "name": "fasta_protein_group_members_peptide"},
        {"slot": "feature_relations", "name": "fasta_protein_group_membership_peptide"},
    ]
    assert _summary(peptide)[:3] == [
        ("matched_features", coverage.matched_feature_count, "ok"),
        (
            "unmatched_features",
            coverage.unmatched_feature_count,
            _problem(coverage.unmatched_feature_count),
        ),
        ("decoy_features", coverage.decoy_feature_count, "ok"),
    ]
    groups = result.reports.protein_groups["protein"]
    protein = result.parsed.levels["protein"].metadata["fasta"]
    assert isinstance(protein, dict)
    assert protein["result"] == {"protein_annotation": asdict(groups)}
    assert _summary(protein) == [
        ("matched_members", 2, "ok"),
        (
            "unmatched_members",
            groups.unmatched_member_count,
            _problem(groups.unmatched_member_count),
        ),
        ("ambiguous_members", 1, "attention"),
    ]
    assert protein["details"] == [
        {"slot": "varm", "name": "fasta"},
        {"slot": "annotation_tables", "name": "fasta_protein_group_members"},
        {"slot": "feature_relations", "name": "fasta_protein_group_membership"},
    ]


def test_operations_run_independently() -> None:
    parsed = _parsed()
    annotator = FastaAnnotator(_proteins())

    verified = annotator.verify_peptides(parsed)
    annotated = annotator.merge_annotations(parsed)

    assert "fasta_validation" in verified.parsed.levels["peptide"].varm
    assert verified.parsed.levels["protein"].varm == {}
    assert verified.parsed.annotation_tables == {}
    assert verified.reports.protein_groups == {}
    assert set(annotated.parsed.levels["peptide"].varm) == {"fasta"}
    assert "fasta" in annotated.parsed.levels["protein"].varm
    assert annotated.reports.peptide_levels == {}
    assert set(annotated.reports.protein_groups) == {"peptide", "protein"}


def test_operations_compose_in_memory() -> None:
    annotator = FastaAnnotator(_proteins())
    verified = annotator.verify_peptides(_parsed())

    complete = annotator.merge_annotations(verified.parsed)

    assert "fasta_validation" in complete.parsed.levels["peptide"].varm
    assert "fasta" in complete.parsed.levels["protein"].varm
    metadata = complete.parsed.metadata["fasta"]
    assert isinstance(metadata, dict)
    assert set(metadata) == {"schema_version", "provenance"}
    assert isinstance(metadata["provenance"], dict)
    assert set(metadata["provenance"]) == {"peptide_verification", "protein_annotation"}


def test_annotate_equals_explicit_composition() -> None:
    parsed = _parsed()
    annotator = FastaAnnotator(_proteins())

    combined = annotator.annotate(parsed)
    verified = annotator.verify_peptides(parsed)
    explicit = annotator.merge_annotations(verified.parsed)

    assert combined.reports.peptide_levels == verified.reports.peptide_levels
    assert combined.reports.protein_groups == explicit.reports.protein_groups
    assert combined.parsed.metadata == explicit.parsed.metadata
    assert (
        combined.parsed.levels["peptide"]
        .varm["fasta_validation"]
        .equals(explicit.parsed.levels["peptide"].varm["fasta_validation"])
    )
    assert (
        combined.parsed.levels["protein"]
        .varm["fasta"]
        .equals(explicit.parsed.levels["protein"].varm["fasta"])
    )
    combined_members = combined.parsed.annotation_tables["fasta_protein_group_members"]
    explicit_members = explicit.parsed.annotation_tables["fasta_protein_group_members"]
    assert combined_members.frame.equals(explicit_members.frame)
    combined_relation = combined.parsed.feature_relations["fasta_protein_group_membership"]
    explicit_relation = explicit.parsed.feature_relations["fasta_protein_group_membership"]
    assert combined_relation.coordinates.equals(explicit_relation.coordinates)


def test_one_annotator_processes_independent_results() -> None:
    annotator = FastaAnnotator(_proteins())
    first_input = _parsed()
    second_input = _parsed()

    first = annotator.verify_peptides(first_input)
    second = annotator.verify_peptides(second_input)

    assert first.parsed is not second.parsed
    assert (
        first.parsed.levels["peptide"]
        .varm["fasta_validation"]
        .equals(second.parsed.levels["peptide"].varm["fasta_validation"])
    )
    assert first_input.levels["peptide"].varm == {}
    assert second_input.levels["peptide"].varm == {}


def test_operations_compose_in_reverse_order() -> None:
    annotator = FastaAnnotator(_proteins())
    annotated = annotator.merge_annotations(_parsed())

    complete = annotator.verify_peptides(annotated.parsed)

    assert "fasta_validation" in complete.parsed.levels["peptide"].varm
    assert "fasta" in complete.parsed.levels["protein"].varm


@pytest.mark.parametrize("suffix", [".h5mu", ".parquet", ".duckdb"])
def test_annotated_result_round_trips_through_multilevel_formats(
    suffix: str,
    tmp_path: Path,
) -> None:
    result = FastaAnnotator(_proteins()).annotate(_parsed()).parsed
    target = tmp_path / f"annotated{suffix}"

    write_parsed_levels(result, target)
    restored = read_parsed_levels(target)

    assert restored.levels["peptide"].varm["fasta_validation"].height == 3
    members = restored.annotation_tables["fasta_protein_group_members"]
    assert members.frame.height == 5
    relation = restored.feature_relations["fasta_protein_group_membership"]
    assert relation.coordinates["column"].to_list() == [0, 0, 0, 1, 2]
    assert relation.coordinates.select("source", "target").unique().rows() == [
        ("fasta_protein_group_members", "protein")
    ]


def test_a_result_without_protein_level_is_annotated_on_its_peptide_level() -> None:
    """apb-fasta#1: a peptide-only result takes the group-member annotations too."""
    parsed = _parsed()
    peptide_only = ParsedLevels(levels={"peptide": parsed.levels["peptide"]}, uns={})

    result = FastaAnnotator(_proteins()).annotate(peptide_only)

    summary = result.parsed.levels["peptide"].varm["fasta"]
    assert summary["any_member_in_fasta"].to_list() == [True, True, False]
    assert summary["fasta_gene_names"].to_list() == ["G1;G2", "G2", ""]
    members = result.parsed.annotation_tables["fasta_protein_group_members_peptide"]
    assert set(members.frame["source_level"].to_list()) == {"peptide"}
    relation = result.parsed.feature_relations["fasta_protein_group_membership_peptide"]
    assert relation.coordinates.select("source", "target").unique().rows() == [
        ("fasta_protein_group_members_peptide", "peptide")
    ]
    coverage = result.reports.protein_groups["peptide"]
    assert (coverage.member_count, coverage.matched_member_count) == (4, 3)


def test_a_protein_only_result_takes_the_merge_without_peptide_verification() -> None:
    protein_only = ParsedLevels(levels={"protein": _parsed().levels["protein"]}, uns={})
    annotator = FastaAnnotator(_proteins())

    result = annotator.annotate(protein_only)

    assert result.reports == annotator.merge_annotations(protein_only).reports
    assert result.reports.peptide_levels == {}
    assert "fasta" in result.parsed.levels["protein"].varm


def test_merge_annotations_needs_a_level_with_fasta_accessions() -> None:
    parsed = _parsed()
    without_role = ParsedLevels(
        levels={
            "peptide": _level(
                "peptide",
                parsed.levels["peptide"].var.frame,
                ("ProForma_peptide",),
                {},
            )
        },
        uns={},
    )

    with pytest.raises(FastaAnnotationError, match="no level declaring"):
        FastaAnnotator(_proteins()).merge_annotations(without_role)


def test_peptide_only_annotation_round_trips_through_h5ad(tmp_path: Path) -> None:
    parsed = _parsed()
    peptide_only = ParsedLevels(levels={"peptide": parsed.levels["peptide"]}, uns={})
    result = FastaAnnotator(_proteins()).verify_peptides(peptide_only).parsed
    target = tmp_path / "annotated.h5ad"

    write_parsed_levels(result, target)
    restored = read_parsed_levels(target)

    assert restored.levels["peptide"].varm["fasta_validation"].height == 3
    assert restored.annotation_tables == {}
    assert restored.feature_relations == {}


def test_annotator_rejects_owned_output_collisions() -> None:
    parsed = _parsed()
    parsed.levels["peptide"].varm["fasta_validation"] = pl.DataFrame({"old": [1, 2, 3]})

    with pytest.raises(FastaAnnotationError, match="already contains"):
        FastaAnnotator(_proteins()).verify_peptides(parsed)


def test_peptide_verification_requires_apb2_decoy_marking() -> None:
    parsed = _parsed()
    parsed.levels["peptide"].var.frame = parsed.levels["peptide"].var.frame.drop("apb_Decoy")

    with pytest.raises(FastaAnnotationError, match="lacks apb2's apb_Decoy marking"):
        FastaAnnotator(_proteins()).verify_peptides(parsed)


def test_annotator_rejects_repeating_an_applied_operation() -> None:
    annotator = FastaAnnotator(_proteins())
    verified = annotator.verify_peptides(_parsed())

    with pytest.raises(FastaAnnotationError, match="peptide_verification"):
        annotator.verify_peptides(verified.parsed)


def test_constructor_requires_protein_fasta_database_schema() -> None:
    with pytest.raises(FastaAnnotationError, match="missing required columns"):
        FastaAnnotator(_proteins().drop("fasta_source_checksum"))


def test_read_binds_the_parsed_fasta_in_file_order(tmp_path: Path) -> None:
    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(
        ">sp|P1|ONE_HUMAN Protein one OS=Homo sapiens OX=9606 GN=G1 PE=1 SV=1\nMPEPTIDEK\n"
        ">sp|P2|TWO_HUMAN Protein two OS=Homo sapiens OX=9606 GN=G2 PE=1 SV=1\nXXPEPTIDEXX\n",
        encoding="utf-8",
    )

    proteins = FastaAnnotator.read((fasta,)).proteins

    assert proteins.get_column("id").to_list() == ["sp|P1|ONE_HUMAN", "sp|P2|TWO_HUMAN"]
    assert proteins.get_column("accession").to_list() == ["P1", "P2"]
    assert proteins.get_column("fasta_record_ordinal").to_list() == [0, 1]


def test_read_accepts_the_protein_fasta_database_parquet(tmp_path: Path) -> None:
    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(
        ">sp|P1|ONE_HUMAN Protein one OS=Homo sapiens OX=9606 GN=G1 PE=1 SV=1\nMPEPTIDEK\n",
        encoding="utf-8",
    )
    parquet = tmp_path / "proteins.parquet"
    ProteinDatabase(uniprotkb, refseq).write_parquet((fasta,), parquet)

    stored = FastaAnnotator.read((parquet,)).proteins

    assert stored.equals(FastaAnnotator.read((fasta,)).proteins)


def test_read_requires_a_fasta_path() -> None:
    with pytest.raises(ValueError, match="at least one FASTA path is required"):
        FastaAnnotator.read(())


def test_read_refuses_an_unknown_header_format(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="unknown packaged protein format"):
        FastaAnnotator.read((tmp_path / "proteins.fasta",), formats=("genbank",))


@pytest.mark.parametrize(
    ("command", "has_verification", "has_annotations"),
    [
        ("verify-peptides", True, False),
        ("merge-annotations", False, True),
        ("run", True, True),
    ],
)
def test_cli_exposes_independent_and_combined_operations(
    command: str,
    has_verification: bool,
    has_annotations: bool,
    tmp_path: Path,
) -> None:
    source = tmp_path / "source.h5mu"
    fasta = tmp_path / "proteins.fasta"
    output = tmp_path / "annotated.h5mu"
    write_parsed_levels(_parsed(), source)
    fasta.write_text(
        (
            ">sp|P1|ONE Protein one OS=Human OX=9606 PE=1 SV=1\nMPEPTIDEK\n"
            ">sp|P2|TWO Protein two OS=Human OX=9606 PE=1 SV=1\nMOTHERK\n"
        ),
        encoding="utf-8",
    )

    status = app(
        [command, str(source), str(fasta), "--output", str(output)],
        exit_on_error=False,
        result_action="return_value",
    )

    assert status == 0
    restored = read_parsed_levels(output)
    assert ("fasta_validation" in restored.levels["peptide"].varm) is has_verification
    assert ("fasta" in restored.levels["protein"].varm) is has_annotations


def test_peptide_properties_attach_to_peptide_levels_without_mutating_input() -> None:
    source = _parsed()

    result = add_peptide_properties(source)

    assert source.levels["peptide"].varm == {}
    assert "fasta" not in source.metadata
    assert result.levels["protein"].varm == {}
    properties = result.levels["peptide"].varm["peptide_properties"]
    # "OTHER" contains pyrrolysine (O), so its properties are null.
    assert properties.get_column("length").to_list() == [7, None, 7]
    metadata = result.metadata["fasta"]
    assert isinstance(metadata, dict)
    provenance = metadata["provenance"]
    assert isinstance(provenance, dict)
    operation = provenance["peptide_properties"]
    assert isinstance(operation, dict)
    assert isinstance(operation["protein_fasta_version"], str)


def test_peptide_properties_compose_with_fasta_annotation() -> None:
    annotated = FastaAnnotator(_proteins()).annotate(_parsed()).parsed

    complete = add_peptide_properties(annotated)

    assert set(complete.levels["peptide"].varm) == {
        "fasta_validation",
        "fasta",
        "peptide_properties",
    }
    record = complete.levels["peptide"].metadata["fasta"]
    assert isinstance(record, dict)
    assert record["details"] == [
        {"slot": "varm", "name": "fasta_validation"},
        {"slot": "varm", "name": "fasta"},
        {"slot": "annotation_tables", "name": "fasta_protein_group_members_peptide"},
        {"slot": "feature_relations", "name": "fasta_protein_group_membership_peptide"},
        {"slot": "varm", "name": "peptide_properties"},
    ]
    metadata = complete.metadata["fasta"]
    assert isinstance(metadata, dict)
    assert isinstance(metadata["provenance"], dict)
    assert set(metadata["provenance"]) == {
        "peptide_verification",
        "protein_annotation",
        "peptide_properties",
    }


def test_peptide_verification_after_properties_keeps_both_tables() -> None:
    with_properties = add_peptide_properties(_parsed())

    verified = FastaAnnotator(_proteins()).annotate(with_properties).parsed

    record = verified.levels["peptide"].metadata["fasta"]
    assert isinstance(record, dict)
    assert record["details"] == [
        {"slot": "varm", "name": "peptide_properties"},
        {"slot": "varm", "name": "fasta_validation"},
        {"slot": "varm", "name": "fasta"},
        {"slot": "annotation_tables", "name": "fasta_protein_group_members_peptide"},
        {"slot": "feature_relations", "name": "fasta_protein_group_membership_peptide"},
    ]
    assert set(_summary_names(record)) == {
        "matched_features",
        "unmatched_features",
        "decoy_features",
        "matched_members",
        "unmatched_members",
        "ambiguous_members",
    }


def test_peptide_properties_refuse_a_second_application() -> None:
    once = add_peptide_properties(_parsed())

    with pytest.raises(FastaAnnotationError, match="already contains"):
        add_peptide_properties(once)


def test_peptide_properties_require_a_peptide_level() -> None:
    protein_only = ParsedLevels(levels={"protein": _parsed().levels["protein"]}, uns={})

    with pytest.raises(FastaAnnotationError, match="no peptide-derived level"):
        add_peptide_properties(protein_only)


@pytest.mark.parametrize("suffix", [".h5mu", ".parquet", ".duckdb"])
def test_peptide_properties_round_trip_through_multilevel_formats(
    suffix: str,
    tmp_path: Path,
) -> None:
    result = add_peptide_properties(_parsed())
    target = tmp_path / f"properties{suffix}"

    write_parsed_levels(result, target)
    restored = read_parsed_levels(target)

    properties = restored.levels["peptide"].varm["peptide_properties"]
    assert properties.get_column("length").to_list() == [7, None, 7]
    assert properties.get_column("c_terminal_residue").to_list() == ["E", None, "G"]
    assert properties.get_column("contains_tryptophan").to_list() == [False, None, False]


def _summary(record: dict[str, JsonValue]) -> list[tuple[Any, Any, Any]]:
    entries = record["summary"]
    assert isinstance(entries, list)
    return [
        (entry["name"], entry["value"], entry["status"])
        for entry in entries
        if isinstance(entry, dict)
    ]


def _problem(count: int) -> str:
    return "attention" if count else "ok"


def _summary_names(record: dict[str, JsonValue]) -> list[Any]:
    return [name for name, _, _ in _summary(record)]


def _inference_fixture() -> ParsedLevels:
    seq = ["PEPTIDE", "PEPTIDE", "STINK", "OTHER", "MISSING", "DECOY", "BAD", "WORSE"]
    ion = _level(
        "peptidoform_ion",
        pl.DataFrame(
            {
                "ProForma_ion": [str(i) for i in range(len(seq))],
                "ProForma_peptide": seq,
                "apb_Decoy": [s == "DECOY" for s in seq],
                "apb_Contaminant": [s == "BAD" for s in seq],
                "Proteins": ["vendor"] * len(seq),
            }
        ),
        ("ProForma_ion",),
        {"protein_assignment": "Proteins"},
    )
    proteins = _proteins().with_columns(
        sequence=pl.Series(["PEPTIDESTINKBADDECOY", "PEPTIDE", "WORSE"]),
        is_contaminant=pl.Series([False, False, True]),
        is_decoy=False,
    )
    return (
        FastaAnnotator(proteins)
        .verify_peptides(ParsedLevels(levels={"peptidoform_ion": ion}, uns={}))
        .parsed
    )


@pytest.mark.parametrize("suffix", [".h5ad", ".h5mu", ".parquet", ".duckdb"])
def test_inference_roundtrip(tmp_path: Path, suffix: str) -> None:
    from apb_fasta.api import infer_proteins

    source = _inference_fixture()
    original = source.levels["peptidoform_ion"]
    output = tmp_path / f"inferred{suffix}"
    result = infer_proteins(source, include_relations=suffix != ".h5ad")
    assert "fasta_inference" not in original.varm
    write_parsed_levels(result.parsed, output)
    restored = read_parsed_levels(output)
    level = restored.levels["peptidoform_ion"]
    assert level.var.frame["Proteins"].to_list() == ["vendor"] * 8
    assert level.layers["Intensity"].cells.equals(original.layers["Intensity"].cells)
    frame = level.varm["fasta_inference"]
    assert frame["inference_status"].to_list() == ["assigned"] * 3 + ["unmatched"] * 2 + [
        "decoy",
        "contaminant",
        "contaminant",
    ]
    assert frame["inferred_protein_assignment"].to_list() == ["sp|P1|ONE"] * 3 + [None] * 5
    assert frame["inferred_subsumed_proteins"][0] == "sp|P2|TWO"
    assert frame["inferred_group_peptide_count"][0] == 2
    if suffix != ".h5ad":
        assert restored.annotation_tables["fasta_inferred_protein_groups"].frame.height == 1
        relation = restored.feature_relations["fasta_inferred_protein_membership"]
        assert relation.coordinates["row"].to_list() == [0, 1, 2]
    with pytest.raises(ValueError, match="already"):
        infer_proteins(restored)


def test_inference_cli(tmp_path: Path) -> None:
    source = tmp_path / "verified.h5mu"
    target = tmp_path / "inferred.h5mu"
    write_parsed_levels(_inference_fixture(), source)
    args = ["infer-proteins", str(source), "--output", str(target)]
    assert app(args, result_action="return_value") == 0
    assert app(args, result_action="return_value") == 1
    assert "fasta_inference" in read_parsed_levels(target).levels["peptidoform_ion"].varm


def test_inference_empty_and_invalid_evidence(tmp_path: Path) -> None:
    from apb_fasta.api import infer_proteins

    with pytest.raises(ValueError, match="verify-peptides"):
        infer_proteins(_parsed())
    with pytest.raises(ValueError, match="peptide-derived"):
        infer_proteins(ParsedLevels(levels={"protein": _parsed().levels["protein"]}, uns={}))
    source = _inference_fixture()
    ion = source.levels["peptidoform_ion"]
    validation = ion.varm["fasta_validation"]
    ion.varm["fasta_validation"] = validation.with_columns(fasta_matching_protein_ids=pl.lit(""))
    with pytest.raises(ValueError, match="without FASTA protein IDs"):
        infer_proteins(source)
    ion.varm["fasta_validation"] = validation.with_columns(fasta_matches_contaminant=True)
    empty = infer_proteins(source)
    assert empty.reports.inference and empty.reports.inference["inferred_groups"] == 0
    assert (
        empty.parsed.levels["peptidoform_ion"]
        .varm["fasta_inference"]["inferred_protein_assignment"]
        .null_count()
        == 8
    )
    write_parsed_levels(empty.parsed, tmp_path / "empty.h5mu")
    assert read_parsed_levels(tmp_path / "empty.h5mu").levels.keys() == source.levels.keys()


def test_indistinguishable_and_order_independent() -> None:
    from apb_fasta.api import infer_proteins

    proteins = _proteins().head(2)
    for frame in (proteins, proteins.reverse()):
        verified = FastaAnnotator(frame).verify_peptides(_parsed())
        result = infer_proteins(verified.parsed)
        val = result.parsed.levels["peptide"].varm["fasta_inference"]
        assert val["inferred_protein_assignment"][0] == "sp|P1|ONE;sp|P2|TWO"
        assert val["inferred_group_peptide_count"][0] == 1
        assert result.parsed.levels["protein"].var.frame.equals(
            _parsed().levels["protein"].var.frame
        )


def test_combined_inference_keeps_aligned_annotations_in_h5ad(tmp_path: Path) -> None:
    source = tmp_path / "source.h5ad"
    target = tmp_path / "result.h5ad"
    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(">sp|P1|ONE Protein one OS=Human OX=9606 PE=1 SV=1\nMPEPTIDEK\n")
    write_parsed_levels(
        ParsedLevels(levels={"peptide": _parsed().levels["peptide"]}, uns={}), source
    )
    args = ["run", str(source), str(fasta), "--infer-proteins", "--output", str(target)]
    assert app(args, result_action="return_value") == 0
    restored = read_parsed_levels(target)
    peptide = restored.levels["peptide"]
    assert set(peptide.varm) == {"fasta", "fasta_validation", "fasta_inference"}
    assert peptide.varm["fasta_inference"]["inferred_protein_assignment"][0] == "sp|P1|ONE"
    assert not restored.annotation_tables and not restored.feature_relations
    assert "feature_relations" not in str(peptide.metadata["fasta"])
