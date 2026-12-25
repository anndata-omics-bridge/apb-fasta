"""One greedy fit per dataset, projected by stripped peptide onto all feature axes."""

from dataclasses import dataclass

import polars as pl
from prozor.api import greedy_parsimony

GROUP = "inferred_protein_assignment"
STATUS = "inference_status"
_GROUP_SCHEMA = {
    GROUP: pl.String,
    "inferred_winning_proteins": pl.String,
    "inferred_subsumed_proteins": pl.String,
    "inferred_group_peptide_count": pl.Int64,
    "inferred_group_protein_count": pl.Int64,
}


@dataclass(frozen=True, slots=True)
class Inference:
    """Canonical groups and a unique peptide-to-group lookup."""

    groups: pl.DataFrame
    assignments: pl.DataFrame
    counts: dict[str, int]


def evidence(features: pl.DataFrame, verification: pl.DataFrame) -> pl.DataFrame:
    """Use exactly the sequences and matches of peptide verification."""
    marked = features.select(
        peptide=pl.col("ProForma_peptide").cast(pl.String).str.strip_chars().str.to_uppercase(),
        decoy=pl.col("apb_Decoy").fill_null(False),
        contaminant=pl.col("apb_Contaminant").fill_null(False)
        if "apb_Contaminant" in features
        else pl.lit(False),
    ).hstack(
        verification.select(
            matched="peptide_in_fasta",
            ids=pl.col("fasta_matching_protein_ids").cast(pl.String).fill_null(""),
            fasta_contaminant="fasta_matches_contaminant",
        )
    )
    if marked.filter(pl.col("matched") & pl.col("ids").str.contains(r"(^|;)(;|$)")).height:
        raise ValueError("Matched peptide without FASTA protein IDs")
    return marked.select(
        "peptide",
        "ids",
        pl.when(pl.col("decoy"))
        .then(pl.lit("decoy"))
        .when(pl.col("contaminant") | pl.col("fasta_contaminant"))
        .then(pl.lit("contaminant"))
        .when(pl.col("peptide").fill_null("") == "")
        .then(pl.lit("absent_evidence"))
        .when(~pl.col("matched"))
        .then(pl.lit("unmatched"))
        .otherwise(None)
        .alias(STATUS),
    )


def fit(frame: pl.DataFrame) -> Inference:
    """Collapse repeated sites, ions and charge states before greedy parsimony."""
    edges = (
        frame.filter(pl.col(STATUS).is_null())
        .select("peptide", protein=pl.col("ids").str.split(";"))
        .explode("protein", empty_as_null=True)
        .unique()
    )
    groups = greedy_parsimony(edges.iter_rows(), subsume=True)
    records: list[tuple[str, str, str, int, int]] = []
    links: list[tuple[str, int]] = []
    for index, group in enumerate(groups):
        winners = ";".join(sorted(group.winning_proteins))
        records.append(
            (
                winners,
                winners,
                ";".join(sorted(group.subsumed_proteins)),
                group.n_peptides,
                group.n_proteins,
            )
        )
        links.extend((peptide, index) for peptide in group.peptides)
    table = pl.DataFrame(records, schema=_GROUP_SCHEMA, orient="row")
    lookup = pl.DataFrame(links, schema={"peptide": pl.String, "column": pl.UInt32}, orient="row")
    eligible = edges["peptide"].n_unique()
    if lookup.height != eligible or lookup["peptide"].n_unique() != eligible:
        raise ValueError("Expected one inferred protein group per eligible peptide")
    return Inference(
        table,
        lookup,
        {
            "input_features": frame.height,
            "distinct_peptides": frame["peptide"].drop_nulls().n_unique(),
            "eligible_peptides": eligible,
            "edges": edges.height,
            "candidate_proteins": edges["protein"].n_unique(),
            "inferred_groups": len(groups),
            "winning_proteins": sum(len(g.winning_proteins) for g in groups),
            "subsumed_proteins": sum(len(g.subsumed_proteins) for g in groups),
            "assigned_peptides": lookup.height,
            "unassigned_eligible_peptides": eligible - lookup.height,
        },
    )


def project(frame: pl.DataFrame, fit: Inference) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Apply assignments in feature order without transferring them to excluded rows."""
    joined = (
        frame.with_row_index("row")
        .with_columns(peptide=pl.when(pl.col(STATUS).is_null()).then(pl.col("peptide")))
        .join(fit.assignments, on="peptide", how="left", maintain_order="left")
    )
    coords = joined.drop_nulls("column").select("row", "column")
    aligned = joined.join(
        fit.groups.with_row_index("column"), on="column", how="left", maintain_order="left"
    ).select(
        *_GROUP_SCHEMA,
        pl.col(STATUS).fill_null(
            pl.when(pl.col("column").is_not_null())
            .then(pl.lit("assigned"))
            .otherwise(pl.lit("absent_evidence"))
        ),
    )
    return aligned, coords
