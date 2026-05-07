#!/usr/bin/env python3
"""
Generate miRNA feature matrices for WEKA-compatible analysis.

This script takes an input miRNA label file and generates sequence-based,
miRDB target-gene, motif, and optional KEGG pathway features.

Input file format:
    A CSV or Excel file with at least these columns:
        miRNA, Group

Example:
    miRNA,Group
    hsa-miR-342-3p,Significant
    hsa-miR-6780a-3p,Random

External files required:
    - mature.fa from miRBase v22.1
    - miRDB v6.0 prediction result text file

Example command:
    python scripts/generate_mirna_features.py \
        --input data/raw/AD_training_mirnas.csv \
        --mature-fasta data/external/mature.fa \
        --mirdb-predictions data/external/miRDB_v6.0_prediction_result.txt \
        --output data/processed/AD_training_set.xlsx
        --include kegg

Notes:
    - The main output is an Excel .xlsx file.
    - A matching .csv file is also saved because WEKA commonly imports CSV files.
    - KEGG/Enrichr features require internet access.
"""

from __future__ import annotations

import argparse
import time
from itertools import product
from pathlib import Path
from typing import Dict, Iterable, List, Optional

import pandas as pd
import requests
from mygene import MyGeneInfo


TARGET_SCORE_THRESHOLD = 96
MOTIF_LENGTHS = [2, 3, 4]
BASES = ["A", "C", "G", "U"]


def read_mirna_input(input_path: Path) -> pd.DataFrame:
    """Read miRNA labels from CSV or Excel."""
    if input_path.suffix.lower() in [".xlsx", ".xls"]:
        df = pd.read_excel(input_path)
    else:
        df = pd.read_csv(input_path)

    required = {"miRNA", "Group"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Input file is missing required columns: {sorted(missing)}")

    df = df[["miRNA", "Group"]].dropna()
    df["miRNA"] = df["miRNA"].astype(str).str.strip()
    df["Group"] = df["Group"].astype(str).str.strip()
    return df


def load_mature_sequences(filepath: Path) -> Dict[str, str]:
    """Load mature miRNA sequences from a miRBase mature.fa file."""
    mirna_dict: Dict[str, str] = {}

    with open(filepath, "r", encoding="utf-8") as f:
        current_name: Optional[str] = None
        seq_parts: List[str] = []

        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if current_name is not None:
                    mirna_dict[current_name] = "".join(seq_parts).upper()

                current_name = line[1:].split()[0]
                seq_parts = []
            else:
                seq_parts.append(line)

        if current_name is not None:
            mirna_dict[current_name] = "".join(seq_parts).upper()

    return mirna_dict


def map_refseq_to_symbol(refseq_list: Iterable[str]) -> Dict[str, str]:
    """Map RefSeq IDs to human gene symbols using mygene.info."""
    mg = MyGeneInfo()
    results = mg.querymany(
        list(refseq_list),
        scopes="refseq",
        fields="symbol",
        species="human",
        as_dataframe=False,
        verbose=False,
    )

    mapping: Dict[str, str] = {}
    for result in results:
        query = result.get("query")
        symbol = result.get("symbol")
        if query and symbol:
            mapping[query] = symbol

    return mapping


def load_mirdb_targets(
    mirdb_file: Path,
    mirnas: List[str],
    score_threshold: int = TARGET_SCORE_THRESHOLD,
) -> Dict[str, List[str]]:
    """Load miRDB predictions, filter by miRNA list and score, and map targets to gene symbols."""
    df_mirdb = pd.read_csv(
        mirdb_file,
        sep="\t",
        header=None,
        names=["miRNA", "Target_RefSeq", "Target_Score"],
    )

    df_filtered = df_mirdb[
        (df_mirdb["miRNA"].isin(mirnas))
        & (df_mirdb["Target_Score"] >= score_threshold)
    ].copy()

    unique_refseq = df_filtered["Target_RefSeq"].dropna().unique().tolist()
    refseq_to_symbol = map_refseq_to_symbol(unique_refseq)

    df_filtered["Gene_Symbol"] = df_filtered["Target_RefSeq"].map(refseq_to_symbol)
    df_filtered = df_filtered.dropna(subset=["Gene_Symbol"])

    mirna_targets = {
        mir: df_filtered.loc[df_filtered["miRNA"] == mir, "Gene_Symbol"].dropna().unique().tolist()
        for mir in mirnas
    }

    return mirna_targets


def base_composition_features(seq: str) -> Dict[str, float]:
    """Calculate basic sequence composition features."""
    seq = seq.upper().replace("T", "U")

    na = seq.count("A")
    nc = seq.count("C")
    ng = seq.count("G")
    nu = seq.count("U")
    n = len(seq)

    if n == 0:
        raise ValueError("Empty sequence")

    return {
        "N": n,
        "freq_A": na / n,
        "freq_C": nc / n,
        "freq_G": ng / n,
        "freq_U": nu / n,
        "mean_mass": (135.1 * na + 111.1 * nc + 151.1 * ng + 112.1 * nu) / n,
        "hydrogen_bonds": 2 * (na + nu) + 3 * (nc + ng),
    }


def motif_presence(seq: str, length: int) -> set[str]:
    """Return all motifs of a given length present in a sequence."""
    seq = seq.upper().replace("T", "U")
    return {seq[i : i + length] for i in range(len(seq) - length + 1)}


def generate_all_motifs(length: int) -> List[str]:
    """Generate all possible RNA motifs of a given length."""
    return ["".join(p) for p in product(BASES, repeat=length)]


def run_enrichr_kegg(
    mirna_targets: Dict[str, List[str]],
    pvalue_threshold: float = 0.05,
    sleep_seconds: float = 1.0,
) -> Dict[str, List[str]]:
    """Run Enrichr KEGG enrichment for each miRNA target list."""
    enrichr_url = "https://maayanlab.cloud/Enrichr"
    kegg_results: Dict[str, List[str]] = {}

    for mir, genes in mirna_targets.items():
        if not genes:
            kegg_results[mir] = []
            continue

        try:
            payload = {"list": (None, "\n".join(genes))}
            add_resp = requests.post(f"{enrichr_url}/addList", files=payload, timeout=30)
            add_resp.raise_for_status()
            user_list_id = add_resp.json()["userListId"]

            enrich_resp = requests.get(
                f"{enrichr_url}/enrich",
                params={
                    "userListId": user_list_id,
                    "backgroundType": "KEGG_2021_Human",
                },
                timeout=30,
            )
            enrich_resp.raise_for_status()

            results = enrich_resp.json().get("KEGG_2021_Human", [])
            significant_terms = [row[1] for row in results if row[2] < pvalue_threshold]
            kegg_results[mir] = significant_terms

            time.sleep(sleep_seconds)

        except Exception as exc:
            print(f"Warning: KEGG enrichment failed for {mir}: {exc}")
            kegg_results[mir] = []

    return kegg_results


def build_feature_matrix(
    mirna_df: pd.DataFrame,
    mature_sequences: Dict[str, str],
    mirna_targets: Dict[str, List[str]],
    include_kegg: bool,
) -> pd.DataFrame:
    """Build the full feature matrix."""
    mirnas = mirna_df["miRNA"].tolist()
    labels = dict(zip(mirna_df["miRNA"], mirna_df["Group"]))

    all_genes = sorted({gene for targets in mirna_targets.values() for gene in targets})
    all_motifs = {length: generate_all_motifs(length) for length in MOTIF_LENGTHS}

    kegg_results: Dict[str, List[str]] = {}
    unique_kegg_terms: List[str] = []

    if include_kegg:
        kegg_results = run_enrichr_kegg(mirna_targets)
        unique_kegg_terms = sorted({term for terms in kegg_results.values() for term in terms})

    rows = []

    for mir in mirnas:
        seq = mature_sequences.get(mir)

        if not seq:
            print(f"Warning: sequence not found for {mir}; skipping.")
            continue

        base_feats = base_composition_features(seq)
        row = {
            "miRNA": mir,
            "Group": labels[mir],
            **base_feats,
        }

        # Predicted target-gene binary features
        target_set = set(mirna_targets.get(mir, []))
        for gene in all_genes:
            row[gene] = 1 if gene in target_set else 0

        # Motif binary features
        for length in MOTIF_LENGTHS:
            present = motif_presence(seq, length)
            for motif in all_motifs[length]:
                row[f"motif_{length}mer_{motif}"] = 1 if motif in present else 0

        # KEGG binary features
        if include_kegg:
            term_set = set(kegg_results.get(mir, []))
            for term in unique_kegg_terms:
                row[f"KEGG_{term}"] = 1 if term in term_set else 0

        rows.append(row)

    df = pd.DataFrame(rows)

    # Move Group to last column for WEKA-style import.
    group_col = df.pop("Group")
    df["Group"] = group_col

    return df


def save_outputs(df: pd.DataFrame, output_path: Path) -> None:
    """Save feature matrix as Excel and CSV."""
    output_path.parent.mkdir(parents=True, exist_ok=True)

    if output_path.suffix.lower() != ".xlsx":
        output_path = output_path.with_suffix(".xlsx")

    csv_path = output_path.with_suffix(".csv")

    df.to_excel(output_path, index=False)
    df.to_csv(csv_path, index=False)

    print(f"Saved Excel file: {output_path}")
    print(f"Saved CSV file:   {csv_path}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Generate miRNA feature matrices.")
    parser.add_argument("--input", required=True, type=Path, help="CSV/XLSX with columns: miRNA, Group")
    parser.add_argument("--mature-fasta", required=True, type=Path, help="Path to miRBase mature.fa")
    parser.add_argument("--mirdb-predictions", required=True, type=Path, help="Path to miRDB prediction result txt")
    parser.add_argument("--output", required=True, type=Path, help="Output Excel file path, e.g. data/processed/AD_training_set.xlsx")
    parser.add_argument("--include-kegg", action="store_true", help="Add KEGG pathway features using Enrichr")
    parser.add_argument("--target-score-threshold", type=int, default=TARGET_SCORE_THRESHOLD, help="miRDB target score cutoff")
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    mirna_df = read_mirna_input(args.input)
    mirnas = mirna_df["miRNA"].tolist()

    mature_sequences = load_mature_sequences(args.mature_fasta)
    mirna_targets = load_mirdb_targets(
        args.mirdb_predictions,
        mirnas,
        score_threshold=args.target_score_threshold,
    )

    feature_matrix = build_feature_matrix(
        mirna_df=mirna_df,
        mature_sequences=mature_sequences,
        mirna_targets=mirna_targets,
        include_kegg=args.include_kegg,
    )

    save_outputs(feature_matrix, args.output)


if __name__ == "__main__":
    main()
