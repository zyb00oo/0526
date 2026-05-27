#!/usr/bin/env python3
"""Build a unique protein index for AlphaFold DB and ESMFold structure jobs."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
from typing import Dict, Iterable, List

import pandas as pd


DATASETS = {
    "ph": {
        "path": "dataset/ph_largeset_data_clustered_0.4_5fold.csv",
        "requires_uniprot": True,
    },
    "topt": {
        "path": "dataset/topt_data_clustered_0.4_5fold.csv",
        "requires_uniprot": True,
    },
    "kcat_km": {
        "path": "dataset/kcat-km_processed_0.4_data_10fold.csv",
        "requires_uniprot": False,
    },
}


def sequence_sha1(sequence: str) -> str:
    return hashlib.sha1(sequence.encode("utf-8")).hexdigest()


def clean_sequence(value: object) -> str:
    return "".join(str(value).split()).upper()


def clean_uniprot(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()


def merge_records(records: Iterable[Dict[str, object]]) -> List[Dict[str, object]]:
    merged: Dict[str, Dict[str, object]] = {}
    for record in records:
        key = str(record["protein_key"])
        if key not in merged:
            merged[key] = record.copy()
            continue

        old = merged[key]
        datasets = sorted(set(str(old["source_dataset"]).split(";")) | {str(record["source_dataset"])})
        old["source_dataset"] = ";".join(datasets)
        old["task_row_count"] = int(old["task_row_count"]) + int(record["task_row_count"])

        if old["sequence"] != record["sequence"]:
            old["status"] = "sequence_conflict"
            old["error_message"] = "same protein key has multiple sequences"

    return list(merged.values())


def build_master(project_root: Path) -> pd.DataFrame:
    records: List[Dict[str, object]] = []
    for dataset_name, spec in DATASETS.items():
        csv_path = project_root / str(spec["path"])
        df = pd.read_csv(csv_path)
        if "Sequence" not in df.columns:
            raise ValueError(f"{csv_path} 缺失 Sequence 列")

        has_uniprot = "UniProtID" in df.columns
        grouped = df.groupby("Sequence", dropna=True).size().reset_index(name="task_row_count")

        for _, row in grouped.iterrows():
            sequence = clean_sequence(row["Sequence"])
            if not sequence:
                continue

            sequence_hash = sequence_sha1(sequence)
            uniprot_id = ""
            if has_uniprot:
                ids = df.loc[df["Sequence"] == row["Sequence"], "UniProtID"].map(clean_uniprot)
                ids = sorted({item for item in ids if item})
                uniprot_id = ids[0] if ids else ""

            use_afdb = bool(spec["requires_uniprot"]) and bool(uniprot_id)
            protein_id = uniprot_id if use_afdb else sequence_hash
            protein_key = f"uniprot:{uniprot_id}" if use_afdb else f"seq:{sequence_hash}"

            records.append(
                {
                    "protein_id": protein_id,
                    "protein_key": protein_key,
                    "source_dataset": dataset_name,
                    "uniprot_id": uniprot_id,
                    "sequence": sequence,
                    "sequence_sha1": sequence_hash,
                    "structure_source": "alphafold_db" if use_afdb else "esmfold",
                    "pdb_path": "",
                    "status": "pending",
                    "error_message": "",
                    "task_row_count": int(row["task_row_count"]),
                }
            )

    master = pd.DataFrame(merge_records(records))
    master = master.sort_values(["structure_source", "protein_id"]).reset_index(drop=True)
    return master


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project_root", type=Path, default=Path("."))
    parser.add_argument("--output", type=Path, default=Path("data/protein3d/protein_master.csv"))
    args = parser.parse_args()

    project_root = args.project_root.resolve()
    output = args.output if args.output.is_absolute() else project_root / args.output
    output.parent.mkdir(parents=True, exist_ok=True)

    master = build_master(project_root)
    master.to_csv(output, index=False)
    print(f"wrote {len(master)} unique proteins to {output}")
    print(master["structure_source"].value_counts().to_string())


if __name__ == "__main__":
    main()
