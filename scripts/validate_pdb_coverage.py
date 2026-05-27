#!/usr/bin/env python3
"""Validate predicted/downloaded PDB files and write protein3d_index.csv."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, Iterable, List

import pandas as pd


def resolve_path(path_text: str, project_root: Path) -> Path:
    path = Path(path_text)
    return path if path.is_absolute() else project_root / path


def parse_ca_records(pdb_path: Path) -> Dict[str, float]:
    residues = set()
    plddts: List[float] = []
    for line in pdb_path.read_text(errors="ignore").splitlines():
        if not line.startswith("ATOM"):
            continue
        atom_name = line[12:16].strip()
        if atom_name != "CA":
            continue
        chain_id = line[21].strip()
        residue_number = line[22:26].strip()
        insertion_code = line[26].strip()
        residues.add((chain_id, residue_number, insertion_code))
        try:
            plddts.append(float(line[60:66]))
        except ValueError:
            pass

    mean_plddt = sum(plddts) / len(plddts) if plddts else 0.0
    return {"num_ca": float(len(residues)), "mean_plddt": mean_plddt}


def parse_paths(value: object) -> List[str]:
    if pd.isna(value):
        return []
    return [item for item in str(value).split(";") if item]


def validate_row(row: pd.Series, project_root: Path, min_coverage: float) -> Dict[str, object]:
    sequence = str(row["sequence"])
    paths = parse_paths(row["pdb_path"])
    if not paths:
        return {"num_ca": 0, "coverage": 0.0, "mean_plddt": 0.0, "structure_status": "missing_pdb"}

    total_ca = 0.0
    weighted_plddt = 0.0
    missing_paths: List[str] = []
    for path_text in paths:
        path = resolve_path(path_text, project_root)
        if not path.exists() or path.stat().st_size == 0:
            missing_paths.append(path_text)
            continue
        stats = parse_ca_records(path)
        total_ca += stats["num_ca"]
        weighted_plddt += stats["mean_plddt"] * stats["num_ca"]

    if missing_paths:
        return {"num_ca": int(total_ca), "coverage": 0.0, "mean_plddt": 0.0, "structure_status": "missing_pdb"}

    length = len(sequence)
    coverage = total_ca / length if length else 0.0
    mean_plddt = weighted_plddt / total_ca if total_ca else 0.0
    if total_ca == 0:
        status = "invalid_pdb"
    elif coverage < min_coverage:
        status = "low_coverage"
    else:
        status = "structure_ok"

    return {
        "num_ca": int(total_ca),
        "coverage": round(coverage, 6),
        "mean_plddt": round(mean_plddt, 6),
        "structure_status": status,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project_root", type=Path, default=Path("."))
    parser.add_argument("--master_csv", type=Path, default=Path("data/protein3d/protein_master.csv"))
    parser.add_argument("--output", type=Path, default=Path("data/protein3d/protein3d_index.csv"))
    parser.add_argument("--min_coverage", type=float, default=0.8)
    args = parser.parse_args()

    project_root = args.project_root.resolve()
    master_csv = args.master_csv if args.master_csv.is_absolute() else project_root / args.master_csv
    output = args.output if args.output.is_absolute() else project_root / args.output
    output.parent.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(master_csv).fillna("")
    stats = [validate_row(row, project_root, args.min_coverage) for _, row in df.iterrows()]
    out = pd.concat([df, pd.DataFrame(stats)], axis=1)
    out.to_csv(output, index=False)

    print(f"wrote {len(out)} rows to {output}")
    print(out["structure_status"].value_counts().to_string())


if __name__ == "__main__":
    main()
