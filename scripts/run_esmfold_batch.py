#!/usr/bin/env python3
"""Run ESMFold for sequence-backed proteins and update protein_master.csv."""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import List

import pandas as pd
import torch


SAFE_NAME = re.compile(r"[^A-Za-z0-9_.-]+")


def safe_name(value: str) -> str:
    return SAFE_NAME.sub("_", value)


def relative_to_root(path: Path, project_root: Path) -> str:
    try:
        return str(path.relative_to(project_root))
    except ValueError:
        return str(path)


def load_model(device: str, chunk_size: int | None):
    import esm  # Imported here so non-ESMFold scripts do not need fair-esm.

    model = esm.pretrained.esmfold_v1()
    model = model.eval()
    if chunk_size:
        model.set_chunk_size(chunk_size)
    return model.to(device)


def candidate_indices(df: pd.DataFrame, include_afdb_failed: bool) -> List[int]:
    mask = df["structure_source"].eq("esmfold") & df["pdb_path"].eq("")
    if include_afdb_failed:
        mask = mask | df["status"].eq("afdb_failed")
    return list(df[mask].index)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project_root", type=Path, default=Path("."))
    parser.add_argument("--master_csv", type=Path, default=Path("data/protein3d/protein_master.csv"))
    parser.add_argument("--out_dir", type=Path, default=Path("data/protein3d/pdb/esmfold"))
    parser.add_argument("--device", default="cuda", choices=["cuda", "cpu"])
    parser.add_argument("--chunk_size", type=int, default=128)
    parser.add_argument("--limit", type=int, default=0, help="Optional smoke-test limit. 0 means all.")
    parser.add_argument("--include_afdb_failed", action="store_true")
    args = parser.parse_args()

    if args.device == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA requested but torch.cuda.is_available() is False")

    project_root = args.project_root.resolve()
    master_csv = args.master_csv if args.master_csv.is_absolute() else project_root / args.master_csv
    out_dir = args.out_dir if args.out_dir.is_absolute() else project_root / args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(master_csv).fillna("")
    indices = candidate_indices(df, include_afdb_failed=args.include_afdb_failed)
    if args.limit:
        indices = indices[: args.limit]

    model = load_model(args.device, args.chunk_size)
    ok = 0
    failed = 0
    for row_index in indices:
        protein_id = safe_name(str(df.at[row_index, "protein_id"]))
        sequence = str(df.at[row_index, "sequence"])
        output = out_dir / f"{protein_id}.pdb"
        try:
            if not output.exists() or output.stat().st_size == 0:
                with torch.no_grad():
                    pdb = model.infer_pdb(sequence)
                output.write_text(pdb)
            df.at[row_index, "pdb_path"] = relative_to_root(output, project_root)
            df.at[row_index, "structure_source"] = (
                "esmfold_fallback" if df.at[row_index, "status"] == "afdb_failed" else "esmfold"
            )
            df.at[row_index, "status"] = "predicted"
            df.at[row_index, "error_message"] = ""
            ok += 1
        except RuntimeError as exc:
            df.at[row_index, "status"] = "esmfold_failed"
            df.at[row_index, "error_message"] = str(exc)
            failed += 1
        finally:
            if args.device == "cuda":
                torch.cuda.empty_cache()

    df.to_csv(master_csv, index=False)
    print(f"ESMFold predicted={ok} failed={failed} master={master_csv}")


if __name__ == "__main__":
    main()
