#!/usr/bin/env python3
"""Download AlphaFold DB PDB files for UniProt-backed proteins."""

from __future__ import annotations

import argparse
import json
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Dict, List

import pandas as pd


AFDB_API = "https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"


def fetch_json(url: str, timeout: int) -> object:
    request = urllib.request.Request(url, headers={"User-Agent": "enzyme-protein3d/1.0"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return json.loads(response.read().decode("utf-8"))


def download_file(url: str, output: Path, timeout: int) -> None:
    request = urllib.request.Request(url, headers={"User-Agent": "enzyme-protein3d/1.0"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        output.write_bytes(response.read())


def entry_name(entry: Dict[str, object], uniprot_id: str, index: int, total: int) -> str:
    entry_id = str(entry.get("entryId") or entry.get("modelIdentifier") or "").strip()
    if entry_id:
        return entry_id
    if total == 1:
        return uniprot_id
    return f"{uniprot_id}_fragment_{index + 1}"


def relative_to_root(path: Path, project_root: Path) -> str:
    try:
        return str(path.relative_to(project_root))
    except ValueError:
        return str(path)


def download_for_uniprot(uniprot_id: str, out_dir: Path, timeout: int) -> List[Path]:
    api_url = AFDB_API.format(uniprot_id=uniprot_id)
    payload = fetch_json(api_url, timeout=timeout)
    if not isinstance(payload, list) or not payload:
        raise RuntimeError("AlphaFold DB API returned no prediction")

    paths: List[Path] = []
    for index, entry in enumerate(payload):
        if not isinstance(entry, dict):
            continue
        pdb_url = entry.get("pdbUrl") or entry.get("pdb_url")
        if not pdb_url:
            raise RuntimeError("AlphaFold DB API response missing pdbUrl")

        name = entry_name(entry, uniprot_id, index, len(payload))
        output = out_dir / f"{name}.pdb"
        if not output.exists() or output.stat().st_size == 0:
            download_file(str(pdb_url), output, timeout=timeout)
        paths.append(output)

    if not paths:
        raise RuntimeError("AlphaFold DB API response had no downloadable PDB entries")
    return paths


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project_root", type=Path, default=Path("."))
    parser.add_argument("--master_csv", type=Path, default=Path("data/protein3d/protein_master.csv"))
    parser.add_argument("--out_dir", type=Path, default=Path("data/protein3d/pdb/alphafold_db"))
    parser.add_argument("--timeout", type=int, default=60)
    parser.add_argument("--sleep", type=float, default=0.2)
    parser.add_argument("--limit", type=int, default=0, help="Optional smoke-test limit. 0 means all.")
    args = parser.parse_args()

    project_root = args.project_root.resolve()
    master_csv = args.master_csv if args.master_csv.is_absolute() else project_root / args.master_csv
    out_dir = args.out_dir if args.out_dir.is_absolute() else project_root / args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(master_csv).fillna("")
    mask = (df["structure_source"] == "alphafold_db") & (df["uniprot_id"] != "")
    indices = list(df[mask].index)
    if args.limit:
        indices = indices[: args.limit]

    ok = 0
    failed = 0
    for row_index in indices:
        uniprot_id = str(df.at[row_index, "uniprot_id"]).strip()
        try:
            paths = download_for_uniprot(uniprot_id, out_dir=out_dir, timeout=args.timeout)
            df.at[row_index, "pdb_path"] = ";".join(relative_to_root(path, project_root) for path in paths)
            df.at[row_index, "status"] = "downloaded"
            df.at[row_index, "error_message"] = ""
            ok += 1
        except (RuntimeError, urllib.error.URLError, TimeoutError) as exc:
            df.at[row_index, "status"] = "afdb_failed"
            df.at[row_index, "error_message"] = str(exc)
            failed += 1
        time.sleep(args.sleep)

    df.to_csv(master_csv, index=False)
    print(f"AlphaFold DB downloaded={ok} failed={failed} master={master_csv}")


if __name__ == "__main__":
    main()
