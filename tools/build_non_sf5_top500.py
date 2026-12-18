#!/usr/bin/env python3
"""Build a redocking-ready Top 500 from existing results, excluding SF5.

The source SQLite database is the compact, reproducible aggregate behind the
previous LEDGF Top 500.  Input SDFs supply the authoritative molecular graph;
PDB/PDBQT coordinates are never used to decide whether a molecule contains
an SF5 group.
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import sqlite3
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterator


DEFAULT_BASE = Path("/Users/jxs794/Library/CloudStorage/Box-Box/PROTAC_Degrader_DB_Project_2025/PWWP")
REQUIRED_RECEPTORS = ("6s01", "HDGF_7hg9", "HDGF_9g94")


def normalized_id(value: str) -> str:
    """Match legacy score IDs that carry one or more trailing underscores."""
    return (value or "").strip().rstrip("_")


def parse_sdf_record(record: str) -> tuple[str, bool]:
    """Return SDF title and whether its molecular graph contains an SF5 group."""
    lines = record.splitlines()
    if len(lines) < 4:
        return "", False
    title = normalized_id(lines[0])
    try:
        atom_count = int(lines[3][0:3])
        bond_count = int(lines[3][3:6])
    except ValueError:
        return title, False
    atom_lines = lines[4:4 + atom_count]
    bond_lines = lines[4 + atom_count:4 + atom_count + bond_count]
    if len(atom_lines) != atom_count or len(bond_lines) != bond_count:
        return title, False
    atoms = [line[31:34].strip() for line in atom_lines]
    neighbors: dict[int, list[int]] = defaultdict(list)
    for line in bond_lines:
        try:
            left, right = int(line[0:3]) - 1, int(line[3:6]) - 1
        except ValueError:
            continue
        neighbors[left].append(right)
        neighbors[right].append(left)
    return title, any(
        atom == "S" and sum(atoms[n] == "F" for n in neighbors[index]) >= 5
        for index, atom in enumerate(atoms)
    )


def iter_sdf_records(path: Path) -> Iterator[str]:
    with path.open(encoding="utf-8", errors="replace") as handle:
        parts: list[str] = []
        for line in handle:
            if line.rstrip("\r\n") == "$$$$":
                yield "".join(parts)
                parts.clear()
            else:
                parts.append(line)
        if parts:
            yield "".join(parts)


def ranked_compounds(conn: sqlite3.Connection) -> list[dict[str, object]]:
    placeholders = ",".join("?" for _ in REQUIRED_RECEPTORS)
    query = f"""
        SELECT compound_id,
               COUNT(*) AS receptor_hit_count,
               SUM(n_poses) AS total_pose_count,
               MIN(best_affinity) AS global_best_affinity,
               MAX(best_affinity) AS global_worst_best_affinity,
               AVG(best_affinity) AS mean_of_receptor_bests,
               AVG(sum_affinity * 1.0 / n_poses) AS mean_of_receptor_means,
               MAX(best_affinity) - MIN(best_affinity) AS best_spread_across_receptors
        FROM compound_receptor
        WHERE receptor IN ({placeholders})
        GROUP BY compound_id
        HAVING COUNT(DISTINCT receptor) = ?
        ORDER BY mean_of_receptor_bests ASC, global_best_affinity ASC, compound_id ASC
    """
    rows = []
    for rank, row in enumerate(conn.execute(query, (*REQUIRED_RECEPTORS, len(REQUIRED_RECEPTORS))), start=1):
        rows.append({
            "compound_id": row[0], "receptor_hit_count": row[1], "total_pose_count": row[2],
            "global_best_affinity": row[3], "global_worst_best_affinity": row[4],
            "mean_of_receptor_bests": row[5], "mean_of_receptor_means": row[6],
            "best_spread_across_receptors": row[7], "global_complete_rank": rank,
        })
    return rows


def locate_ranked_sdfs(sdf_root: Path, target_ids: set[str]) -> dict[str, tuple[Path, str, bool]]:
    found: dict[str, tuple[Path, str, bool]] = {}
    sdf_paths = sorted(sdf_root.rglob("*.sdf"))
    for number, path in enumerate(sdf_paths, start=1):
        for record in iter_sdf_records(path):
            title, has_sf5 = parse_sdf_record(record)
            if title in target_ids and title not in found:
                found[title] = (path, record, has_sf5)
        print(f"Indexed {number}/{len(sdf_paths)} SDF files; matched {len(found):,}/{len(target_ids):,} ranked compounds", flush=True)
    return found


def write_csv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def build_output(source_db: Path, sdf_root: Path, output_root: Path, top_n: int) -> None:
    if output_root.exists():
        raise SystemExit(f"Refusing to overwrite existing output directory: {output_root}")
    conn = sqlite3.connect(source_db)
    ranking = ranked_compounds(conn)
    wanted = {normalized_id(row["compound_id"]) for row in ranking}
    matches = locate_ranked_sdfs(sdf_root, wanted)

    selected: list[dict[str, object]] = []
    audit: list[dict[str, object]] = []
    for row in ranking:
        key = normalized_id(str(row["compound_id"]))
        match = matches.get(key)
        status = "missing_source_sdf" if match is None else ("excluded_sf5" if match[2] else "selected")
        audit.append({
            "compound_id": row["compound_id"], "global_complete_rank": row["global_complete_rank"],
            "mean_of_receptor_bests": row["mean_of_receptor_bests"], "status": status,
            "source_sdf": str(match[0]) if match else "", "contains_sf5": match[2] if match else "",
        })
        if match is not None and not match[2] and len(selected) < top_n:
            selected.append({**row, "contains_sf5": False, "source_sdf": str(match[0]), "non_sf5_rank": len(selected) + 1, "_record": match[1]})
        if len(selected) == top_n:
            break
    if len(selected) != top_n:
        raise SystemExit(f"Only found {len(selected)} non-SF5 compounds with source SDF records; need {top_n}.")

    tables = output_root / "Tables"
    matrices = output_root / "Matrices"
    redocking = output_root / "Redocking_Input"
    for path in (tables, matrices, redocking):
        path.mkdir(parents=True, exist_ok=False)

    public_fields = [
        "non_sf5_rank", "compound_id", "receptor_hit_count", "total_pose_count", "global_best_affinity",
        "global_worst_best_affinity", "mean_of_receptor_bests", "mean_of_receptor_means",
        "best_spread_across_receptors", "global_complete_rank", "contains_sf5", "source_sdf",
    ]
    write_csv(tables / "TOP500_NON_SF5_COMPLETE_COVERAGE_COMPOUNDS.csv", selected, public_fields)
    write_csv(tables / "SF5_FILTER_AUDIT_UNTIL_TOP500.csv", audit,
              ["compound_id", "global_complete_rank", "mean_of_receptor_bests", "status", "contains_sf5", "source_sdf"])

    with (redocking / "Top_500_DEC2026_non_SF5.sdf").open("w", encoding="utf-8") as handle:
        for row in selected:
            handle.write(str(row.pop("_record")).rstrip("\n") + "\n$$$$\n")

    selected_ids = [str(row["compound_id"]) for row in selected]
    per_receptor = list(conn.execute(
        f"SELECT compound_id, receptor, n_poses, sum_affinity, sumsq_affinity, best_affinity, worst_affinity "
        f"FROM compound_receptor WHERE compound_id IN ({','.join('?' for _ in selected_ids)})",
        selected_ids,
    ))
    with (tables / "compound_receptor_summary_selected.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["compound_id", "receptor", "n_poses", "sum_affinity", "sumsq_affinity", "best_affinity", "worst_affinity"])
        writer.writerows(per_receptor)
    by_id_receptor = {(row[0], row[1]): row for row in per_receptor}
    for metric, column in (("best_affinity", 5), ("mean_affinity", None), ("pose_count", 2)):
        with (matrices / f"TOP500_NON_SF5_{metric}_matrix.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["compound_id", *REQUIRED_RECEPTORS])
            for compound_id in selected_ids:
                values = []
                for receptor in REQUIRED_RECEPTORS:
                    row = by_id_receptor[(compound_id, receptor)]
                    values.append(row[3] / row[2] if metric == "mean_affinity" else row[column])
                writer.writerow([compound_id, *values])

    output_db = output_root / "compound_receptor_aggregate.sqlite"
    out_conn = sqlite3.connect(output_db)
    out_conn.execute("CREATE TABLE compound_receptor (compound_id TEXT, receptor TEXT, n_poses INTEGER, sum_affinity REAL, sumsq_affinity REAL, best_affinity REAL, worst_affinity REAL, PRIMARY KEY(compound_id, receptor))")
    out_conn.executemany("INSERT INTO compound_receptor VALUES (?, ?, ?, ?, ?, ?, ?)", per_receptor)
    out_conn.commit()
    out_conn.close()
    metadata = {
        "created_at_utc": datetime.now(timezone.utc).isoformat(), "selection": "complete coverage; ascending mean of receptor best affinities; SF5 excluded from SDF bond graph",
        "required_receptors": REQUIRED_RECEPTORS, "selected_compounds": len(selected), "source_aggregate": str(source_db), "sdf_root": str(sdf_root),
    }
    (output_root / "README.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Created {output_root}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-db", type=Path, default=DEFAULT_BASE / "VINA/LEDGF_RESULTS_TOP_COMPLETE/compound_receptor_aggregate.sqlite")
    parser.add_argument("--sdf-root", type=Path, default=DEFAULT_BASE / "Infinisee_results")
    parser.add_argument("--output", type=Path, default=DEFAULT_BASE / "Top_500_DEC2026")
    parser.add_argument("--top-n", type=int, default=500)
    args = parser.parse_args()
    if args.top_n < 1:
        raise SystemExit("--top-n must be positive")
    build_output(args.source_db, args.sdf_root, args.output, args.top_n)


if __name__ == "__main__":
    main()
