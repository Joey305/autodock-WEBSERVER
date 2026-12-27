#!/usr/bin/env python3
"""Consolidate compact Vina score exports into an ensemble redocking manifest.

The compact Vina workflow writes one CSV row per pose.  This utility streams
those files, retaining only the best observed score for each base ligand in
each receptor frame.  It includes both original and retry result directories;
duplicate ligand/frame records are deliberately reduced to their best score.

Outputs:
* frame_best_scores.csv       one score per ligand and frame
* ensemble_ligand_ranking.csv one row per ligand across all frames
* top500_redock_manifest.csv  the reproducible all-four-frame candidate set
* top500_ligand_ids.txt       one Ligand ID per line for batch redocking
* consolidation_manifest.json run provenance and accounting
"""
import argparse
import csv
import json
import re
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path


FRAME_RE = re.compile(r"IE1_(Site[BC]_frame\d+)")
STATE_SUFFIX_RE = re.compile(r"_p\d+_t\d+_c\d+$", re.IGNORECASE)


def args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-root", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--top", type=int, default=500)
    parser.add_argument(
        "--require-all-frames",
        action="store_true",
        help="Rank only ligands with successful results in every discovered frame.",
    )
    return parser.parse_args()


def source_files(root):
    for path in sorted(root.glob("*/compact_results.csv")):
        frame = FRAME_RE.search(path.parent.name)
        if frame:
            yield frame.group(1), path


def float_or_none(value):
    try:
        return float(value) if value not in (None, "") else None
    except ValueError:
        return None


def parent_identity(row):
    """Return the original/base compound ID and metadata from a compact row."""
    metadata = {}
    raw_metadata = row.get("LigandMetadataJSON") or ""
    if raw_metadata:
        try:
            metadata = json.loads(raw_metadata)
        except (TypeError, ValueError):
            metadata = {}
    variant = (row.get("LigandVariant") or row.get("Ligand") or "").strip()
    parent = (metadata.get("Ligand") or metadata.get("LigandBase") or "").strip()
    if not parent:
        parent = STATE_SUFFIX_RE.sub("", variant)
    return parent, variant, metadata


def main() -> None:
    ns = args()
    input_files = list(source_files(ns.results_root))
    if not input_files:
        raise SystemExit(f"No compact_results.csv files found below {ns.results_root}")

    # (frame, base ligand) -> its best successful docking record.
    best = {}
    frames = sorted({frame for frame, _ in input_files})
    source_row_counts = defaultdict(int)
    accepted_rows = 0

    for frame, csv_path in input_files:
        print(f"Reading {csv_path}", flush=True)
        with csv_path.open(newline="", encoding="utf-8", errors="replace") as handle:
            for row in csv.DictReader(handle):
                source_row_counts[str(csv_path)] += 1
                if (row.get("Status") or "").lower() != "success":
                    continue
                ligand, variant, metadata = parent_identity(row)
                affinity = float_or_none(row.get("Binding_Affinity"))
                if not ligand or affinity is None:
                    continue
                accepted_rows += 1
                key = (frame, ligand)
                old = best.get(key)
                if old is None or affinity < float(old["BestAffinity"]):
                    best[key] = {
                        "Frame": frame,
                        "Ligand": ligand,
                        "BestAffinity": affinity,
                        "LigandVariant": variant,
                        "Pose": (row.get("Pose") or "").strip(),
                        "PDB_ID": (row.get("PDB_ID") or "").strip(),
                        "ResolvedReceptor": (row.get("ResolvedReceptor") or "").strip(),
                        "CanonicalSMILES": (metadata.get("CanonicalSMILES") or metadata.get("IsomericSMILES") or "").strip(),
                        "SourceLigandID": (metadata.get("SourceLigandID") or ligand).strip(),
                        "SourceCSV": str(csv_path),
                    }

    ns.outdir.mkdir(parents=True, exist_ok=True)
    frame_path = ns.outdir / "frame_best_scores.csv"
    fieldnames = ["Frame", "Ligand", "BestAffinity", "LigandVariant", "Pose", "PDB_ID", "ResolvedReceptor", "CanonicalSMILES", "SourceLigandID", "SourceCSV"]
    with frame_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for record in sorted(best.values(), key=lambda r: (str(r["Frame"]), float(r["BestAffinity"]), str(r["Ligand"]))):
            writer.writerow(record)

    by_ligand = defaultdict(dict)
    for (frame, ligand), record in best.items():
        by_ligand[ligand][frame] = record

    ranking_rows = []
    for ligand, per_frame in by_ligand.items():
        scores = [float(record["BestAffinity"]) for record in per_frame.values()]
        if ns.require_all_frames and len(per_frame) != len(frames):
            continue
        row = {
            "Ligand": ligand,
            "FrameCoverage": len(per_frame),
            "MeanBestAffinity": sum(scores) / len(scores),
            "WorstFrameBestAffinity": max(scores),
            "OverallBestAffinity": min(scores),
        }
        for frame in frames:
            record = per_frame.get(frame)
            row[f"{frame}_BestAffinity"] = "" if record is None else record["BestAffinity"]
            row[f"{frame}_BestVariant"] = "" if record is None else record["LigandVariant"]
        ranking_rows.append(row)

    # Prioritize robust ensemble binders: complete coverage, then mean of the
    # best score in each frame, then the weakest frame, then the absolute best.
    ranking_rows.sort(key=lambda row: (-int(row["FrameCoverage"]), float(row["MeanBestAffinity"]), float(row["WorstFrameBestAffinity"]), float(row["OverallBestAffinity"]), str(row["Ligand"])))
    ranking_fields = ["Rank", "Ligand", "FrameCoverage", "MeanBestAffinity", "WorstFrameBestAffinity", "OverallBestAffinity"]
    for frame in frames:
        ranking_fields.extend([f"{frame}_BestAffinity", f"{frame}_BestVariant"])
    for index, row in enumerate(ranking_rows, start=1):
        row["Rank"] = index

    ranking_path = ns.outdir / "ensemble_ligand_ranking.csv"
    with ranking_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=ranking_fields)
        writer.writeheader()
        writer.writerows(ranking_rows)

    top_rows = ranking_rows[: max(0, ns.top)]
    top_path = ns.outdir / f"top{ns.top}_redock_manifest.csv"
    with top_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=ranking_fields)
        writer.writeheader()
        writer.writerows(top_rows)
    ids_path = ns.outdir / f"top{ns.top}_ligand_ids.txt"
    ids_path.write_text("\n".join(str(row["Ligand"]) for row in top_rows) + "\n", encoding="utf-8")

    # Build a frame-specific Top-100 list and its union.  A parent compound
    # appears once per frame at most, irrespective of its docked states.
    top_per_frame = []
    union = {}
    for frame in frames:
        frame_rows = [record for record in best.values() if record["Frame"] == frame]
        frame_rows.sort(key=lambda record: (float(record["BestAffinity"]), str(record["Ligand"])))
        for rank, record in enumerate(frame_rows[:100], start=1):
            entry = dict(record)
            entry["FrameRank"] = rank
            top_per_frame.append(entry)
            compound = union.setdefault(str(record["Ligand"]), {
                "Ligand": record["Ligand"],
                "CanonicalSMILES": record["CanonicalSMILES"],
                "SourceLigandID": record["SourceLigandID"],
                "SelectedFromFrames": [],
                "BestFrameRank": rank,
            })
            compound["SelectedFromFrames"].append(frame)
            compound["BestFrameRank"] = min(int(compound["BestFrameRank"]), rank)
            compound[frame + "_BestAffinity"] = record["BestAffinity"]
            compound[frame + "_BestVariant"] = record["LigandVariant"]

    top100_fields = ["Frame", "FrameRank", "Ligand", "BestAffinity", "LigandVariant", "CanonicalSMILES", "SourceLigandID", "Pose", "PDB_ID", "ResolvedReceptor", "SourceCSV"]
    with (ns.outdir / "top100_per_frame_redock_manifest.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=top100_fields)
        writer.writeheader()
        writer.writerows(top_per_frame)

    union_rows = list(union.values())
    for row in union_rows:
        row["SelectedFromFrames"] = ";".join(sorted(row["SelectedFromFrames"]))
    union_rows.sort(key=lambda row: (int(row["BestFrameRank"]), str(row["Ligand"])))
    union_fields = ["UnionRank", "Ligand", "CanonicalSMILES", "SourceLigandID", "SelectedFromFrames", "BestFrameRank"]
    for frame in frames:
        union_fields.extend([frame + "_BestAffinity", frame + "_BestVariant"])
    for rank, row in enumerate(union_rows, start=1):
        row["UnionRank"] = rank
    union_path = ns.outdir / "top400_union_redock_manifest.csv"
    with union_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=union_fields)
        writer.writeheader()
        writer.writerows(union_rows)
    (ns.outdir / "top400_union_ligand_ids.txt").write_text(
        "\n".join(str(row["Ligand"]) for row in union_rows) + "\n", encoding="utf-8"
    )

    metadata = {
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "results_root": str(ns.results_root.resolve()),
        "frames": frames,
        "input_csv_count": len(input_files),
        "input_pose_rows": sum(source_row_counts.values()),
        "successful_pose_rows": accepted_rows,
        "unique_ligand_frame_records": len(best),
        "unique_ligands_ranked": len(ranking_rows),
        "top_count": len(top_rows),
        "top100_per_frame_count": len(top_per_frame),
        "top100_union_compound_count": len(union_rows),
        "require_all_frames": ns.require_all_frames,
        "ranking": "coverage descending, mean frame-best affinity ascending, worst-frame-best affinity ascending, overall best affinity ascending",
        "source_files": {path: count for path, count in sorted(source_row_counts.items())},
    }
    (ns.outdir / "consolidation_manifest.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(metadata, indent=2), flush=True)


if __name__ == "__main__":
    main()
