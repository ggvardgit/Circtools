#!/usr/bin/env python3
"""circRNA data processing and hotspot analysis CLI.

This tool merges circRNA count records with annotation records by a shared line code
(ID) or by row order, computes a per-row circRNA count column, and optionally
aggregates gene-level statistics including hotspots and length metrics.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import defaultdict
from contextlib import ExitStack
from dataclasses import dataclass
from itertools import islice
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Tuple


@dataclass
class GeneAggregate:
    """Running aggregates for one gene."""

    total_circrna_count: float = 0.0
    circrna_events: int = 0
    length_sum: int = 0
    length_count: int = 0
    shortest_length: Optional[int] = None

    def update(self, circrna_count: float, length_value: Optional[int]) -> None:
        self.total_circrna_count += circrna_count
        self.circrna_events += 1
        if length_value is not None:
            self.length_sum += length_value
            self.length_count += 1
            if self.shortest_length is None or length_value < self.shortest_length:
                self.shortest_length = length_value

    @property
    def average_length(self) -> Optional[float]:
        if self.length_count == 0:
            return None
        return self.length_sum / self.length_count


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Merge circRNA counts with optional annotation and generate concise "
            "output tables."
        )
    )
    parser.add_argument("--counts-file", required=True, help="Path to circRNA counts table")
    parser.add_argument(
        "--annotation-file",
        default=None,
        help="Optional path to annotation table (must contain the ID and gene columns)",
    )
    parser.add_argument(
        "--id-column",
        default="circ_id",
        help="Shared ID column in the counts table used for matching",
    )
    parser.add_argument(
        "--annotation-id-column",
        default=None,
        help="ID column name in the annotation file (default: same as --id-column)",
    )
    parser.add_argument(
        "--annotation-match-mode",
        choices=["id", "row", "none"],
        default="id",
        help=(
            "Annotation merge mode: 'id' uses line-code lookup, 'row' uses same "
            "line number in both files, 'none' disables annotation merge."
        ),
    )
    parser.add_argument(
        "--gene-column",
        default="gene",
        help="Gene name column, resolved from annotation first then counts",
    )
    parser.add_argument(
        "--count-columns",
        default="",
        help="Comma-separated count columns. If omitted, numeric columns are inferred.",
    )
    parser.add_argument(
        "--delimiter",
        default=None,
        help="Counts delimiter. Auto-detects tab/comma if omitted.",
    )
    parser.add_argument(
        "--annotation-delimiter",
        default=None,
        help="Annotation delimiter. Auto-detects tab/comma if omitted.",
    )
    parser.add_argument(
        "--chunk-size",
        type=int,
        default=50000,
        help="Rows to process per round for memory management (default: 50000)",
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=20,
        help="Number of hotspot genes to keep in hotspots table (aggregation mode)",
    )
    parser.add_argument(
        "--skip-aggregation",
        action="store_true",
        help="Skip gene-level aggregation outputs (gene_summary/hotspots).",
    )
    parser.add_argument(
        "--circ-count-column",
        default="circrna_count",
        help="Name of output per-row circRNA count column",
    )
    parser.add_argument(
        "--length-column",
        default="length",
        help="Existing length column name. If absent, attempts start/end-based length.",
    )
    parser.add_argument("--start-column", default="start", help="Start coordinate column")
    parser.add_argument("--end-column", default="end", help="End coordinate column")
    parser.add_argument(
        "--resolved-length-column",
        default="resolved_length",
        help="Output column used when writing computed lengths",
    )
    parser.add_argument(
        "--annotation-prefix",
        default="ann_",
        help="Prefix for annotation columns that collide with counts columns",
    )
    parser.add_argument(
        "--unknown-gene-label",
        default="UNANNOTATED",
        help="Gene label to use when no gene name is available",
    )
    parser.add_argument(
        "--merged-output",
        default="merged_circrna.tsv",
        help="Path to merged per-row table",
    )
    parser.add_argument(
        "--gene-summary-output",
        default="gene_summary.tsv",
        help="Path to aggregated per-gene table",
    )
    parser.add_argument(
        "--hotspots-output",
        default="hotspots.tsv",
        help="Path to hotspot table (top-N genes)",
    )
    parser.add_argument(
        "--run-stats-output",
        default="run_stats.json",
        help="Path to JSON file with run-level statistics",
    )
    return parser.parse_args(argv)


def detect_delimiter(file_path: Path, explicit_delimiter: Optional[str]) -> str:
    if explicit_delimiter:
        return explicit_delimiter
    with file_path.open("r", encoding="utf-8", newline="") as handle:
        sample = handle.read(4096)
    if "\t" in sample:
        return "\t"
    if "," in sample:
        return ","
    return "\t"


def safe_float(value: str) -> float:
    text = str(value).strip()
    if not text:
        return 0.0
    try:
        return float(text)
    except ValueError:
        return 0.0


def safe_int(value: str) -> Optional[int]:
    text = str(value).strip()
    if not text:
        return None
    try:
        return int(float(text))
    except ValueError:
        return None


def is_numeric_or_empty(value: str) -> bool:
    text = str(value).strip()
    if not text:
        return True
    try:
        float(text)
        return True
    except ValueError:
        return False


def format_number(value: float) -> str:
    if value.is_integer():
        return str(int(value))
    return f"{value:.6f}".rstrip("0").rstrip(".")


def iter_chunks(reader: csv.DictReader, chunk_size: int) -> Iterator[List[Dict[str, str]]]:
    while True:
        chunk = list(islice(reader, chunk_size))
        if not chunk:
            return
        yield chunk


def parse_count_columns(value: str) -> List[str]:
    if not value.strip():
        return []
    return [column.strip() for column in value.split(",") if column.strip()]


def infer_count_columns(
    fieldnames: Sequence[str],
    sample_rows: Sequence[Dict[str, str]],
    id_column: str,
    gene_column: str,
    length_column: str,
    start_column: str,
    end_column: str,
) -> List[str]:
    non_count_markers = {
        id_column.lower(),
        gene_column.lower(),
        length_column.lower(),
        start_column.lower(),
        end_column.lower(),
        "chr",
        "chrom",
        "chromosome",
        "strand",
        "annotation",
    }
    inferred: List[str] = []
    for column in fieldnames:
        column_key = column.lower()
        if column_key in non_count_markers:
            continue
        if "id" in column_key and column_key != id_column.lower():
            continue
        if all(is_numeric_or_empty(row.get(column, "")) for row in sample_rows):
            inferred.append(column)
    return inferred


def compute_length(
    row: Dict[str, str],
    length_column: str,
    start_column: str,
    end_column: str,
) -> Optional[int]:
    raw_length = safe_int(row.get(length_column, ""))
    if raw_length is not None and raw_length >= 0:
        return raw_length
    start = safe_int(row.get(start_column, ""))
    end = safe_int(row.get(end_column, ""))
    if start is None or end is None:
        return None
    return abs(end - start) + 1


def build_annotation_output_map(
    annotation_columns: Sequence[str],
    base_columns: Sequence[str],
    gene_column: str,
    annotation_prefix: str,
) -> Dict[str, str]:
    existing = set(base_columns)
    output_map: Dict[str, str] = {}
    for column in annotation_columns:
        if column == gene_column:
            continue
        output_name = column
        if output_name in existing:
            output_name = f"{annotation_prefix}{column}" if annotation_prefix else column
        existing.add(output_name)
        output_map[column] = output_name
    return output_map


def load_annotation_map(
    annotation_file: Optional[Path],
    annotation_delimiter: Optional[str],
    annotation_id_column: str,
    gene_column: str,
) -> Tuple[Dict[str, Dict[str, str]], List[str], int]:
    if annotation_file is None:
        return {}, [], 0

    delimiter = detect_delimiter(annotation_file, annotation_delimiter)
    annotation_map: Dict[str, Dict[str, str]] = {}
    duplicate_ids = 0
    with annotation_file.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if not reader.fieldnames:
            raise ValueError(f"Annotation file has no header: {annotation_file}")
        if annotation_id_column not in reader.fieldnames:
            raise ValueError(
                f"Annotation ID column '{annotation_id_column}' not in annotation header "
                f"{reader.fieldnames}"
            )
        if gene_column not in reader.fieldnames:
            raise ValueError(
                f"Gene column '{gene_column}' not in annotation header {reader.fieldnames}"
            )
        annotation_columns = [name for name in reader.fieldnames if name != annotation_id_column]
        for row in reader:
            key = row.get(annotation_id_column, "").strip()
            if not key:
                continue
            payload = {column: row.get(column, "").strip() for column in annotation_columns}
            if key in annotation_map:
                duplicate_ids += 1
            annotation_map[key] = payload
    return annotation_map, annotation_columns, duplicate_ids


def build_gene_summary_rows(gene_stats: Dict[str, GeneAggregate]) -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    sorted_genes = sorted(
        gene_stats.items(),
        key=lambda item: (-item[1].total_circrna_count, item[0]),
    )
    for rank, (gene, stats) in enumerate(sorted_genes, start=1):
        rows.append(
            {
                "rank": str(rank),
                "gene": gene,
                "total_circrna_count": format_number(stats.total_circrna_count),
                "circrna_events": str(stats.circrna_events),
                "average_length": (
                    format_number(stats.average_length)
                    if stats.average_length is not None
                    else ""
                ),
                "shortest_length": (
                    str(stats.shortest_length) if stats.shortest_length is not None else ""
                ),
            }
        )
    return rows


def write_table(path: Path, rows: Sequence[Dict[str, str]], fieldnames: Sequence[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fieldnames})


def process(args: argparse.Namespace) -> Dict[str, object]:
    counts_file = Path(args.counts_file)
    annotation_file = Path(args.annotation_file) if args.annotation_file else None
    merged_output = Path(args.merged_output)
    gene_summary_output = Path(args.gene_summary_output)
    hotspots_output = Path(args.hotspots_output)
    run_stats_output = Path(args.run_stats_output)

    if args.chunk_size <= 0:
        raise ValueError("--chunk-size must be > 0")

    annotation_id_column = args.annotation_id_column or args.id_column
    annotation_match_mode = args.annotation_match_mode
    if annotation_match_mode in {"id", "row"} and annotation_file is None:
        raise ValueError(
            "--annotation-file is required when --annotation-match-mode is 'id' or 'row'"
        )

    annotation_map: Dict[str, Dict[str, str]] = {}
    annotation_columns: List[str] = []
    duplicate_annotation_ids = 0
    annotation_reader: Optional[csv.DictReader] = None
    if annotation_match_mode == "id":
        annotation_map, annotation_columns, duplicate_annotation_ids = load_annotation_map(
            annotation_file=annotation_file,
            annotation_delimiter=args.annotation_delimiter,
            annotation_id_column=annotation_id_column,
            gene_column=args.gene_column,
        )

    counts_delimiter = detect_delimiter(counts_file, args.delimiter)

    merged_rows: List[Dict[str, str]] = []
    gene_stats: Dict[str, GeneAggregate] = defaultdict(GeneAggregate)

    total_rows = 0
    matched_rows = 0
    rows_without_id = 0
    inferred_count_columns: List[str] = []
    output_fieldnames: List[str] = []

    with ExitStack() as stack:
        if annotation_match_mode == "row":
            annotation_delimiter = detect_delimiter(annotation_file, args.annotation_delimiter)
            annotation_handle = stack.enter_context(
                annotation_file.open("r", encoding="utf-8", newline="")
            )
            annotation_reader = csv.DictReader(annotation_handle, delimiter=annotation_delimiter)
            if not annotation_reader.fieldnames:
                raise ValueError(f"Annotation file has no header: {annotation_file}")
            annotation_columns = [
                name for name in annotation_reader.fieldnames if name != annotation_id_column
            ]

        counts_handle = stack.enter_context(
            counts_file.open("r", encoding="utf-8", newline="")
        )
        reader = csv.DictReader(counts_handle, delimiter=counts_delimiter)
        if not reader.fieldnames:
            raise ValueError(f"Counts file has no header: {counts_file}")
        if annotation_match_mode == "id" and args.id_column not in reader.fieldnames:
            raise ValueError(
                f"Counts ID column '{args.id_column}' not in counts header {reader.fieldnames}"
            )

        first_chunk = list(islice(reader, args.chunk_size))
        requested_count_columns = parse_count_columns(args.count_columns)
        if requested_count_columns:
            missing = [col for col in requested_count_columns if col not in reader.fieldnames]
            if missing:
                raise ValueError(
                    f"Requested count columns not found in counts header: {missing}"
                )
            inferred_count_columns = requested_count_columns
        else:
            inferred_count_columns = infer_count_columns(
                fieldnames=reader.fieldnames,
                sample_rows=first_chunk,
                id_column=args.id_column,
                gene_column=args.gene_column,
                length_column=args.length_column,
                start_column=args.start_column,
                end_column=args.end_column,
            )
            if not inferred_count_columns:
                raise ValueError(
                    "Could not infer count columns. Pass --count-columns explicitly."
                )

        annotation_output_map = build_annotation_output_map(
            annotation_columns=annotation_columns,
            base_columns=reader.fieldnames,
            gene_column=args.gene_column,
            annotation_prefix=args.annotation_prefix,
        )

        output_fieldnames = list(reader.fieldnames)
        if args.gene_column not in output_fieldnames:
            output_fieldnames.append(args.gene_column)
        for output_name in annotation_output_map.values():
            if output_name not in output_fieldnames:
                output_fieldnames.append(output_name)
        if args.circ_count_column not in output_fieldnames:
            output_fieldnames.append(args.circ_count_column)
        if args.resolved_length_column not in output_fieldnames:
            output_fieldnames.append(args.resolved_length_column)

        def handle_rows(rows: Iterable[Dict[str, str]]) -> None:
            nonlocal total_rows, matched_rows, rows_without_id
            for row in rows:
                total_rows += 1
                if annotation_match_mode == "id":
                    row_id = row.get(args.id_column, "").strip()
                    ann = annotation_map.get(row_id, {}) if row_id else {}
                    if row_id and ann:
                        matched_rows += 1
                    if not row_id:
                        rows_without_id += 1
                elif annotation_match_mode == "row":
                    raw_ann = next(annotation_reader, None) if annotation_reader else None
                    if raw_ann is None:
                        ann = {}
                    else:
                        matched_rows += 1
                        ann = {
                            column: str(raw_ann.get(column, "")).strip()
                            for column in annotation_columns
                        }
                else:
                    ann = {}

                merged = dict(row)
                for ann_column, out_column in annotation_output_map.items():
                    merged[out_column] = ann.get(ann_column, "")

                annotation_gene = ann.get(args.gene_column, "").strip()
                counts_gene = merged.get(args.gene_column, "").strip()
                gene = annotation_gene or counts_gene or args.unknown_gene_label
                merged[args.gene_column] = gene

                circrna_count = sum(
                    safe_float(merged.get(column, "")) for column in inferred_count_columns
                )
                merged[args.circ_count_column] = format_number(circrna_count)

                length_value = compute_length(
                    merged,
                    length_column=args.length_column,
                    start_column=args.start_column,
                    end_column=args.end_column,
                )
                merged[args.resolved_length_column] = (
                    str(length_value) if length_value is not None else ""
                )

                if not args.skip_aggregation:
                    gene_stats[gene].update(
                        circrna_count=circrna_count, length_value=length_value
                    )
                merged_rows.append(merged)

        handle_rows(first_chunk)
        for chunk in iter_chunks(reader, args.chunk_size):
            handle_rows(chunk)

    gene_summary_rows: List[Dict[str, str]] = []
    hotspots_rows: List[Dict[str, str]] = []

    write_table(merged_output, merged_rows, output_fieldnames)
    if not args.skip_aggregation:
        gene_summary_rows = build_gene_summary_rows(gene_stats)
        hotspots_rows = gene_summary_rows[: max(0, args.top_n)]
        write_table(
            gene_summary_output,
            gene_summary_rows,
            [
                "rank",
                "gene",
                "total_circrna_count",
                "circrna_events",
                "average_length",
                "shortest_length",
            ],
        )
        write_table(
            hotspots_output,
            hotspots_rows,
            ["rank", "gene", "total_circrna_count", "circrna_events"],
        )

    most_abundant_gene = gene_summary_rows[0]["gene"] if gene_summary_rows else None
    run_stats: Dict[str, object] = {
        "total_rows_processed": total_rows,
        "rows_with_matching_annotation": matched_rows,
        "rows_without_id": rows_without_id,
        "annotation_match_mode": annotation_match_mode,
        "annotation_rows_loaded": len(annotation_map) if annotation_match_mode == "id" else None,
        "annotation_duplicate_ids_overwritten": duplicate_annotation_ids,
        "aggregation_enabled": not args.skip_aggregation,
        "count_columns_used": inferred_count_columns,
        "most_abundant_gene": most_abundant_gene,
        "number_of_genes": len(gene_summary_rows),
        "outputs": {
            "merged": str(merged_output),
        },
    }
    if not args.skip_aggregation:
        run_stats["outputs"]["gene_summary"] = str(gene_summary_output)
        run_stats["outputs"]["hotspots"] = str(hotspots_output)
    with run_stats_output.open("w", encoding="utf-8") as handle:
        json.dump(run_stats, handle, indent=2)

    return run_stats


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    try:
        run_stats = process(args)
    except Exception as exc:  # noqa: BLE001
        print(f"[circtools] ERROR: {exc}", file=sys.stderr)
        return 1

    print("[circtools] Processing complete.")
    print(f"[circtools] Total rows: {run_stats['total_rows_processed']}")
    print(
        "[circtools] Matched annotation rows: "
        f"{run_stats['rows_with_matching_annotation']}"
    )
    print(f"[circtools] Annotation match mode: {run_stats['annotation_match_mode']}")
    if run_stats["aggregation_enabled"]:
        print(f"[circtools] Most abundant gene: {run_stats['most_abundant_gene']}")
    else:
        print("[circtools] Aggregation skipped.")
    print(f"[circtools] Count columns used: {', '.join(run_stats['count_columns_used'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
