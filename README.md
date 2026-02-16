# Circtools: circRNA Data Processing & Analysis

`circtools.py` is a single-file CLI pipeline for:

1. **Data processing/workflow**
   - match two files by shared line code (ID), by row order, or disable annotation merge,
   - merge annotation (gene names) in memory with O(1) hash lookups,
   - process counts line-by-line in configurable chunks,
   - keep all merged rows in memory and add one `circrna_count` column.
2. **Statistical analysis (hotspots)**
   - aggregate per-gene statistics,
   - output concise summary and hotspot tables,
   - identify the most abundant gene by total circRNA count.
3. **Research support outputs**
   - compute **average** and **shortest** circRNA lengths per gene,
   - provide run-level summary JSON for experiment validation.

---

## Requirements

- Python 3.9+
- No external dependencies (standard library only)

---

## Input files

### 1) Counts file (required)

Tab- or comma-delimited file with header, e.g.:

| circ_id | sampleA | sampleB | start | end |
|---|---:|---:|---:|---:|
| circ_001 | 10 | 2 | 100 | 220 |
| circ_002 | 1 | 0 | 300 | 360 |

- Must include the ID column (default: `circ_id`).
- Count columns can be auto-inferred or passed explicitly.
- ID column is only required when `--annotation-match-mode id` is used.

### 2) Annotation file (optional)

Tab- or comma-delimited file with header containing:

- annotation ID column (default: same as counts ID column),
- gene column (default: `gene`).

Example:

| circ_id | gene | biotype |
|---|---|---|
| circ_001 | TP53 | protein_coding |
| circ_002 | MYC | protein_coding |

If no annotation file is provided, gene values are read from the counts file if present; otherwise they are labeled `UNANNOTATED`.

---

## Usage

Basic run:

```bash
python3 circtools.py \
  --counts-file counts.tsv \
  --annotation-file annotation.tsv \
  --id-column circ_id \
  --gene-column gene
```

Disable cross-line (ID) checking and merge annotation by same row number:

```bash
python3 circtools.py \
  --counts-file counts.tsv \
  --annotation-file annotation.tsv \
  --annotation-match-mode row
```

Use your own solution only (no annotation merge and no aggregation):

```bash
python3 circtools.py \
  --counts-file counts.tsv \
  --annotation-match-mode none \
  --skip-aggregation
```

Run with explicit count columns and smaller chunk size:

```bash
python3 circtools.py \
  --counts-file counts.tsv \
  --annotation-file annotation.tsv \
  --count-columns sampleA,sampleB,sampleC \
  --chunk-size 10000 \
  --top-n 10
```

If your counts already include gene names and no annotation file is needed:

```bash
python3 circtools.py --counts-file counts.tsv --id-column circ_id --gene-column gene
```

---

## Outputs

Default outputs (aggregation enabled):

- `merged_circrna.tsv`
  - all input count columns
  - merged annotation columns (collisions are prefixed with `ann_`)
  - `circrna_count`
  - `resolved_length`
- `gene_summary.tsv`
  - rank, gene, total circRNA count, number of circRNA events, average length, shortest length
- `hotspots.tsv`
  - top-N genes by total circRNA count
- `run_stats.json`
  - processing summary including most abundant gene and count columns used

If `--skip-aggregation` is enabled:
- only `merged_circrna.tsv` and `run_stats.json` are produced.

---

## Efficiency and memory notes

- `--annotation-match-mode id`: O(1) per row via dictionary lookup (`ID -> annotation row`).
- `--annotation-match-mode row`: no ID lookup, annotation rows are read in lockstep.
- `--annotation-match-mode none`: annotation merge is fully disabled.
- Runtime is O(N) over counts rows.
- `--chunk-size` controls how many rows are processed per round.
  - Increase for speed when memory is available.
  - Decrease for lower memory pressure.

---

## CIRI vs this workflow (quick comparison)

- **CIRI/CIRI2**: full circRNA identification algorithm from alignment signals (e.g., back-spliced junction evidence).
- **This tool**: downstream processing/analysis pipeline after circRNAs are already detected.
  - merges count + annotation tables,
  - computes abundance and hotspot summaries,
  - derives gene-level length statistics.

They are complementary: CIRI identifies candidate circRNAs; this script validates and summarizes experiment outputs.

---

## Abstract-writing checklist for this analysis

When writing your abstract, include:

1. **Detection context**: how circRNAs were identified (e.g., CIRI2 or another method).
2. **Data integration**: how IDs were matched to annotations and counts merged.
3. **Core quantitative results**:
   - most abundant genes (hotspots),
   - average circRNA length per gene,
   - shortest circRNA length per gene,
   - overall circRNA length range.
4. **Interpretation**: whether observed abundance/length patterns support a successful experiment.
