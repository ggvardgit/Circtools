import argparse
import difflib
import os
from collections import defaultdict


def read_circrna_file(filename, verbose):
    """Read a circRNA count TSV with columns: chr, start, end, then sample counts."""
    data = []
    header = []

    if not os.path.exists(filename):
        print("Error: file does not exist:", filename)
        try:
            cwd_files = os.listdir(os.getcwd())
            matches = difflib.get_close_matches(filename, cwd_files, n=5, cutoff=0.6)
            if matches:
                print("Did you mean one of these files in the current directory?")
                for m in matches:
                    print("  -", m)
            else:
                print("Working directory:", os.path.abspath(os.getcwd()))
                sample = cwd_files[:50]
                print("Files here (first 50):", ", ".join(sample) if sample else "<no files>")
        except Exception:
            pass
        return None, None

    try:
        with open(filename, "r") as file:
            first_line = file.readline().strip()
            header = first_line.split("\t") if first_line else []

            for line in file:
                line = line.strip()
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 3:
                    continue

                chr_name = parts[0]
                start = int(parts[1])
                end = int(parts[2])

                counts = []
                for x in parts[3:]:
                    if x == "":
                        continue
                    counts.append(int(x))

                data.append(
                    {"chr": chr_name, "start": start, "end": end, "counts": counts, "raw": line}
                )

        if verbose:
            print("Read", len(data), "entries from file")
        return data, header
    except Exception as e:
        print("Something went wrong while reading the file")
        print(e)
        return None, None


def read_gene_annotation_file(file_name, verbose=False):
    """
    Read a simple tab-delimited annotation file:
    chr    start    end    gene_name
    """
    gene_data = {}

    if os.path.exists(file_name) is False:
        if verbose:
            print("Warning: could not find annotation file:", file_name)
        return gene_data

    try:
        f = open(file_name, "r")
        lines = f.readlines()
        f.close()

        for raw_line in lines:
            line = raw_line.strip()
            if line == "" or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 4:
                if verbose:
                    print("Skipping short line:", line)
                continue

            chr_name = cols[0]
            try:
                start_pos = int(cols[1])
                end_pos = int(cols[2])
                gene_name = cols[3]
            except ValueError:
                if verbose:
                    print("Could not parse start/end for line:", line)
                continue

            if gene_name not in gene_data:
                gene_data[gene_name] = []
            gene_data[gene_name].append((chr_name, start_pos, end_pos))

        if verbose:
            print("Finished reading annotation file")
            print("Total genes loaded:", len(gene_data))
    except Exception as e:
        print("Error while reading gene annotation file:")
        print(e)

    return gene_data


def find_overlapping_genes(circ_chr, circ_start, circ_end, gene_data):
    matched_genes = []
    for gene in gene_data:
        for gene_chr, gene_start, gene_end in gene_data[gene]:
            if gene_chr != circ_chr:
                continue
            if circ_end < gene_start:
                continue
            if circ_start > gene_end:
                continue
            matched_genes.append(gene)
            break
    return matched_genes


def calculate_length(circrna):
    """Calculate circRNA length in base pairs (BP)."""
    return circrna["end"] - circrna["start"] + 1


def chromosomal_hotspots(data, output, verbose):
    if verbose:
        print("Analyzing chromosomal hotspots...")

    chr_counter = defaultdict(int)
    for item in data:
        chr_counter[item["chr"]] += 1

    total = len(data)

    print("\nCHROMOSOMAL HOTSPOTS")
    print("Chr\tCount\tPercent")

    lines_to_save = []
    for chr_name in sorted(chr_counter.keys()):
        count = chr_counter[chr_name]
        percent = (count * 100.0 / total) if total else 0
        rounded_percent = round(percent, 2)
        print(f"{chr_name}\t{count}\t{rounded_percent}")
        lines_to_save.append(f"{chr_name}\t{count}\t{rounded_percent}")

    if output:
        with open(output, "w") as out:
            out.write("Chromosome\tCount\tPercent\n")
            for line in lines_to_save:
                out.write(line + "\n")
        print("Results saved to:", output)


def shared_stop_and_end_points(data, output, verbose):
    """
    Find shared start points (same chr+start with different end) and shared end points (same chr+end with different start).
    """
    if verbose:
        print("Analyzing shared stop and end points...")

    same_start = defaultdict(list)
    same_end = defaultdict(list)

    for item in data:
        same_start[(item["chr"], item["start"])].append(item)
        same_end[(item["chr"], item["end"])].append(item)

    rows = []

    # Shared start, different end
    for (chr_name, start_pos), entries in same_start.items():
        if len(entries) <= 1:
            continue
        ends = [e["end"] for e in entries]
        if len(set(ends)) > 1:
            rows.append(("Shared_Start", chr_name, str(start_pos), "- (varies)", len(entries)))

    # Shared end, different start
    for (chr_name, end_pos), entries in same_end.items():
        if len(entries) <= 1:
            continue
        starts = [e["start"] for e in entries]
        if len(set(starts)) > 1:
            rows.append(("Shared_End", chr_name, "- (varies)", str(end_pos), len(entries)))

    print("\nSHARED STOP AND END POINTS")
    print("Total events found:", len(rows))
    print("Type\tChr\tStart\tEnd\tVariants")

    lines_to_save = ["Type\tChr\tStart\tEnd\tVariants"]
    for r in rows[:50]:
        line = f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}"
        print(line)
        lines_to_save.append(line)

    if output:
        with open(output, "w") as out:
            for line in lines_to_save:
                out.write(line + "\n")
        print("Results saved to:", output)


def gene_level_statistics(counts_file, coords_file, output, verbose):
    if verbose:
        print("Analyzing gene-level statistics (line-by-line matching)...")

    gene_counter = defaultdict(int)

    if not os.path.exists(counts_file):
        print("Error: CircRNACount file does not exist:", counts_file)
        return
    if not os.path.exists(coords_file):
        print("Error: CircCoordinates file does not exist:", coords_file)
        return

    try:
        with open(counts_file, "r") as f_counts, open(coords_file, "r") as f_coords:
            f_counts.readline()
            f_coords.readline()

            line_num = 0
            for _, coord_line in zip(f_counts, f_coords):
                line_num += 1
                coord_parts = coord_line.strip().split("\t")
                if len(coord_parts) >= 4:
                    gene_name = coord_parts[3]
                    gene_counter[gene_name] += 1
                else:
                    if verbose:
                        print(f"Warning: Skipping line {line_num} (not enough columns in CircCoordinates)")

        total = sum(gene_counter.values())

        print("\nGENE-LEVEL STATISTICS")
        print("Gene\tCount\tPercent")

        lines_to_save = ["Gene\tCount\tPercent"]
        sorted_genes = sorted(gene_counter.items(), key=lambda x: x[1], reverse=True)
        for gene_name, count in sorted_genes:
            percent = (count * 100.0 / total) if total else 0
            rounded_percent = round(percent, 2)
            line = f"{gene_name}\t{count}\t{rounded_percent}"
            print(line)
            lines_to_save.append(line)

        if output:
            with open(output, "w") as out:
                for line in lines_to_save:
                    out.write(line + "\n")
            print("Results saved to:", output)

    except Exception as e:
        print("Error while processing files:")
        print(e)


def sample_specific_biomarkers(data, header, output, verbose):
    if verbose:
        print("Analyzing sample-specific biomarkers...")

    sample_names = header[3:] if header and len(header) > 3 else []

    biomarkers = []
    for item in data:
        counts = item["counts"]
        non_zero = [i for i, c in enumerate(counts) if c > 0]
        if len(non_zero) == 1:
            idx = non_zero[0]
            sample = sample_names[idx] if idx < len(sample_names) else f"Sample_{idx}"
            biomarkers.append((item["chr"], item["start"], item["end"], sample, counts[idx]))

    print("\nSAMPLE-SPECIFIC BIOMARKERS")
    print("Total found:", len(biomarkers))
    print("Chr\tStart\tEnd\tSample\tCount")

    lines_to_save = ["Chr\tStart\tEnd\tSample\tCount"]
    for chr_name, start, end, sample, count in biomarkers[:100]:
        line = f"{chr_name}\t{start}\t{end}\t{sample}\t{count}"
        print(line)
        lines_to_save.append(line)

    if output:
        with open(output, "w") as out:
            for line in lines_to_save:
                out.write(line + "\n")
        print("Results saved to:", output)


def gene_statistics(data, gene_data, output=None, verbose=False):
    if verbose:
        print("Analyzing gene statistics...")

    gene_to_circrnas = {}

    for circ in data:
        genes = find_overlapping_genes(circ["chr"], circ["start"], circ["end"], gene_data)
        circ_len = calculate_length(circ)

        if genes:
            for g in genes:
                gene_to_circrnas.setdefault(g, []).append((circ, circ_len))
        else:
            gene_to_circrnas.setdefault("Unknown", []).append((circ, circ_len))

    print("\nGENE STATISTICS")
    print("Total genes with circRNAs:", len(gene_to_circrnas))

    output_lines = ["Gene\tCircRNA_Count\tAvg_Length_BP\tMax_Length_BP\tMin_Length_BP"]
    stats = []

    for gene, entries in gene_to_circrnas.items():
        lengths = [x[1] for x in entries]
        cnt = len(lengths)
        avg_len = sum(lengths) / cnt if cnt else 0
        stats.append((gene, cnt, avg_len, max(lengths) if lengths else 0, min(lengths) if lengths else 0))

    stats.sort(key=lambda x: x[1], reverse=True)

    print("\nGene\tCount\tAvg_Length(BP)\tMax_Length(BP)\tMin_Length(BP)")
    for gene, cnt, avg_l, max_l, min_l in stats[:50]:
        avg_l_rounded = round(avg_l, 2)
        print(f"{gene}\t{cnt}\t{avg_l_rounded}\t{max_l}\t{min_l}")
        output_lines.append(f"{gene}\t{cnt}\t{avg_l_rounded}\t{max_l}\t{min_l}")

    if output is not None:
        try:
            with open(output, "w") as out_f:
                for line in output_lines:
                    out_f.write(line + "\n")
            print("\nResults saved to:", output)
        except Exception as e:
            print("Could not write output file:")
            print(e)

    return stats


def global_length_statistics(data, output=None, verbose=False):
    if verbose:
        print("Analyzing circRNA lengths...")

    lengths = [calculate_length(circ) for circ in data]
    if not lengths:
        print("No circRNAs found for length analysis")
        return None

    total = len(lengths)
    avg_len = sum(lengths) / total
    sorted_lengths = sorted(lengths)
    mid = total // 2
    median_len = sorted_lengths[mid] if total % 2 == 1 else (sorted_lengths[mid - 1] + sorted_lengths[mid]) / 2
    max_len = max(lengths)
    min_len = min(lengths)

    print("\nGLOBAL LENGTH STATISTICS")
    print("Total circRNAs:", total)
    print("Global average length:", round(avg_len, 2), "BP")
    print("Median length:", median_len, "BP")
    print("Maximum length:", max_len, "BP")
    print("Minimum length:", min_len, "BP")

    if output is not None:
        try:
            with open(output, "w") as out:
                out.write("Statistic\tValue\n")
                out.write("Total_circRNAs\t" + str(total) + "\n")
                out.write("Global_Average_Length_BP\t" + str(round(avg_len, 2)) + "\n")
                out.write("Median_Length_BP\t" + str(median_len) + "\n")
                out.write("Max_Length_BP\t" + str(max_len) + "\n")
                out.write("Min_Length_BP\t" + str(min_len) + "\n")
            print("Results saved to:", output)
        except Exception as e:
            print("Could not write length analysis output:")
            print(e)

    return avg_len, max_len, min_len


def longest_circrna_per_gene(data, gene_data, output, verbose):
    if verbose:
        print("Finding longest circRNA per gene...")

    gene_to_longest = {}

    for circrna in data:
        matching_genes = find_overlapping_genes(circrna["chr"], circrna["start"], circrna["end"], gene_data)
        length = calculate_length(circrna)

        if matching_genes:
            for gene in matching_genes:
                if gene not in gene_to_longest or length > gene_to_longest[gene][1]:
                    gene_to_longest[gene] = (circrna, length)
        else:
            if "Unknown" not in gene_to_longest or length > gene_to_longest["Unknown"][1]:
                gene_to_longest["Unknown"] = (circrna, length)

    sorted_genes = sorted(gene_to_longest.items(), key=lambda x: x[1][1], reverse=True)

    print("\nLONGEST CIRCRNA PER GENE")
    print("Gene\tChr\tStart\tEnd\tLength(BP)")

    lines_to_save = ["Gene\tChr\tStart\tEnd\tLength_BP"]
    for gene_name, (circrna, length) in sorted_genes[:50]:
        line = f"{gene_name}\t{circrna['chr']}\t{circrna['start']}\t{circrna['end']}\t{length}"
        print(line)
        lines_to_save.append(line)

    if sorted_genes:
        longest_gene, (longest_circrna, longest_len) = sorted_genes[0]
        print(f"\nGene with longest circRNA: {longest_gene} ({longest_len} BP)")
        print(f"  Location: {longest_circrna['chr']}:{longest_circrna['start']}-{longest_circrna['end']}")

    if output:
        with open(output, "w") as out:
            for line in lines_to_save:
                out.write(line + "\n")
        print("Results saved to:", output)


def length_analysis(data, output, verbose):
    return global_length_statistics(data, output, verbose)


def process_file(args):
    if args.read:
        with open(args.input, "r") as file:
            line_num = 0
            for line in file:
                line_num += 1
                print(line.strip())
            print(f"Read {line_num} lines")

    data, header = read_circrna_file(args.input, args.verbose)
    if data is None:
        return

    gene_data = {}
    if args.gene_file:
        gene_data = read_gene_annotation_file(args.gene_file, args.verbose)

    if args.hotspots:
        chromosomal_hotspots(data, args.output, args.verbose)

    if args.shared_points:
        shared_stop_and_end_points(data, args.output, args.verbose)

    if args.biomarkers:
        sample_specific_biomarkers(data, header, args.output, args.verbose)

    if args.length_analysis:
        length_analysis(data, args.output, args.verbose)

    if args.gene_stats:
        if not args.gene_file:
            print("Warning: --genestats requires --annotation (gene file)")
        else:
            gene_statistics(data, gene_data, args.output, args.verbose)

    if args.longest_per_gene:
        if not args.gene_file:
            print("Warning: --longest-per-gene requires --annotation (gene file)")
        else:
            longest_circrna_per_gene(data, gene_data, args.output, args.verbose)

    if args.gene_counts:
        if not args.gene_file:
            print("Warning: --gene-counts requires --annotation (CircCoordinates file)")
        else:
            gene_level_statistics(args.input, args.gene_file, args.output, args.verbose)

    if not (
        args.hotspots
        or args.shared_points
        or args.biomarkers
        or args.length_analysis
        or args.gene_stats
        or args.longest_per_gene
        or args.gene_counts
    ):
        print("File loaded successfully, but no analysis was selected.")
        print("Use --help to see available analyses.")


def main():
    parser = argparse.ArgumentParser(
        description="circRNA analysis tool (simple CLI)",
        formatter_class=argparse.RawTextHelpFormatter,
    )

    parser.add_argument(
        "input",
        help="CircRNACount TSV with columns chr, start, end, then sample counts (file: CircRNACount).",
    )

    parser.add_argument(
        "--hotspots",
        action="store_true",
        help="Summarize circRNA counts per chromosome (file: CircRNACount).",
    )
    parser.add_argument(
        "--shared-points",
        action="store_true",
        help="Find shared stop and end points (shared chr+start or chr+end) (file: CircRNACount).",
    )
    # Backward-compatible alias (kept simple)
    parser.add_argument(
        "--backsplicing",
        action="store_true",
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "--biomarkers",
        action="store_true",
        help="List circRNAs present in only one sample (file: CircRNACount).",
    )
    parser.add_argument(
        "--genestats",
        action="store_true",
        help="Compute per-gene circRNA stats by overlap with gene annotation (files: CircRNACount + annotation).",
    )
    parser.add_argument(
        "--length_analysis",
        action="store_true",
        help="Compute global circRNA length statistics (file: CircRNACount).",
    )
    parser.add_argument(
        "--longest_per_gene",
        action="store_true",
        help="Find the longest circRNA per gene by overlap with gene annotation (files: CircRNACount + annotation).",
    )
    parser.add_argument(
        "--gene-counts",
        dest="gene_counts",
        action="store_true",
        help="Count circRNAs per gene by line-matching with CircCoordinates (files: CircRNACount + CircCoordinates).",
    )
    parser.add_argument(
        "--read",
        action="store_true",
        help="Print the input file to the terminal (file: CircRNACount).",
    )

    parser.add_argument(
        "-a",
        "--annotation",
        dest="gene_file",
        help="Gene annotation TSV (chr, start, end, gene_name) or CircCoordinates TSV for --gene-counts (file: annotation/CircCoordinates).",
    )
    parser.add_argument(
        "-o",
        "--output",
        help="Write results to this TSV output file (file: output TSV).",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Print extra progress messages (file: none).",
    )

    args = parser.parse_args()

    # Backward-compatible: map --backsplicing to the new name
    if getattr(args, "backsplicing", False):
        args.shared_points = True

    # Internal name to match processing logic
    args.gene_stats = args.genestats

    # Default to read if no analysis selected
    if not (
        args.hotspots
        or args.shared_points
        or args.biomarkers
        or args.genestats
        or args.length_analysis
        or args.longest_per_gene
        or args.gene_counts
    ):
        args.read = True

    process_file(args)


if __name__ == "__main__":
    main()

