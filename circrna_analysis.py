import argparse
import os
import difflib

# I'm using defaultdict here because I already know it will make counting easier,
from collections import defaultdict


# This function reads the circRNA file and stores it in a very basic list of dictionaries.
def read_circrna_file(filename, verbose):
    data = []
    header = []

    # First, check if the file exists. If not, print a helpful message
    # and suggest close matches from the current directory.
    if not os.path.exists(filename):
        print("Error: file does not exist:", filename)

        # Suggest similar filenames in the current working directory
        try:
            cwd_files = os.listdir(os.getcwd())
            matches = difflib.get_close_matches(filename, cwd_files, n=5, cutoff=0.6)
            if matches:
                print("Did you mean one of these files in the current directory?")
                for m in matches:
                    print("  -", m)
            else:
                print("Working directory:", os.path.abspath(os.getcwd()))
                # show a brief listing to help debugging (trim long lists)
                sample = cwd_files[:50]
                print("Files here (first 50):", ", ".join(sample) if sample else "<no files>")
        except Exception:
            # If anything goes wrong while suggesting, skip suggestions
            pass

        return None, None

    try:
        with open(filename, "r") as file:

            # Read the header line
            first_line = file.readline()
            # Remove any whitespace and split by tab
            first_line = first_line.strip()
            # Split the header line by tab
            header = first_line.split("\t")
            # Remove any whitespace and split by tab

            # Read the rest of the file line by line
            for line in file:
                line = line.strip()
                parts = line.split("\t")
                # Remove any whitespace and split by tab

                # We expect at least chr, start, end- anything else I am missing Dr.Jakobi?
                if len(parts) < 3:
                    continue
                    #skip malformed lines
                chr_name = parts[0]
                start = int(parts[1])
                end = int(parts[2])
                # Count data starts from column 4 onwards- allows computer to use data sparingly
                counts = []
                for x in parts[3:]:
                    counts.append(int(x))
                # Store the entry as a dictionary
                entry = {
                    "chr": chr_name,
                    "start": start,
                    "end": end,
                    "counts": counts,
                    "raw": line
                }
                data.append(entry)

        if verbose:
            print("Read", len(data), "entries from file")

        return data, header
        # Handle any exceptions that may occur
    except Exception as e:
        print("Something went wrong while reading the file")
        print(e)
        return None, None
# Function to read gene annotation file
def read_gene_annotation_file(file_name, verbose=False):
    """
    Reads a gene annotation file (GFF/GTF-ish or just tab-delimited).
    I'm assuming the columns are something like:
    gene_name    chr    start    end

    This is not super strict on purpose.
    """

    gene_data = {}   # key = gene name, value = list of (chr, start, end)

    # probably not needed but feels safer
    if os.path.exists(file_name) == False:
        if verbose:
            print("Warning: could not find annotation file:", file_name)
        return gene_data
        

    try:
        f = open(file_name, "r")   # not using 'with' just to keep it simple
        lines = f.readlines()      # yeah, this loads everything, but files are usually small
        f.close()

        for raw_line in lines:
            line = raw_line.strip()

            # skip comments or empty lines
            if line == "":
                continue
            if line.startswith("#"):
                continue

            cols = line.split("\t")

            # basic length check
            if len(cols) < 4:
                if verbose:
                    print("Skipping short line:", line)
                continue

            # pulling things out step by step (clearer for beginners)
            chr_name = cols[0]
        

            try:
                start_pos = int(cols[1])  # Column 2: Start
                end_pos = int(cols[2])   
                gene_name = cols[3] # Column 4: Gene
            except ValueError:
                if verbose:
                    print("Could not parse start/end for line:", line)
                continue

            # initialize list if we haven't seen this gene before
            if gene_name not in gene_data:
                gene_data[gene_name] = []

            # store the annotation
            region_tuple = (chr_name, start_pos, end_pos)
            gene_data[gene_name].append(region_tuple)

        if verbose:
            print("Finished reading annotation file")
            print("Total genes loaded:", len(gene_data))

    except Exception as e:
        # catching everything here, maybe too broad but easier to debug early on
        print("Error while reading gene annotation file:")
        print(e)

    return gene_data
# Function to find genes overlapping with a circRNA
def find_overlapping_genes(circ_chr, circ_start, circ_end, gene_data):
    """
    Given a circRNA location and gene annotation data,
    returns a list of gene names that overlap with the circRNA.
    """
    matched_genes = []   # keeping a list, even if duplicates *shouldn't* happen

    # loop through every gene (not very efficient, but easy to understand)
    for gene in gene_data:
        locations = gene_data[gene]

        for loc in locations:
            gene_chr = loc[0]
            gene_start = loc[1]
            gene_end = loc[2]

            # first check chromosome, otherwise overlap makes no sense
            if gene_chr != circ_chr:
                continue

            # overlap logic written out instead of one-liner
            overlaps = True
            if circ_end < gene_start:
                overlaps = False
            if circ_start > gene_end:
                overlaps = False

            if overlaps:
                matched_genes.append(gene)
                break   # no need to check other regions for this gene

    return matched_genes
# --------------------------------------------------
# Find chromosomal length

def calculate_length(circrna):
    """Calculate circRNA length in base pairs (BP)."""
    return circrna["end"] - circrna["start"] + 1

# --------------------------------------------------
# Find chromosomal hotspots

def chromosomal_hotspots(data, output, verbose):
    if verbose:
        print("Analyzing chromosomal hotspots...")

    chr_counter = defaultdict(int)

    # Count each chromosome
    for item in data:
        chr_name = item["chr"]
        chr_counter[chr_name] += 1

    total = len(data)

    print("\nCHROMOSOMAL HOTSPOTS")
    print("Chr\tCount\tPercent")

    lines_to_save = []
# Print results
    for chr_name in chr_counter:
        # Grab the count for this chromosome
        count = chr_counter[chr_name]
        # Recalculate total again just to be safe
        total_count = 0
        for _ in data:
            total_count += 1
        # Start percent at zero just to be safe
        percent = 0
        # Only calculate if total is not zero
        if total_count != 0:
            percent = (count * 1.0) / total_count
            percent = percent * 100
        # Round separately so it's easier to read
        rounded_percent = round(percent, 2)
        # Print output in pieces instead of one clean line
        print(chr_name, end="\t")
        print(count, end="\t")
        print(rounded_percent)
        # Build the save line step by step
        line_text = chr_name
        line_text = line_text + "\t"
        line_text = line_text + str(count)
        line_text = line_text + "\t"
        line_text = line_text + str(rounded_percent)
        lines_to_save.append(line_text)

    # Save output if user asked for it
    if output:
        with open(output, "w") as out:
            out.write("Chromosome\tCount\tPercent\n")
            for line in lines_to_save:
                out.write(line + "\n")
        print("Results saved to:", output) 
        
        
        

# Look for alternative back-splicing events
def alternative_backsplicing(data, output, verbose):
    if verbose:
        print("Analyzing alternative back-splicing...")

    same_start = defaultdict(list)
    same_end = defaultdict(list)

    # Group by start
    for item in data:
        key = (item["chr"], item["start"])
        same_start[key].append(item)

    # Group by end
    for item in data:
        key = (item["chr"], item["end"])
        same_end[key].append(item)

    events = []

    # Same start, different end
    for key in same_start:
        entries = same_start[key]
        if len(entries) > 1:
            ends = []
            # Collect all end positions
            for e in entries:
                ends.append(e["end"])
                # Check if there are different end positions
            if len(set(ends)) > 1:
                events.append(("Same_Start", key, len(entries)))

    # Same end, different start
    for key in same_end:
        entries = same_end[key]
        if len(entries) > 1:
            starts = []
            for e in entries:
                starts.append(e["start"])
            if len(set(starts)) > 1:
                events.append(("Same_End", key, len(entries)))

    print("\nALTERNATIVE BACK-SPLICING EVENTS")
    print("Total events found:", len(events))

    lines_to_save = []
    #\ Print results

    for e in events[:50]:
        # Print results
        ## prints all three items; slicing doesn't fail if list has  less than 50 items.So it gets inputtd onto the console
        print(e[0], e[1], "Variants:", e[2])
        # Print results
        lines_to_save.append(str(e))
        # Save output if user asked for it

    if output:
        out = open(output, "w")
        out.write("Type\tLocation\tVariants\n")
        for line in lines_to_save:
            out.write(line + "\n")
        out.close()

        print("Results saved to:", output)

  
# --------------------------------------------------
# Gene-level statistics (line-by-line matching)
# This function reads both CircCoordinates and CircRNACount files
# line-by-line in parallel and counts circRNAs per gene

def gene_level_statistics(counts_file, coords_file, output, verbose):
    """
    Reads both CircCoordinates and CircRNACount files line-by-line in parallel.
    For each line N in CircRNACount, gets the gene name from line N, column 4 of CircCoordinates.
    Counts how many circRNAs each gene has (similar to chromosomal_hotspots output).
    """
    if verbose:
        print("Analyzing gene-level statistics (line-by-line matching)...")
    
    gene_counter = defaultdict(int)
    
    # Check if files exist
    if not os.path.exists(counts_file):
        print("Error: CircRNACount file does not exist:", counts_file)
        return
    
    if not os.path.exists(coords_file):
        print("Error: CircCoordinates file does not exist:", coords_file)
        return
    
    try:
        # Open both files simultaneously
        with open(counts_file, "r") as f_counts, open(coords_file, "r") as f_coords:
            # Skip headers
            f_counts.readline()
            f_coords.readline()
            
            line_num = 0
            # Read both files line-by-line in parallel
            for count_line, coord_line in zip(f_counts, f_coords):
                line_num += 1
                
                # Parse the coordinates line to get gene name from column 4 (index 3)
                coord_parts = coord_line.strip().split("\t")
                
                # Check if we have enough columns
                if len(coord_parts) >= 4:
                    gene_name = coord_parts[3]  # Column 4 (0-indexed: column 3)
                    gene_counter[gene_name] += 1
                else:
                    if verbose:
                        print(f"Warning: Skipping line {line_num} (not enough columns in CircCoordinates)")
        
        if verbose:
            print(f"Processed {line_num} lines from both files")
            print(f"Found {len(gene_counter)} unique genes")
        
        # Calculate total for percentage calculation
        total = sum(gene_counter.values())
        
        print("\nGENE-LEVEL STATISTICS")
        print("Gene\tCount\tPercent")
        
        lines_to_save = []
        # Sort genes by count (descending)
        sorted_genes = sorted(gene_counter.items(), key=lambda x: x[1], reverse=True)
        # Print results (similar format to chromosomal_hotspots)
        for gene_name, count in sorted_genes:
            # Calculate percentage
            percent = 0
            if total > 0:
                percent = (count * 100.0) / total
            rounded_percent = round(percent, 2)
            
            # Print to console
            print(gene_name, end="\t")
            print(count, end="\t")
            print(rounded_percent)
            
            # Build line for saving
            line_text = gene_name + "\t" + str(count) + "\t" + str(rounded_percent)
            lines_to_save.append(line_text)
        # Save output if requested
        if output:
            with open(output, "w") as out:
                out.write("Gene\tCount\tPercent\n")
                for line in lines_to_save:
                    out.write(line + "\n")
            print("Results saved to:", output)
    
    except Exception as e:
        print("Error while processing files:")
        print(e)

# --------------------------------------------------
# Find circRNAs that appear in only one sample- reliability biomarker candidates
# --------------------------------------------------
def sample_specific_biomarkers(data, header, output, verbose):
    if verbose:
        print("Analyzing sample-specific biomarkers...")

    # Sample names come after chr, start, end
    if header and len(header) > 3:
        sample_names = header[3:]
    else:
        sample_names = []

    biomarkers = []

    for item in data:
        counts = item["counts"]
        non_zero = []

        for i in range(len(counts)):
            if counts[i] > 0:
                non_zero.append(i)

        if len(non_zero) == 1:
            idx = non_zero[0]
            sample = "Sample_" + str(idx)
            if idx < len(sample_names):
                sample = sample_names[idx]

            biomarkers.append(
                (item["chr"], item["start"], item["end"], sample, counts[idx])
            )

    print("\nSAMPLE-SPECIFIC BIOMARKERS")
    print("Total found:", len(biomarkers))

    lines_to_save = []

    for b in biomarkers[:100]:
        print(b)
        lines_to_save.append(
            str(b[0]) + "\t" + str(b[1]) + "\t" + str(b[2]) + "\t" + b[3] + "\t" + str(b[4])
        )
    if output:
        with open(output, "w") as out:
            out.write("Chr\tStart\tEnd\tSample\tCount\n")
            for line in lines_to_save:
                out.write(line + "\n")

        print("Results saved to:", output)

def gene_statistics(data, gene_data, output=None, verbose=False):
    if verbose:
        print("Analyzing gene statistics...")

    # mapping genes to circRNAs they contain
    gene_to_circrnas = {}   # gene -> list of (circrna_dict, length)

    # loop over all circRNAs
    for circ in data:
        # find which gene(s) this circRNA overlaps (use the defined utility)
        genes = find_overlapping_genes(
            circ["chr"],
            circ["start"],
            circ["end"],
            gene_data
        )

        circ_len = calculate_length(circ)

        # if we found genes, assign them
        if len(genes) > 0:
            for g in genes:
                if g not in gene_to_circrnas:
                    gene_to_circrnas[g] = []
                gene_to_circrnas[g].append((circ, circ_len))
        else:
            # fallback bucket if nothing matched
            if "Unknown" not in gene_to_circrnas:
                gene_to_circrnas["Unknown"] = []
            gene_to_circrnas["Unknown"].append((circ, circ_len))

    print("\nGENE STATISTICS")
    print("Total genes with circRNAs:", len(gene_to_circrnas))

    # prepare output lines
    output_lines = []
    header = "Gene\tCircRNA_Count\tAvg_Length_BP\tMax_Length_BP\tMin_Length_BP"
    output_lines.append(header)

    stats = []

    # calculate stats per gene
    for gene in gene_to_circrnas:
        entries = gene_to_circrnas[gene]
        count = len(entries)

        lengths = []
        for item in entries:
            lengths.append(item[1])

        # basic stats (written out for clarity)
        if count > 0:
            avg_len = sum(lengths) / count
            max_len = max(lengths)
            min_len = min(lengths)
        else:
            avg_len = 0
            max_len = 0
            min_len = 0

        stats.append((gene, count, avg_len, max_len, min_len))

    # sort by number of circRNAs (descending)
    stats.sort(key=lambda x: x[1], reverse=True)

    print("\nGene\tCount\tAvg_Length(BP)\tMax_Length(BP)\tMin_Length(BP)")
    for gene, cnt, avg_l, max_l, min_l in stats[:50]:
        avg_l_rounded = round(avg_l, 2)
        print(gene, cnt, avg_l_rounded, max_l, min_l, sep="\t")
        output_lines.append(
            gene + "\t" +
            str(cnt) + "\t" +
            str(avg_l_rounded) + "\t" +
            str(max_l) + "\t" +
            str(min_l)
        )

    # save results if requested
    if output is not None:
        try:
            out_f = open(output, "w")
            for line in output_lines:
                out_f.write(line + "\n")
            out_f.close()
            print("\nResults saved to:", output)
        except Exception as e:
            print("Could not write output file:")
            print(e)

    return stats

def global_length_statistics(data, output=None, verbose=False):
    if verbose:
        print("Analyzing circRNA lengths...")

    lengths = []

    # collect lengths one by one
    for circ in data:
        circ_len = calculate_length(circ)
        lengths.append(circ_len)

    # sanity check
    if len(lengths) == 0:
        print("No circRNAs found for length analysis")
        return None

    # calculate stats step by step (easier to read than one-liners)
    total = len(lengths)
    avg_len = sum(lengths) / total

    # sorting a copy so we don't accidentally mess up the original list
    sorted_lengths = sorted(lengths)
    middle_index = total // 2
    if total % 2 == 1:
        median_len = sorted_lengths[middle_index]
    else:
        # average two middle values for even-sized list
        median_len = (sorted_lengths[middle_index - 1] + sorted_lengths[middle_index]) / 2

    max_len = max(lengths)
    min_len = min(lengths)

    print("\nGLOBAL LENGTH STATISTICS")
    print("Total circRNAs:", total)
    print("Global average length:", round(avg_len, 2), "BP")
    print("Median length:", median_len, "BP")
    print("Maximum length:", max_len, "BP")
    print("Minimum length:", min_len, "BP")

    # write output file if requested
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
    """Find the longest circRNA for each gene."""
    if verbose:
        print("Finding longest circRNA per gene...")
    
    gene_to_longest = {}
    
    for circrna in data:
        matching_genes = find_overlapping_genes(
            circrna["chr"], circrna["start"], circrna["end"], gene_data  #FIXED: 12 spaces indent (aligned with function name)
        )
        length = calculate_length(circrna)
        
        if matching_genes:
            for gene in matching_genes:
                if gene not in gene_to_longest or length > gene_to_longest[gene][1]:
                    gene_to_longest[gene] = (circrna, length)
        else:
            if "Unknown" not in gene_to_longest or length > gene_to_longest["Unknown"][1]:
                gene_to_longest["Unknown"] = (circrna, length)
    
    # Sort by length (descending)
    sorted_genes = sorted(gene_to_longest.items(), key=lambda x: x[1][1], reverse=True)
    
    print("\nLONGEST CIRCRNA PER GENE")
    print("Gene\tChr\tStart\tEnd\tLength(BP)")
    
    lines_to_save = []
    lines_to_save.append("Gene\tChr\tStart\tEnd\tLength_BP")
    
    for gene_name, (circrna, length) in sorted_genes[:50]:
        print(f"{gene_name}\t{circrna['chr']}\t{circrna['start']}\t{circrna['end']}\t{length}")
        lines_to_save.append(f"{gene_name}\t{circrna['chr']}\t{circrna['start']}\t{circrna['end']}\t{length}")
    
    if sorted_genes:
        longest_gene, (longest_circrna, longest_len) = sorted_genes[0]
        print(f"\nGene with longest circRNA: {longest_gene} ({longest_len} BP)")
        print(f"  Location: {longest_circrna['chr']}:{longest_circrna['start']}-{longest_circrna['end']}")
    
    if output:
        with open(output, "w") as out:
            for line in lines_to_save:
                out.write(line + "\n")
        print(f"Results saved to: {output}")


def process_file(args):
    if args.read:
        if not os.path.exists(args.input):
            print("Error: file does not exist:", args.input)
            return
        with open(args.input, "r") as file:
            line_num = 0
            for line in file:
                line_num += 1
                print(line.strip())
            print(f"Read {line_num} lines")
        return

    # Read the circRNA file
    data, header = read_circrna_file(args.input, args.verbose)
    if data is None:
        return
    
    # Filter backsplicing if requested
    if args.backsplicing:
        alternative_backsplicing(data, args.output, args.verbose)
    
    # Read gene annotation file if provided 
    gene_data = {}
    if args.gene_file:
        gene_data = read_gene_annotation_file(args.gene_file, args.verbose)
    
    if args.hotspots:
        chromosomal_hotspots(data, args.output, args.verbose)
    
    
    if args.biomarkers:
        sample_specific_biomarkers(data, header, args.output, args.verbose)
    
    if args.length_analysis:
        length_analysis(data, args.output, args.verbose)
    
    if args.gene_stats:
        if not args.gene_file:
            print("Warning: --gene-stats requires --gene-file")
        else:
            gene_statistics(data, gene_data, args.output, args.verbose)
    
    if args.longest_per_gene:
        if not args.gene_file:
            print("Warning: --longest-per-gene requires --gene-file")
        else:
            longest_circrna_per_gene(data, gene_data, args.output, args.verbose)
    
    if args.gene_counts: # Level with the previous 'if'
        if not args.gene_file:
            print("Warning: --gene-counts requires --annotation (CircCoordinates file)")
        else:
            gene_level_statistics(args.input, args.gene_file, args.output, args.verbose)
    
    if not (args.hotspots or args.backsplicing or args.biomarkers or 
            args.length_analysis or args.gene_stats or args.longest_per_gene or args.gene_counts):
        print("File loaded successfully, but no analysis was selected.")
        print("Use --help to see available analyses.")


def process_multiple_files(args):
    """Process multiple circRNA files."""
    if not args.inputs:
        print("Error: --inputs requires at least one file")
        return
    
    all_data = []
    all_headers = []
    
    for input_file in args.inputs:
        if args.verbose:
            print(f"\nProcessing file: {input_file}")
        data, header = read_circrna_file(input_file, args.verbose)
        if data:
            all_data.extend(data)
            if header and not all_headers:
                all_headers = header  # Use first header as template
    
    if not all_data:
        print("Error: No data could be loaded from input files")
        return
    
    if args.verbose:
        print(f"\nTotal circRNAs from all files: {len(all_data)}")
    
    # Create temporary args object for processing
    class TempArgs:
        pass
    
    temp_args = TempArgs()
    temp_args.verbose = args.verbose
    temp_args.output = args.output
    temp_args.gene_file = args.gene_file
    temp_args.filter_backsplicing = args.backsplicing
    
    # Process combined data
    data = all_data
    header = all_headers
    
    if args.backsplicing:
        data = filter_backsplicing(data, args.verbose)
    
    gene_data = {}
    if args.gene_file:
        gene_data = read_gene_annotation_file(args.gene_file, args.verbose)
    
    if args.hotspots:
        chromosomal_hotspots(data, args.output, args.verbose)
    
    if args.backsplicing:
        alternative_backsplicing(data, args.output, args.verbose)
    
    if args.biomarkers:
        sample_specific_biomarkers(data, header, args.output, args.verbose)
    
    if args.length_analysis:
        length_analysis(data, args.output, args.verbose)
    
    if args.gene_stats:
        if not args.gene_file:
            print("Warning: --gene-stats requires --gene-file")
        else:
            gene_statistics(data, gene_data, args.output, args.verbose)
    
    if args.longest_per_gene:
        if not args.gene_file:
            print("Warning: --longest-per-gene requires --gene-file")
        else:
            longest_circrna_per_gene(data, gene_data, args.output, args.verbose)
    if args.gene_counts:
        if not args.gene_file:
            print("Warning: --gene-counts requires --annotation (CircCoordinates file)")
        else:
            gene_level_statistics(args.input, args.gene_file, args.output, args.verbose)
    


def filter_backsplicing(data, verbose):
    # Just returns data as-is for now so it doesn't crash
    return data

def length_analysis(data, output, verbose):
    # This calls the length function you already wrote
    return global_length_statistics(data, output, verbose)


# Program entry point
def main():
    parser = argparse.ArgumentParser(description="circRNA analysis tool")
    
    # Required input file
    parser.add_argument("input", help="The circRNA count file")
    
    # Analysis Flags (Synchronized with process_file)
    parser.add_argument("--hotspots", action="store_true")
    parser.add_argument("--backsplicing", action="store_true")
    parser.add_argument("--biomarkers", action="store_true")
    parser.add_argument("--genestats", action="store_true")
    parser.add_argument("--length_analysis", action="store_true") # Added
    parser.add_argument("--longest_per_gene", action="store_true") # Added
    parser.add_argument("--gene-counts", dest="gene_counts", action="store_true", 
                        help="Count circRNAs per gene using line-by-line matching with CircCoordinates file")

    parser.add_argument("--read", action="store_true")
    
    # Options (Renamed 'annotation' to 'gene_file' internally to match your logic)
    parser.add_argument("-a", "--annotation", dest="gene_file", help="Gene annotation file")
    parser.add_argument("-o", "--output", help="Output file")
    parser.add_argument("-v", "--verbose", action="store_true")

    args = parser.parse_args()

    # Re-map genestats to match your internal if-statement
    args.gene_stats = args.genestats 

    # Default to read if no analysis selected
    if not (args.hotspots or args.backsplicing or args.biomarkers or 
            args.genestats or args.length_analysis or args.longest_per_gene or args.gene_counts):
        args.read = True

    process_file(args)

    # End of Program entry point


if __name__ == "__main__":
    main()
# End of ArgParse2.py
