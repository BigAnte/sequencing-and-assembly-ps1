import matplotlib.pyplot as plt

# -----------------------------
# Parameters (easy to change)
# -----------------------------
READ_FILE = "seqReadFile2023.txt"
OUTPUT_FASTA = "lastname_firstname_ps1.fasta"
K = 15  # overlap length


# -----------------------------
# Helper functions
# -----------------------------
def read_reads(filename):
    """Read sequencing reads from a text file (one read per line)."""
    with open(filename, "r") as f:
        return [line.strip() for line in f if line.strip()]


def overlap(a, b, k):
    """
    Return overlap length if suffix of a matches prefix of b
    with at least k characters, otherwise 0.
    """
    max_len = min(len(a), len(b))
    for i in range(max_len, k - 1, -1):
        if a[-i:] == b[:i]:
            return i
    return 0


# -----------------------------
# Core assembly function
# -----------------------------
def assemble_reads(reads, k):
    """
    Assemble reads into contigs using greedy overlap assembly.
    Returns a list of contigs.
    """
    contigs = reads.copy()
    merged = True

    while merged:
        merged = False
        new_contigs = []

        while contigs:
            current = contigs.pop(0)
            merged_this_round = False

            for i, other in enumerate(contigs):
                ov = overlap(current, other, k)
                if ov >= k:
                    current = current + other[ov:]
                    contigs.pop(i)
                    merged = True
                    merged_this_round = True
                    break

            new_contigs.append(current)

        contigs = new_contigs

    return contigs


# -----------------------------
# Read depth calculation
# -----------------------------
def calculate_read_depth(contig, reads):
    """Calculate read depth at each position of a contig."""
    depth = [0] * len(contig)

    for read in reads:
        start = contig.find(read)
        if start != -1:
            for i in range(len(read)):
                depth[start + i] += 1

    return depth


# -----------------------------
# FASTA writer
# -----------------------------
def write_fasta(contigs, filename):
    """Write contigs to a FASTA file."""
    with open(filename, "w") as f:
        for i, contig in enumerate(contigs):
            f.write(f">Contig{i}\n")
            f.write(contig + "\n")


# -----------------------------
# Main workflow
# -----------------------------
def main():
    print(f"\nAssembly run with k = {K}")
    print("-" * 30)

    reads = read_reads(READ_FILE)
    contigs = assemble_reads(reads, K)

    # Write FASTA output
    write_fasta(contigs, OUTPUT_FASTA)

    # Structural metrics
    num_reads = len(reads)
    num_contigs = len(contigs)
    contig_lengths = [len(c) for c in contigs]

    longest_contig_length = max(contig_lengths)
    shortest_contig_length = min(contig_lengths)
    average_contig_length = sum(contig_lengths) / num_contigs

    merges_occurred = num_contigs < num_reads

    # Clean summary output (REPORT-READY)
    print("Assembly summary:")
    print(f"Number of reads: {num_reads}")
    print(f"Number of contigs: {num_contigs}")
    print(f"Longest contig length: {longest_contig_length} bp")
    print(f"Shortest contig length: {shortest_contig_length} bp")
    print(f"Average contig length: {average_contig_length:.2f} bp")
    print(f"Merges occurred: {'Yes' if merges_occurred else 'No'}")

    # Select longest contig for visualization
    longest_contig = max(contigs, key=len)
    depth = calculate_read_depth(longest_contig, reads)

    # -----------------------------
    # Visualization (line chart)
    # -----------------------------
    plt.figure(figsize=(10, 4))
    plt.plot(range(1, len(depth) + 1), depth)
    plt.xlabel("Position along contig")
    plt.ylabel("Read depth")
    plt.title("Read depth across longest contig")
    plt.tight_layout()
    plt.show()


# -----------------------------
# Run script
# -----------------------------
if __name__ == "__main__":
    main()
