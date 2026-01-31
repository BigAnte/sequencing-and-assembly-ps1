
## Problem Set 1: Sequencing and Assembly

## Overview  
This project implements an overlap-based genome assembly pipeline to reconstruct contiguous DNA sequences (contigs) from short sequencing reads. The work addresses all tasks specified in *Problem Set 1: Sequencing and Assembly*, including read assembly, read depth analysis, visualization of sequencing coverage, and evaluation of the effect of changing the overlap parameter (*k*).
---

## Files Included

- **lastname_firstname_ps1.py**  
  Python script that:
  - Reads short sequencing reads from `seqReadFile2023.txt`
  - Assembles reads into contigs using an overlap-based greedy algorithm
  - Writes assembled contigs to a FASTA file
  - Calculates read depth across contigs
  - Generates a read depth line chart
  - Prints assembly summary statistics

- **lastname_firstname_ps1.fasta**  
  FASTA file containing the assembled contigs produced using the baseline overlap parameter (*k* = 10). Each contig is assigned a unique numerical identifier (e.g. Contig0, Contig1).


- **seqReadFile2023.txt**  
  Input file containing short sequencing reads (one read per line), provided as part of the assignment.

---

## Requirements

- Python 3.x  
- Required Python library:
  - `matplotlib`

No external bioinformatics libraries are required.

---

## How to Run the Code

1. Ensure `seqReadFile2023.txt` is in the same directory as `lastname_firstname_ps1.py`.
2. Open the Python script and set the overlap parameter (*k*) if required:
   ```python
   K = 10
