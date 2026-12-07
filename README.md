# Bacterial Sequence Analysis Using Biopython

## Overview

This project implements a bioinformatics workflow using Python and Biopython to analyze artificial bacterial DNA sequences and investigate their relationship to a reference gene.

The program processes five artificial bacterial isolate sequences and one reference sequence using computational sequence-analysis techniques.

**Note:** All sequences are artificial teaching sequences. They do not represent actual clinical isolates and cannot be used to establish pathogenicity or clinical risk.

## Features

- **FASTA Processing:** Reads DNA sequences using Biopython's SeqIO module.
- **Sequence Characterization:** Calculates sequence length, nucleotide composition, and GC percentage.
- **DNA Processing:** Generates complementary DNA and reverse complements.
- **Transcription and Translation:** Converts DNA into RNA and translates nucleotide sequences into amino acid sequences.
- **Molecular Marker Detection:** Searches for the hypothetical GGTGGT nucleotide motif and identifies its positions and frequency.
- **Pairwise Sequence Alignment:** Compares each isolate against a reference sequence using Biopython's PairwiseAligner.

## Technologies

- Python
- Biopython
- FASTA sequence format
- Pairwise sequence alignment

## Dataset

The project contains five artificial bacterial isolate sequences and one reference gene sequence.

## Scientific Scope

This project demonstrates introductory bioinformatics techniques, including nucleotide composition analysis, DNA transcription, protein translation, motif detection, and pairwise sequence alignment.

The hypothetical molecular marker is used exclusively for educational purposes. Its presence does not establish pathogenicity.

## Author

Bioinformatics learning project.
