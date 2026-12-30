# Bioinformatics Internship Project 03: Scripted Analysis Pipeline

One command runs a complete DNA FASTA analysis. The input public dataset is included, so a clean checkout needs only Python 3.9 or later. No packages, internet connection, or manual copying of sequence data are needed to run the pipeline.

## Run from a clean checkout

```sh
git clone https://github.com/gautamtelibtech2025-crypto/Bioinformatics-Internship-Project-03-Scripted-Analysis-Pipeline.git
cd Bioinformatics-Internship-Project-03-Scripted-Analysis-Pipeline
python pipeline.py
```

If your system names Python `python3`, use that instead. The command prints the paths of all four files it creates in `results/`. The repository also includes the output from the supplied public dataset for inspection.

## Pipeline steps

`pipeline.py` executes these steps in order, reading the saved intermediates at later steps:

1. Read and validate `data/public_mitochondria.fasta`; write uppercase, consistently wrapped `results/01_normalized.fasta`.
2. Read `01_normalized.fasta`; write each record's length, A/T/G/C counts, ambiguous-base count, and GC percentage to `results/02_sequence_stats.csv`.
3. Read `01_normalized.fasta`; write non-overlapping GC windows to `results/03_gc_windows.csv`.
4. Read **both CSV files**; write combined totals and per-sequence results to `results/04_summary.md`.

The four output files are kept. Rerunning the command regenerates them from the FASTA file.

## Parameters and method

All defaults are together at the top of `pipeline.py`: `INPUT_FASTA`, `OUTPUT_DIR`, `WINDOW_SIZE` (500 bases), `FASTA_LINE_WIDTH`, and `ALLOWED_BASES`. You can also override the input, output directory, or window size without editing the script:

```sh
python pipeline.py --input path/to/other.fasta --output-dir my_results --window-size 200
```

FASTA headers start with `>`; the first word is the sequence ID. Multiple records and lowercase DNA are accepted. The script validates the IUPAC DNA alphabet (`A C G T R Y S W K M B D H V N`) and reports malformed input or duplicate IDs. Empty records are retained.

GC percentage is **(G + C) / sequence length × 100**, displayed to two decimals. Ambiguous bases such as `N` are included in length but do not count as G or C. Empty records have `0.00%` GC. Each GC window includes at most 500 bases by default; a shorter final window is kept. Overall GC is calculated from combined counts and lengths, not by averaging displayed per-record percentages.

## Dataset and actual output

The included FASTA contains two public NCBI Nucleotide records:

- [NC_012920.1 — *Homo sapiens* mitochondrion](https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1)
- [NC_001643.1 — *Pan troglodytes* mitochondrion](https://www.ncbi.nlm.nih.gov/nuccore/NC_001643.1)

They were downloaded together using [NCBI EFetch](https://www.ncbi.nlm.nih.gov/books/NBK25499/) from:

```text
https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_012920.1%2CNC_001643.1&rettype=fasta&retmode=text
```

The supplied FASTA SHA-256 is `E6DFFCC4E4FAB6A86F8D3687EE595F66E00AC1F1D9A78BA66D1BE0579B86C609`. The committed run produced **2 sequences**, **33,123 bases**, **1 ambiguous base**, **68 GC windows**, and **44.02% overall GC**. The per-sequence CSV starts:

```csv
sequence_id,length,A,T,G,C,ambiguous,gc_percent
NC_012920.1,16569,5124,4094,2169,5181,1,44.36
NC_001643.1,16554,5154,4168,2133,5099,0,43.69
```

## Files and checks

| File | Purpose |
| --- | --- |
| `pipeline.py` | All four analysis steps and command-line entry point |
| `data/public_mitochondria.fasta` | Included public input dataset |
| `results/01_normalized.fasta` | Validated intermediate FASTA |
| `results/02_sequence_stats.csv` | Per-sequence intermediate table |
| `results/03_gc_windows.csv` | GC window intermediate table |
| `results/04_summary.md` | Final human-readable report |
| `tests/test_pipeline.py` | End-to-end and invalid-input checks |

Run the tests with:

```sh
python -m unittest discover -s tests -v
```

The tests check lowercase and ambiguous bases, empty records, partial windows, totals, and clear errors for invalid FASTA input.
