"""Run a reproducible, four-step DNA FASTA analysis pipeline."""

import argparse
import csv
import sys
from pathlib import Path


# Pipeline parameters: edit these defaults here or override paths/window on the CLI.
PROJECT_DIR = Path(__file__).resolve().parent
INPUT_FASTA = PROJECT_DIR / "data" / "public_mitochondria.fasta"
OUTPUT_DIR = PROJECT_DIR / "results"
WINDOW_SIZE = 500
FASTA_LINE_WIDTH = 70
ALLOWED_BASES = set("ACGTRYSWKMBDHVN")
STATS_FIELDS = ("sequence_id", "length", "A", "T", "G", "C", "ambiguous", "gc_percent")
WINDOW_FIELDS = ("sequence_id", "start_1based", "end_1based", "length", "gc_percent")


def read_fasta(path):
    """Read every FASTA record and validate IUPAC DNA symbols."""
    records = []
    header = None
    sequence_parts = []
    with path.open("r", encoding="utf-8-sig") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(sequence_parts)))
                header = line[1:].strip()
                if not header:
                    raise ValueError(f"Line {line_number}: empty FASTA header")
                sequence_parts = []
                continue
            if header is None:
                raise ValueError(f"Line {line_number}: sequence before FASTA header")
            sequence = line.upper()
            invalid = set(sequence) - ALLOWED_BASES
            if invalid:
                raise ValueError(f"Line {line_number}: invalid DNA character(s): {''.join(sorted(invalid))}")
            sequence_parts.append(sequence)
    if header is not None:
        records.append((header, "".join(sequence_parts)))
    if not records:
        raise ValueError("FASTA file contains no records")
    ids = [header.split()[0] for header, _ in records]
    if len(ids) != len(set(ids)):
        raise ValueError("FASTA file contains duplicate sequence IDs")
    return records


def gc_percent(sequence):
    """Use every nucleotide, including ambiguous bases, in the denominator."""
    return 100 * (sequence.count("G") + sequence.count("C")) / len(sequence) if sequence else 0.0


def normalize_fasta(source, destination):
    """Step 1: save validated, uppercase FASTA with consistent wrapping."""
    records = read_fasta(source)
    with destination.open("w", encoding="utf-8", newline="\n") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n")
            for start in range(0, len(sequence), FASTA_LINE_WIDTH):
                handle.write(sequence[start:start + FASTA_LINE_WIDTH] + "\n")
    return len(records)


def write_stats(normalized_fasta, destination):
    """Step 2: count bases and GC content from the saved FASTA."""
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=STATS_FIELDS)
        writer.writeheader()
        for header, sequence in read_fasta(normalized_fasta):
            counts = {base: sequence.count(base) for base in "ATGC"}
            writer.writerow({
                "sequence_id": header.split()[0],
                "length": len(sequence),
                **counts,
                "ambiguous": len(sequence) - sum(counts.values()),
                "gc_percent": f"{gc_percent(sequence):.2f}",
            })


def write_windows(normalized_fasta, destination, window_size):
    """Step 3: save non-overlapping GC windows, including a short final window."""
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=WINDOW_FIELDS)
        writer.writeheader()
        for header, sequence in read_fasta(normalized_fasta):
            for start in range(0, len(sequence), window_size):
                window = sequence[start:start + window_size]
                writer.writerow({
                    "sequence_id": header.split()[0],
                    "start_1based": start + 1,
                    "end_1based": start + len(window),
                    "length": len(window),
                    "gc_percent": f"{gc_percent(window):.2f}",
                })


def read_csv(path):
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def write_summary(stats_csv, windows_csv, destination, window_size):
    """Step 4: summarize both saved CSV intermediates."""
    stats = read_csv(stats_csv)
    windows = read_csv(windows_csv)
    total_bases = sum(int(row["length"]) for row in stats)
    total_gc = sum(int(row["G"]) + int(row["C"]) for row in stats)
    ambiguous = sum(int(row["ambiguous"]) for row in stats)
    overall_gc = 100 * total_gc / total_bases if total_bases else 0.0
    lines = [
        "# DNA analysis summary", "",
        f"- Sequences: {len(stats)}",
        f"- Total bases: {total_bases}",
        f"- Ambiguous bases: {ambiguous}",
        f"- Overall GC: {overall_gc:.2f}%",
        f"- Window size: {window_size} bases (non-overlapping; final partial window kept)",
        f"- GC windows: {len(windows)}", "",
        "Overall GC uses the combined G and C counts divided by combined sequence length.",
        "Ambiguous bases remain in the denominator. Empty sequences have 0.00% GC.", "",
        "## Per-sequence results", "",
        "| ID | Length | GC % | Ambiguous bases |",
        "| --- | ---: | ---: | ---: |",
    ]
    for row in stats:
        lines.append(
            f"| {row['sequence_id']} | {row['length']} | {row['gc_percent']} | {row['ambiguous']} |"
        )
    destination.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_pipeline(source, output_dir, window_size):
    if window_size <= 0:
        raise ValueError("window size must be a positive integer")
    output_dir.mkdir(parents=True, exist_ok=True)
    normalized = output_dir / "01_normalized.fasta"
    stats = output_dir / "02_sequence_stats.csv"
    windows = output_dir / "03_gc_windows.csv"
    summary = output_dir / "04_summary.md"
    count = normalize_fasta(source, normalized)
    write_stats(normalized, stats)
    write_windows(normalized, windows, window_size)
    write_summary(stats, windows, summary, window_size)
    return count, (normalized, stats, windows, summary)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=INPUT_FASTA, help="input DNA FASTA")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR, help="output directory")
    parser.add_argument("--window-size", type=int, default=WINDOW_SIZE, help="bases per GC window")
    args = parser.parse_args(argv)
    try:
        count, files = run_pipeline(args.input, args.output_dir, args.window_size)
    except (OSError, UnicodeError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    print(f"Processed {count} sequence(s). Files kept:")
    for path in files:
        print(f"  {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
