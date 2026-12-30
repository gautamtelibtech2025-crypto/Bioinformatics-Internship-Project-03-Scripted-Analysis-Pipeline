import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "pipeline.py"


def csv_rows(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


class PipelineTests(unittest.TestCase):
    def test_complete_pipeline_with_partial_windows_and_empty_record(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            source = work / "input.fasta"
            output = work / "out"
            source.write_text(">alpha note\natgcNN\n>beta\nTTR\n>empty\n", encoding="utf-8")
            result = subprocess.run(
                [sys.executable, str(SCRIPT), "--input", str(source),
                 "--output-dir", str(output), "--window-size", "4"],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("ATGCNN\n", (output / "01_normalized.fasta").read_text())
            stats = csv_rows(output / "02_sequence_stats.csv")
            self.assertEqual([(row["sequence_id"], row["length"], row["ambiguous"], row["gc_percent"])
                              for row in stats], [
                                  ("alpha", "6", "2", "33.33"),
                                  ("beta", "3", "1", "0.00"),
                                  ("empty", "0", "0", "0.00"),
                              ])
            windows = csv_rows(output / "03_gc_windows.csv")
            self.assertEqual([(row["sequence_id"], row["start_1based"],
                               row["end_1based"], row["gc_percent"]) for row in windows], [
                                   ("alpha", "1", "4", "50.00"),
                                   ("alpha", "5", "6", "0.00"),
                                   ("beta", "1", "3", "0.00"),
                               ])
            self.assertEqual(sum(int(row["length"]) for row in windows), 9)
            self.assertIn("Overall GC: 22.22%", (output / "04_summary.md").read_text())

    def test_invalid_input_stops_before_analysis(self):
        for contents in (">bad\nATX\n", ">same\nAC\n>same other\nGT\n", "ACGT\n"):
            with self.subTest(contents=contents), tempfile.TemporaryDirectory() as directory:
                work = Path(directory)
                source = work / "bad.fasta"
                source.write_text(contents, encoding="utf-8")
                output = work / "out"
                result = subprocess.run(
                    [sys.executable, str(SCRIPT), "--input", str(source),
                     "--output-dir", str(output)],
                    capture_output=True, text=True, check=False,
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Error:", result.stderr)
                self.assertFalse((output / "04_summary.md").exists())


if __name__ == "__main__":
    unittest.main()
