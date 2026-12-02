"""Unit tests for assembly metrics on small, fully specified FASTA files."""
from pathlib import Path
import sys
import tempfile
import subprocess
import json
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from assembly_metrics import analyze_fasta


class FastaMetricsTests(unittest.TestCase):
    def test_n50_and_gc_ignore_unknown_bases(self):
        with tempfile.TemporaryDirectory() as folder:
            f = Path(folder) / "sequences.fa"
            f.write_text(">a\nACGTACGTNN\n>b\nGCGCA\n>c\nAAAAA\n")
            result = analyze_fasta(f)
            self.assertEqual(result["sequence_count"], 3)
            self.assertEqual(result["total_bases"], 20)
            self.assertEqual(result["longest_sequence_bases"], 10)
            self.assertEqual(result["n50_bases"], 10)
            self.assertEqual(result["l50_sequences"], 1)
            self.assertEqual(result["n_bases"], 2)
            self.assertAlmostEqual(result["n_fraction"], 0.10)
            self.assertAlmostEqual(result["gc_percent_excluding_N_and_other"], 44.4444, places=4)

    def test_lowercase_and_iupac(self):
        with tempfile.TemporaryDirectory() as folder:
            f = Path(folder) / "sequences.fa"
            f.write_text(">first\nacgtnr\n>second\nAAAA\n")
            result = analyze_fasta(f)
            self.assertEqual(result["other_iupac_bases"], 1)
            self.assertEqual(result["n_bases"], 1)
            self.assertEqual(result["n50_bases"], 6)

    def test_cli_writes_metrics_json(self):
        with tempfile.TemporaryDirectory() as folder:
            fasta = Path(folder) / "toy.fa"
            output = Path(folder) / "metrics.json"
            fasta.write_text(chr(10).join([">toy", "ACGTN", ""]))
            subprocess.run([
                sys.executable,
                str(Path(__file__).resolve().parents[1] / "scripts" / "assembly_metrics.py"),
                str(fasta), "--output", str(output)
            ], check=True, capture_output=True, text=True)
            payload = json.loads(output.read_text())
            self.assertEqual(payload["files"][str(fasta)]["total_bases"], 5)

    def test_malformed_input_is_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            f = Path(folder) / "bad.fa"
            f.write_text("ACGT\n>example\nCC\n")
            with self.assertRaises(ValueError):
                analyze_fasta(f)


if __name__ == "__main__":
    unittest.main()
