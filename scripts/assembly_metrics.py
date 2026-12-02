"""Recalculate basic FASTA assembly metrics from the coursework outputs.

These are post-hoc statistics of committed FASTA files, not a rerun of Platanus.
Uses only the Python standard library.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path


DEFAULT_FILES = (
    "data/Poil_contig.fa",
    "data/Poil_scaffold.fa",
    "data/Poil_gapClosed.fa",
    "data/longest_scaffold.fna",
    "data/longest_scaffold_gapclosed.fna",
)


def analyze_fasta(path: Path) -> dict:
    """Stream FASTA records and calculate sequence lengths and base composition."""
    if not path.is_file():
        raise FileNotFoundError(path)
    lengths: list[int] = []
    bases = {base: 0 for base in "ACGTN"}
    other = 0
    current_length = 0
    in_record = False
    with path.open(encoding="ascii") as handle:
        for line_number, raw in enumerate(handle, start=1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if in_record:
                    if current_length == 0:
                        raise ValueError(f"Empty FASTA record in {path} at line {line_number}")
                    lengths.append(current_length)
                in_record = True
                current_length = 0
                continue
            if not in_record:
                raise ValueError(f"FASTA sequence before header in {path} at line {line_number}")
            sequence = line.upper()
            current_length += len(sequence)
            for base in "ACGTN":
                bases[base] += sequence.count(base)
            other += len(sequence) - sum(sequence.count(base) for base in "ACGTN")
    if not in_record or current_length == 0:
        raise ValueError(f"No valid nonempty FASTA records in {path}")
    lengths.append(current_length)

    ordered = sorted(lengths, reverse=True)
    total = sum(ordered)
    target = total / 2
    cumulative = 0
    n50 = l50 = None
    for index, length in enumerate(ordered, start=1):
        cumulative += length
        if cumulative >= target:
            n50, l50 = length, index
            break

    acgt = sum(bases[base] for base in "ACGT")
    return {
        "sequence_count": len(ordered),
        "total_bases": total,
        "longest_sequence_bases": ordered[0],
        "shortest_sequence_bases": ordered[-1],
        "n50_bases": n50,
        "l50_sequences": l50,
        "n_bases": bases["N"],
        "n_fraction": bases["N"] / total,
        "gc_percent_excluding_N_and_other": (
            round(100 * (bases["G"] + bases["C"]) / acgt, 4) if acgt else None
        ),
        "other_iupac_bases": other,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="*", default=[Path(name) for name in DEFAULT_FILES], type=Path)
    parser.add_argument("--output", default=Path("reports/assembly_metrics.json"), type=Path)
    args = parser.parse_args()
    output = {
        "source": "FASTA files committed from original 2023 bioinformatics coursework",
        "scope": "Post-hoc basic assembly statistics; read trimming, assembly and gap closing not rerun",
        "definition": "N50 is the sequence length at which cumulative sorted lengths reach 50% of total bases; GC% excludes N and other IUPAC symbols",
        "files": {str(path): analyze_fasta(path) for path in args.files},
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("FASTA metrics recalculated:")
    for filename, values in output["files"].items():
        print(
            f"  {filename}: n={values['sequence_count']}, "
            f"total={values['total_bases']}, N50={values['n50_bases']}, "
            f"GC%={values['gc_percent_excluding_N_and_other']}, "
            f"N bases={values['n_bases']}"
        )


if __name__ == "__main__":
    main()
