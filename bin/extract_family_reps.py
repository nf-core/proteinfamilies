#!/usr/bin/env python

## Originally written by Evangelos Karatzas and released under the MIT license.
## See git repository (https://github.com/nf-core/proteinfamilies) for full license text.
"""
Selects the family representative of each per-family FASTA: the sequence with the highest
`domain_score=` in its header, or the first one if no header has a score.
Writes a MultiQC-compatible metadata CSV and a FASTA of representative sequences.
"""

import sys
import os
import argparse
import csv
import math
import re
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from typing import Sequence

from slice_names import SLICE, open_text

# Written by split_family_hits.py --with_scores
SCORE = re.compile(r"\sdomain_score=(-?[\d.]+)\s*$")


def parse_args(args: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-f",
        "--fasta_folder",
        required=True,
        metavar="FOLDER",
        type=str,
        help="Input folder with amino acid FASTA files.",
    )
    parser.add_argument(
        "-t",
        "--num_threads",
        type=int,
        default=4,
        help="Number of threads to use for parallel processing."
    )
    parser.add_argument(
        "-m",
        "--metadata",
        required=True,
        metavar="FILE",
        type=str,
        help="Output CSV file with family ids, sizes and representative sequences.",
    )
    parser.add_argument(
        "-o",
        "--out_fasta",
        required=True,
        metavar="FILE",
        type=str,
        help="Output FASTA file with representative sequences.",
    )
    parser.add_argument(
        "--name_by_family",
        action="store_true",
        help="Name each representative in the output FASTA after its family, so families sharing a representative stay apart.",
    )
    return parser.parse_args(args)


def representative_region(header: str, length: int) -> str:
    """
    Region of the representative within its source sequence: the slice coordinates in its name,
    or the whole sequence ('1-<length>') when it is not a slice.
    """
    match = SLICE.match(header)
    return f"{match[2]}-{match[3]}" if match else f"1-{length}"


def extract_data(filepath: str) -> tuple[str | None, str | None, int]:
    """
    Extract the representative sequence and total number of entries from a FASTA file.

    Args:
        filepath (str): Path to the FASTA (.faa or .faa.gz) file.

    Returns:
        tuple: (header, sequence, size), where:
            header (str): ID of the representative: the best domain score, else the first sequence.
            sequence (str): Amino acid sequence with gaps and dots removed — the input
                            may be an MSA, so the representative must be ungapped for
                            downstream FASTA use.
            size (int): Total number of sequences in the file.
    """
    header = None
    seq_lines = []
    size = 0
    best = -math.inf
    collecting = False

    with open_text(filepath) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
                size += 1
                match = SCORE.search(line)
                score = float(match[1]) if match else -math.inf
                collecting = header is None or score > best
                if collecting:
                    header, best, seq_lines = line[1:].strip().split()[0], score, []
            elif collecting:
                seq_lines.append(line)

    sequence = "".join(seq_lines).replace("-", "").replace(".", "").upper() if seq_lines else None
    return header, sequence, size


def process_fasta_file(
    filename: str, fasta_folder: str
) -> tuple[str, str, int, int, str, str, str] | None:
    """
    Process a single FASTA file to extract family and representative sequence info.

    Args:
        filename (str): Filename of the FASTA file.
        fasta_folder (str): Directory containing the FASTA files.

    Returns:
        tuple or None: (
            sample name (str),
            family ID (str),
            family size (int),
            representative length (int),
            representative ID (str),
            representative region (str),
            representative sequence (str)
        ), or None if data is incomplete.
    """
    filepath = os.path.join(fasta_folder, filename)
    # Minus '.gz' and the last extension: family IDs may contain dots ('run.v2_1.faa.gz' -> 'run.v2_1')
    family_name = os.path.splitext(filename.removesuffix(".gz"))[0]

    header, sequence, size = extract_data(filepath)
    if header and sequence:
        return (
            family_name,           # Sample Name — same as Family ID so each family is its own MultiQC "sample"
            family_name,           # Family ID
            size,                  # Family size
            len(sequence),         # Representative Length
            header,                # Representative ID
            representative_region(header, len(sequence)),  # Region
            sequence               # Sequence
        )
    return None


def parse_family_metadata(
    fasta_folder: str, num_threads: int, metadata_file: str, out_fasta: str, name_by_family: bool = False
) -> None:
    """
    Process all FASTA files in a folder, in parallel, and write metadata and representative sequences.

    Args:
        fasta_folder (str): Folder containing input FASTA files.
        num_threads (int): Number of threads for parallel processing.
        metadata_file (str): Path to the output CSV metadata file.
        out_fasta (str): Path to the output FASTA file of representative sequences.
        name_by_family (bool): Name each FASTA record after its family instead of the representative.
    """
    all_files = sorted(os.listdir(fasta_folder))

    with ProcessPoolExecutor(max_workers=num_threads) as executor:
        results = list(executor.map(partial(process_fasta_file, fasta_folder=fasta_folder), all_files))

    with open(out_fasta, "w") as fasta_out, open(metadata_file, "w", newline="") as csv_out:
        # MultiQC-specific comment lines that configure the custom table section in the report.
        csv_out.write(
            '# id: "family_metadata"\n'
            '# section_name: "Family Metadata"\n'
            '# description: "Family metadata table containing family ids and sizes along with representative sequences, ids, lengths and regions (start-end within the source sequence)."\n'
            '# format: "csv"\n'
            '# plot_type: "table"\n'
        )
        csv_writer = csv.writer(csv_out, quoting=csv.QUOTE_NONNUMERIC)
        csv_writer.writerow([
            "Sample Name",
            "Family Id",
            "Size",
            "Representative Length",
            "Representative Id",
            "Region",
            "Sequence",
        ])

        for res in results:
            if res:
                sample, fam_id, size, length, rep_id, region, seq = res
                csv_writer.writerow([sample, fam_id, size, length, rep_id, region, seq])
                fasta_out.write(f">{fam_id if name_by_family else rep_id}\n{seq}\n")


def main(args: Sequence[str] | None = None) -> None:
    args = parse_args(args)
    parse_family_metadata(args.fasta_folder, args.num_threads, args.metadata, args.out_fasta, args.name_by_family)


if __name__ == "__main__":
    sys.exit(main())
