#!/usr/bin/env python

## Originally written by Evangelos Karatzas and released under the MIT license.
## See git repository (https://github.com/nf-core/proteinfamilies) for full license text.
"""
Filters sequences recruited by a single-cluster hmmsearch to those whose domain envelope
covers at least --length_threshold of the query HMM length, with an independent
E-value of at most --evalue_threshold. Outputs a gzipped FASTA with subsequences cropped to the
hit envelope coordinates.
"""

import sys
import argparse
import gzip
import re
from typing import Sequence
from Bio import SeqIO


def parse_args(args: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-d",
        "--domtbl",
        required=True,
        metavar="FILE",
        type=str,
        help="Domain summary annotations result from hmmsearch.",
    )
    parser.add_argument(
        "-f",
        "--fasta",
        required=True,
        metavar="FILE",
        type=str,
        help="Input fasta file containing all protein names with their amino acid sequence for mapping.",
    )
    parser.add_argument(
        "-l",
        "--length_threshold",
        required=True,
        metavar="FLOAT",
        type=float,
        help="Minimum length percentage threshold of annotated domain (env) against query to keep.",
    )
    parser.add_argument(
        "-e",
        "--evalue_threshold",
        required=True,
        metavar="FLOAT",
        type=float,
        help="Maximum independent E-value of a domain to keep.",
    )
    parser.add_argument(
        "-o",
        "--out_fasta",
        required=True,
        metavar="FILE",
        type=str,
        help="Name of the output fasta file with the fasta converted sequences (no gaps).",
    )
    return parser.parse_args(args)


def filter_sequences(domtbl: str, length_threshold: float, evalue_threshold: float) -> list[str]:
    """
    Parse a gzipped hmmsearch domain table and return hits passing the length and E-value thresholds.

    The envelope region (cols 19–20) must cover at least length_threshold × qlen (col 5),
    and the i-Evalue (col 12) must be at most evalue_threshold: hmmsearch -E tests only the whole sequence.
    Returns a list of "seqname/env_from-env_to" strings.

    Args:
        domtbl (str): Path to the gzipped hmmsearch domain table.
        length_threshold (float): Minimum envelope coverage ratio relative to query length.
        evalue_threshold (float): Maximum independent E-value of the domain.

    Returns:
        list[str]: Passing hits encoded as ``seqname/env_from-env_to``.
    """
    filtered_sequences = []

    with gzip.open(domtbl, "rt", encoding="utf-8") as file:
        for line in file:
            if line.startswith("#"):
                continue  # Skip comments

            columns = line.split()
            try:
                qlen = float(columns[5])
                env_from = int(columns[19])
                env_to = int(columns[20])
                env_length = env_to - env_from + 1

                if env_length >= length_threshold * qlen and float(columns[12]) <= evalue_threshold:
                    sequence_name = columns[0]

                    filtered_sequences.append(f"{sequence_name}/{env_from}-{env_to}")
            except (IndexError, ValueError):
                continue  # Skip malformed lines

    return filtered_sequences


def validate_and_parse_hit_name(hit: str) -> tuple[str, int, int]:
    """
    Validates and parses a hit string.
    The hit must contain a string, at least one '/', and a valid range (integer-integer) after the last '/'.

    Args:
        hit (str): The hit string to validate and parse.

    Returns:
        tuple[str, int, int]: Parsed sequence name and envelope coordinates.

    Raises:
        ValueError: If the hit is invalid.
    """
    # Define the regex pattern
    pattern = r"^(.*)/(\d+)-(\d+)$"

    # Match the pattern
    match = re.match(pattern, hit)
    if not match:
        raise ValueError(f"Skipping hit with invalid format: {hit}.")

    # Extract components
    sequence_name = match.group(1)  # Everything before the last '/'
    env_from = int(match.group(2))  # First integer in the range
    env_to = int(match.group(3))    # Second integer in the range

    return sequence_name, env_from, env_to


def slice_name(name: str, start: int, end: int) -> str:
    """
    Name a slice `name/start-end`. A name that already holds a `/s-e` range is itself a slice,
    so the new range is given in its parent's coordinates: `seq/10-200` [3, 180] -> `seq/12-189`.
    """
    match = re.match(r"^(.*)/(\d+)-(\d+)$", name)
    if match:
        offset = int(match.group(2)) - 1
        return f"{match.group(1)}/{start + offset}-{end + offset}"
    return f"{name}/{start}-{end}"


def extract_fasta_subset(filtered_sequences: list[str], fasta: str, out_fasta: str) -> None:
    """
    Write a gzipped FASTA of sequences cropped to their hit envelope coordinates.

    Coordinates are 1-based (HMMER convention), converted to 0-based for slicing.
    If the extracted range spans the full sequence, the ID omits the /from-to suffix.
    If no sequences passed the threshold, the output file is not created.

    Args:
        filtered_sequences (list[str]): Passing hits encoded as
            ``seqname/env_from-env_to``.
        fasta (str): Input FASTA containing all candidate sequences.
        out_fasta (str): Output path for the gzipped FASTA subset.
    """
    if filtered_sequences:
        open_func = gzip.open if fasta.endswith(".gz") else open
        with open_func(fasta, "rt") as in_fasta:
            fasta_dict = {record.id: str(record.seq) for record in SeqIO.parse(in_fasta, "fasta")}

        written = set()
        with gzip.open(out_fasta, "wt") as out_file:
            for filtered_sequence in filtered_sequences:
                try:
                    sequence_name, env_from, env_to = validate_and_parse_hit_name(filtered_sequence)

                    # Get the original sequence
                    original_record = fasta_dict[sequence_name]

                    # Extract the specific range (adjust indices for 0-based indexing)
                    extracted_seq = original_record[env_from-1:env_to]

                    # Determine the new sequence ID
                    if len(extracted_seq) == len(original_record):
                        new_id = sequence_name  # Omit range if full-length
                    else:
                        new_id = slice_name(sequence_name, env_from, env_to)

                    # Overlapping slices of one protein can give the same parent-coordinate
                    # name, which means the same residues: keep one
                    if new_id in written:
                        continue
                    written.add(new_id)

                    out_file.write(f">{new_id}\n{extracted_seq}\n")
                except KeyError:
                    print(f"Sequence {sequence_name} not found in the input FASTA.", file=sys.stderr)
                except ValueError as e:
                    print(e, file=sys.stderr)
    else:
        print("No filtered sequences remained to write out. Skipping out_fasta file creation.")


def filter_recruited(domtbl: str, fasta: str, length_threshold: float, evalue_threshold: float, out_fasta: str) -> None:
    """
    Filter recruited sequences and write the cropped FASTA subset.

    Args:
        domtbl (str): Path to the gzipped hmmsearch domain table.
        fasta (str): Input FASTA containing all candidate sequences.
        length_threshold (float): Minimum envelope coverage ratio relative to query length.
        evalue_threshold (float): Maximum independent E-value of the domain.
        out_fasta (str): Output path for the gzipped FASTA subset.
    """
    filtered_sequences = filter_sequences(domtbl, length_threshold, evalue_threshold)
    extract_fasta_subset(filtered_sequences, fasta, out_fasta)


def main(args: Sequence[str] | None = None) -> None:
    args = parse_args(args)
    filter_recruited(args.domtbl, args.fasta, args.length_threshold, args.evalue_threshold, args.out_fasta)


if __name__ == "__main__":
    sys.exit(main())
