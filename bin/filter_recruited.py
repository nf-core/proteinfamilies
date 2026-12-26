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
from typing import Sequence
from Bio import SeqIO

from slice_names import cut_hits, open_text, passing_hits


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

    Returns a list of "seqname/env_from-env_to" strings.

    Args:
        domtbl (str): Path to the gzipped hmmsearch domain table.
        length_threshold (float): Minimum envelope coverage ratio relative to query length.
        evalue_threshold (float): Maximum independent E-value of the domain.

    Returns:
        list[str]: Passing hits encoded as ``seqname/env_from-env_to``.
    """
    with gzip.open(domtbl, "rt", encoding="utf-8") as file:
        return [hit for _, hit in passing_hits(file, length_threshold, evalue_threshold)]


def extract_fasta_subset(filtered_sequences: list[str], fasta: str, out_fasta: str) -> None:
    """
    Write a gzipped FASTA of sequences cropped to their hit envelope coordinates.

    If no sequences passed the threshold, the output file is not created.

    Args:
        filtered_sequences (list[str]): Passing hits encoded as
            ``seqname/env_from-env_to``.
        fasta (str): Input FASTA containing all candidate sequences.
        out_fasta (str): Output path for the gzipped FASTA subset.
    """
    if filtered_sequences:
        with open_text(fasta) as in_fasta:
            fasta_dict = {record.id: str(record.seq) for record in SeqIO.parse(in_fasta, "fasta")}

        with gzip.open(out_fasta, "wt") as out_file:
            for name, residues in cut_hits(filtered_sequences, fasta_dict):
                out_file.write(f">{name}\n{residues}\n")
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
