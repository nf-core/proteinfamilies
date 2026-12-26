#!/usr/bin/env python

## Originally written by Evangelos Karatzas and released under the MIT license.
## See git repository (https://github.com/nf-core/proteinfamilies) for full license text.
"""
Assigns searched sequences to existing families using hmmsearch domain hits. Sequences whose
domain envelope covers at least --length_threshold of the query HMM, with an independent
E-value of at most --evalue_threshold, are written, cut to that envelope, into per-family FASTA files.
"""

import sys
import argparse
import os
from typing import Sequence
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

from slice_names import cut_hits, open_text, passing_hits


def parse_args(args: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-f",
        "--fasta",
        required=True,
        metavar="FILE",
        type=str,
        help="Searched fasta file, that hits are cut from.",
    )
    parser.add_argument(
        "-d",
        "--domtbl",
        required=True,
        metavar="FILE",
        type=str,
        help="Domain summary annotations result from hmmsearch.",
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
        "-H",
        "--hits",
        required=True,
        metavar="FOLDER",
        type=str,
        help="Name of the output folder with hit fasta files (one file per family, where the filename is the family id).",
    )
    return parser.parse_args(args)


def filter_sequences(domtbl: str, length_threshold: float, evalue_threshold: float) -> dict[str, set[str]]:
    """
    Parse an hmmsearch domain table and return hits passing the length and E-value thresholds.

    Returns a dict of query_name (family ID) → set of "seqname/env_from-env_to" strings.

    Args:
        domtbl (str): Path to the hmmsearch domain table, optionally gzipped.
        length_threshold (float): Minimum envelope coverage ratio relative to query length.
        evalue_threshold (float): Maximum independent E-value of the domain.

    Returns:
        dict[str, set[str]]: Passing hits grouped by family ID.
    """
    results = {}
    with open_text(domtbl) as file:
        for query_name, hit in passing_hits(file, length_threshold, evalue_threshold):
            results.setdefault(query_name, set()).add(hit)
    return results


def parse_fasta(file_path: str) -> dict[str, str]:
    """
    Parse a FASTA file into a dictionary of residues keyed by sequence ID.

    Args:
        file_path (str): Path to a plain-text or gzipped FASTA file.

    Returns:
        dict[str, str]: Parsed sequences indexed by record ID.
    """
    with open_text(file_path) as file:
        return {record.id: str(record.seq) for record in SeqIO.parse(file, "fasta")}


def write_family_fastas(
    results: dict[str, set[str]],
    sequences: dict[str, str],
    output_dir: str,
) -> None:
    """
    Write per-family FASTA files with sequences cropped to their hit envelope.

    One file is written per family, named <family_id>.faa.

    Args:
        results (dict[str, set[str]]): Passing hits grouped by family ID.
        sequences (dict[str, str]): Input sequences keyed by ID.
        output_dir (str): Directory where per-family FASTA files are written.
    """
    os.makedirs(output_dir, exist_ok=True)

    for family, hits in results.items():
        # Sorted, as sets iterate in a per-run order
        family_records = [
            SeqRecord(Seq(residues), id=name, description=family)
            for name, residues in cut_hits(sorted(hits), sequences)
        ]

        # Write the extracted sequences to a FASTA file for the family
        if family_records:
            family_fasta_path = os.path.join(output_dir, f"{family}.faa")
            SeqIO.write(family_records, family_fasta_path, "fasta")
            print(f"Written {len(family_records)} sequences to {family_fasta_path}")


def split_family_hits(fasta: str, domtbl: str, length_threshold: float, evalue_threshold: float, hits: str) -> None:
    """
    Write the hits passing the length and E-value thresholds into per-family FASTA files.

    Args:
        fasta (str): Searched FASTA that hits are cut from.
        domtbl (str): Path to the hmmsearch domain table.
        length_threshold (float): Minimum envelope coverage ratio relative to query length.
        evalue_threshold (float): Maximum independent E-value of the domain.
        hits (str): Output directory for per-family hit FASTA files.
    """
    write_family_fastas(filter_sequences(domtbl, length_threshold, evalue_threshold), parse_fasta(fasta), hits)


def main(args: Sequence[str] | None = None) -> None:
    args = parse_args(args)
    split_family_hits(args.fasta, args.domtbl, args.length_threshold, args.evalue_threshold, args.hits)


if __name__ == "__main__":
    sys.exit(main())
