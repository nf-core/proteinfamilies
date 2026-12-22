#!/usr/bin/env python

## Originally written by Evangelos Karatzas and released under the MIT license.
## See git repository (https://github.com/nf-core/proteinfamilies) for full license text.
"""
Reduces sequence redundancy within a family by retaining only the cluster representative
(col 0) from each MMSeqs2 clustering TSV row, keeping one canonical sequence per
similarity group. All clusters are kept regardless of size.
"""

import sys
import gzip
import argparse
from typing import Sequence
from Bio import SeqIO


def parse_args(args: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-c",
        "--clustering",
        required=True,
        metavar="FILE",
        type=str,
        help="TSV clustering file input.",
    )
    parser.add_argument(
        "-s",
        "--sequences",
        required=True,
        metavar="FILE",
        type=str,
        help="Initial sequences FASTA file.",
    )
    parser.add_argument(
        "-o",
        "--out_fasta",
        required=True,
        metavar="FILE",
        type=str,
        help="Name of the output fasta file with family representative sequences.",
    )
    return parser.parse_args(args)


def read_names(line: str) -> list[str]:
    """
    Return the representative and member names of a clustering TSV row, i.e. the first
    word of each column, as in the FASTA.
    """
    line = line.rstrip("\n")
    if line.startswith('"') and '"\t"' in line:
        # whole headers in quotes (--full-header); they can hold tabs and quotes themselves
        headers = line[1:-1].split('"\t"')
    else:
        headers = line.split("\t")
    return [header.split()[0] for header in headers]


def extract_rep_sequences(clustering: str, sequences: str, out_fasta: str) -> None:
    """
    Filter a FASTA to keep only the cluster representative (col 0) from each row of an
    MMSeqs2 clustering TSV, retaining one canonical sequence per similarity group. Unlike
    chunk_clusters.py, no minimum cluster size is applied — singletons are also retained.

    Args:
        clustering (str): MMSeqs2 clustering TSV file.
        sequences (str): Input FASTA containing all original sequences.
        out_fasta (str): Output FASTA path for retained representatives.
    """
    # Read the clustering file and extract unique values from column 0 (representatives)
    unique_representatives = set()
    with open(clustering, "r") as tsv_file:
        for line in tsv_file:
            if line.strip():  # Ensure the row is not empty
                unique_representatives.add(read_names(line)[0])

    # Read the sequences file and filter for representatives
    matching_records = []
    with (
        gzip.open(sequences, "rt")
        if sequences.endswith(".gz")
        else open(sequences, "r")
    ) as fasta_file:
        for record in SeqIO.parse(fasta_file, "fasta"):
            if record.id in unique_representatives:
                matching_records.append(record)

    # The clusters come from this FASTA, so a missing representative means that the names do not match
    missing = sorted(unique_representatives - {record.id for record in matching_records})
    if missing:
        sys.exit(f"ERROR: {len(missing)} cluster representatives are not in {sequences}: {', '.join(missing[:5])}")

    # Write the matching sequences to the output fasta file
    with open(out_fasta, "w") as output_file:
        SeqIO.write(matching_records, output_file, "fasta")


def main(args: Sequence[str] | None = None) -> None:
    args = parse_args(args)
    extract_rep_sequences(args.clustering, args.sequences, args.out_fasta)


if __name__ == "__main__":
    sys.exit(main())
