#!/usr/bin/env python

## Originally written by Evangelos Karatzas and released under the MIT license.
## See git repository (https://github.com/nf-core/proteinfamilies) for full license text.
"""
Splits MMSeqs2 cluster output into numbered chunks. Clusters smaller than --threshold
are discarded either way; --out_format decides what a chunk is:

  fasta: one FASTA file per surviving cluster, the input to per-family alignment.
  tsv:   one headerless representative<TAB>member TSV per --clusters_per_chunk
         clusters, the input to iterative family generation, which builds many
         families per task and reads sequences from the full FASTA itself.
"""

import sys
import os
import argparse
from collections import defaultdict
from operator import itemgetter
from Bio import SeqIO
from concurrent.futures import ThreadPoolExecutor
from Bio.SeqRecord import SeqRecord
from typing import Sequence


def parse_args(args: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-c", "--clustering", required=True, metavar="FILE", help="TSV clustering file input."
    )
    parser.add_argument(
        "-s", "--sequences", required=True, metavar="FILE", help="Initial sequences FASTA file."
    )
    parser.add_argument(
        "-t", "--threshold", required=True, metavar="INT", type=int, help="Minimum cluster size to keep."
    )
    parser.add_argument(
        "-p", "--threads", metavar="INT", type=int, default=4, help="Number of threads for parallel fasta writing (default: 4)."
    )
    parser.add_argument(
        "-o", "--out_folder", required=True, metavar="FOLDER", help="Name of the output folder to be created."
    )
    parser.add_argument(
        "-f", "--out_format", metavar="STR", choices=["fasta", "tsv"], default="fasta",
        help="Write one FASTA per cluster ('fasta', default) or clusters batched into TSV files ('tsv')."
    )
    parser.add_argument(
        "-n", "--clusters_per_chunk", metavar="INT", type=int, default=1000,
        help="Clusters per output file in 'tsv' format (default: 1000)."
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


def collect_clusters(clustering_file: str, threshold: int) -> list[tuple[str, list[str]]]:
    """
    Read an MMSeqs2 TSV (col 0 = representative, col 1 = member) and return clusters at or
    above the size threshold. The representative is counted as a member of its own cluster,
    so a singleton cluster has size 1.

    MMSeqs2 does not guarantee the row order of its TSV, so clusters are sorted by
    representative ID and members by ID, representative first. Family names and the
    member order the aligners see are then identical across runs.

    Args:
        clustering_file (str): MMSeqs2 clustering TSV file.
        threshold (int): Minimum cluster size to retain.

    Returns:
        list[tuple[str, list[str]]]: Surviving (representative ID, member IDs) pairs,
            sorted by representative ID.
    """
    clusters = defaultdict(list)
    # descriptions may hold bytes that are not UTF-8, names not: replaced, two could become the same
    with open(clustering_file, errors="replace") as f:
        for line in f:
            rep, member = read_names(line)
            if "\ufffd" in member:
                sys.exit(f"ERROR: the sequence name '{member}' holds bytes that are not UTF-8. Only descriptions can hold such bytes.")
            clusters[rep].append(member)
    kept = [(rep, members) for rep, members in clusters.items() if len(members) >= threshold]
    del clusters
    for rep, members in kept:
        # keep the representative first, as MMSeqs2 writes it
        members.sort()
        members.remove(rep)
        members.insert(0, rep)
    kept.sort(key=itemgetter(0))
    return kept


def load_sequences(fasta_file: str, needed_ids: set[str]) -> dict[str, SeqRecord]:
    """
    Load only the sequences that belong to surviving clusters, avoiding a full FASTA scan
    of sequences that will be discarded anyway.

    Args:
        fasta_file (str): Input FASTA containing all clustered sequences.
        needed_ids (set[str]): Sequence IDs that belong to retained clusters.

    Returns:
        dict[str, Bio.SeqRecord.SeqRecord]: Loaded sequences keyed by record ID.
    """
    sequences = {}
    # replaced, not escaped: ClipKIT cannot read an alignment with bytes that are not UTF-8
    with open(fasta_file, errors="replace") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            if record.id in needed_ids:
                sequences[record.id] = record
    return sequences


def write_cluster(
    prefix: str,
    chunk_num: int,
    members: list[str],
    sequences: dict[str, SeqRecord],
    out_folder: str,
) -> str:
    """
    Write cluster members to '{prefix}_{chunk_num}.faa'. The sequential chunk_num (not
    the representative ID) names the file; downstream Nextflow tokenizes on '_' to
    extract this number as the chunk identifier.

    Args:
        prefix (str): Sample prefix derived from the clustering filename.
        chunk_num (int): Sequential cluster number used in the output filename.
        members (list[str]): Sequence IDs to include in the cluster FASTA.
        sequences (dict[str, Bio.SeqRecord.SeqRecord]): Loaded sequences keyed by ID.
        out_folder (str): Destination directory for per-cluster FASTA files.

    Returns:
        str: Path to the written cluster FASTA file.
    """
    output_file = os.path.join(out_folder, f"{prefix}_{chunk_num}.faa")
    with open(output_file, "w") as out_handle:
        for member in members:
            SeqIO.write(sequences[member], out_handle, "fasta")
    return output_file


def write_cluster_chunks(prefix: str, clusters: list[tuple[str, list[str]]], clusters_per_chunk: int, out_folder: str) -> int:
    """
    Write clusters to '{prefix}_{chunk_num}.tsv' files of at most clusters_per_chunk
    clusters each, as headerless representative<TAB>member lines. As in the FASTA
    format, the sequential chunk_num names the file and is what downstream Nextflow
    tokenizes on '_' to recover the chunk identifier.

    Args:
        prefix (str): Sample prefix derived from the clustering filename.
        clusters (list[tuple[str, list[str]]]): Surviving (representative, members) pairs.
        clusters_per_chunk (int): Maximum number of clusters per output file.
        out_folder (str): Destination directory for the chunk TSV files.

    Returns:
        int: Number of chunk files written.
    """
    for chunk_num, start in enumerate(range(0, len(clusters), clusters_per_chunk), 1):
        output_file = os.path.join(out_folder, f"{prefix}_{chunk_num}.tsv")
        with open(output_file, "w") as out_handle:
            for rep, members in clusters[start : start + clusters_per_chunk]:
                for member in members:
                    out_handle.write(f"{rep}\t{member}\n")
    return -(-len(clusters) // clusters_per_chunk)


def main(args: Sequence[str] | None = None) -> None:
    args = parse_args(args)
    os.makedirs(args.out_folder, exist_ok=True)

    # Prefix comes from the clustering filename stem (e.g., 'sample_1' from 'sample_1.tsv'),
    # which becomes the sample name embedded in each output chunk filename.
    prefix = os.path.splitext(os.path.basename(args.clustering))[0]

    # Step 1: Parse clusters
    clusters = collect_clusters(args.clustering, args.threshold)
    print(f"Clusters filtered.")

    # TSV chunks carry sequence names only, so the FASTA is never read in this format
    if args.out_format == "tsv":
        written = write_cluster_chunks(prefix, clusters, args.clusters_per_chunk, args.out_folder)
        print(f"Done. {len(clusters)} clusters written as {written} chunks to {args.out_folder}")
        return

    # Step 2: Collect sequence IDs only from clusters above threshold
    needed_ids = set()
    for _, members in clusters:
        needed_ids.update(members)
    print("Required sequence IDs collected.")

    # Step 3: Load only sequences of clusters above threshold
    sequences = load_sequences(args.sequences, needed_ids)
    # The clusters come from this FASTA, so a missing member means that the names do not match
    missing = sorted(needed_ids - sequences.keys())
    if missing:
        sys.exit(f"ERROR: {len(missing)} cluster members are not in {args.sequences}: {', '.join(missing[:5])}")
    print("Required sequences loaded.")

    # Step 4: Parallel output writing
    with ThreadPoolExecutor(max_workers=args.threads) as executor:
        futures = []
        for chunk_num, (_, members) in enumerate(clusters, 1):
            futures.append(executor.submit(write_cluster, prefix, chunk_num, members, sequences, args.out_folder))
        for future in futures:
            future.result()  # raises what the thread raised

    print(f"Done. {len(clusters)} clusters written to {args.out_folder}")


if __name__ == "__main__":
    sys.exit(main())
