#!/usr/bin/env python

## Originally written by Evangelos Karatzas and released under the MIT license.
## See git repository (https://github.com/nf-core/proteinfamilies) for full license text.
"""
Concatenates the ungapped sequences of the seed MSA files of a given list of family IDs into a
single FASTA file, used as the starting point for rebuilding a merged family HMM. With
--sequences, the same membership is also written as a headerless representative<TAB>member TSV,
the cluster format the iterative family-generation algorithm rebuilds families from. Its members
are the searched sequences the seed records were cut from, each once.
"""

import sys
import os
import re
import gzip
import math
import argparse
from typing import Sequence

# A name `seq/start-end` is the slice start..end of protein `seq`
RANGE = re.compile(r"^(.+)/(\d+)-(\d+)$")


def parse_args(args: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Merge selected seed MSA files based on a provided list of family IDs."
    )
    parser.add_argument(
        "-l",
        "--list",
        required=True,
        metavar="LIST",
        type=str,
        help="Comma-separated list of family IDs to merge, e.g. 'mgnifams_test_3,mgnifams_test_5'.",
    )
    parser.add_argument(
        "-f",
        "--folder",
        required=True,
        metavar="DIR",
        type=str,
        help="Folder containing seed MSA files (e.g. seed_msa/).",
    )
    parser.add_argument(
        "-o",
        "--out_file",
        required=True,
        metavar="FILE",
        type=str,
        help="Path to output FASTA file of the merged, ungapped sequences.",
    )
    parser.add_argument(
        "-c",
        "--out_clusters",
        metavar="FILE",
        type=str,
        help="Path to output headerless representative<TAB>member TSV of the merged membership (needs --sequences).",
    )
    parser.add_argument(
        "-s",
        "--sequences",
        metavar="FILE",
        type=str,
        help="FASTA the families were recruited from, plain or gzipped; the clusters list its sequence names.",
    )
    return parser.parse_args(args)


def alignment_stem(filename: str) -> str:
    """
    Strip the alignment extension from a seed MSA filename, so it can be matched against a
    family ID. Handles the compressed alignments (e.g. '.fas.gz') that the iterative
    family-generation algorithm produces alongside the plain ones of the standard algorithm.

    Args:
        filename (str): Basename of a seed MSA file.

    Returns:
        str: The family ID the file belongs to.
    """
    if filename.endswith(".gz"):
        filename = filename[: -len(".gz")]
    return os.path.splitext(filename)[0]


def keep_non_empty_records(content: str) -> tuple[list[str], int]:
    """
    Split a FASTA alignment into ungapped records, dropping any that contain no residues.

    Gap-trimming (ClipKIT) removes columns but never rows, so a member whose residues all
    fell inside the trimmed columns survives as an all-gap record. Such records carry no
    sequence and abort the downstream realignment (FAMSA), so they are filtered out here.

    Args:
        content (str): Contents of a FASTA-format alignment file.

    Returns:
        tuple[list[str], int]: Records that still hold at least one residue, as FASTA blocks
            without gaps, and the number of records dropped.
    """
    kept = []
    # Only at a line start: descriptions can hold a '>'
    records = re.split(r"^>", content, flags=re.M)[1:]

    for record in records:
        header, _, sequence = record.partition("\n")
        # '-' and '.' are both gap characters in the alignment formats handled here
        sequence = re.sub(r"[-.\s]", "", sequence)
        if sequence:
            kept.append(f">{header}\n{sequence}")

    return kept, len(records) - len(kept)


def region(name: str) -> tuple[str, int, float]:
    """The protein a name belongs to and the residue range it covers (whole protein if no range)."""
    match = RANGE.match(name)
    return (match[1], int(match[2]), int(match[3])) if match else (name, 1, math.inf)


def source_sequences(members: list[str], sequences: str) -> list[str]:
    """
    Names of the searched sequences that the members were cut from, each once, in member order.

    A member `seq/12-189` comes from the sequence of that very name, from `seq`, or from a slice
    of `seq` that contains it (`seq/10-200`). A member without a source is listed as `seq`: mgnifam
    counts it as missing, and discards the merge if too many are.
    """
    proteins = {region(member)[0] for member in members}
    wanted = proteins.union(members)
    names = set()
    slices: dict[str, list[tuple[int, float, str]]] = {}
    # Streamed: the sequences can be far larger than memory
    with (gzip.open if sequences.endswith(".gz") else open)(sequences, "rt") as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split(maxsplit=1)[0]
                protein, start, end = region(name)
                if name in wanted:
                    names.add(name)
                if protein in proteins:
                    slices.setdefault(protein, []).append((start, end, name))

    sources = {}
    missing = []
    for member in members:
        protein, start, end = region(member)
        if member in names:
            source = member
        elif protein in names:
            source = protein
        else:
            source = next((name for s, e, name in slices.get(protein, []) if s <= start and end <= e), None)
        if not source:
            missing.append(member)
        sources[source or protein] = True
    if missing:
        print(
            f"[WARNING] {len(missing)} of {len(members)} members are not in {sequences}, e.g. {missing[0]}",
            file=sys.stderr,
        )
    return list(sources)


def merge_selected_alignments(
    family_ids: list[str], folder: str, out_file: str, out_clusters: str | None = None, sequences: str | None = None
) -> None:
    """
    Merge seed alignments whose basename matches one of the requested family IDs.

    Args:
        family_ids (list[str]): Family IDs whose alignments should be concatenated.
        folder (str): Directory containing per-family seed alignments.
        out_file (str): Output path for the merged, ungapped sequences.
        out_clusters (str): Output path for the representative<TAB>member TSV.
        sequences (str): FASTA the families were recruited from, needed for out_clusters.
    """
    merged_contents = []
    merged_files = 0
    dropped_records = 0

    for fam in family_ids:
        fname = next((os.path.join(folder, f) for f in os.listdir(folder) if alignment_stem(f) == fam), None)
        if fname and os.path.exists(fname):
            open_func = gzip.open if fname.endswith(".gz") else open
            with open_func(fname, "rt") as f:
                content = f.read().strip()
                if content:
                    kept, dropped = keep_non_empty_records(content)
                    dropped_records += dropped
                    if kept:
                        merged_contents.extend(kept)
                        merged_files += 1
        else:
            print(f"[WARNING] No seed alignment found for family: {fam}", file=sys.stderr)

    if dropped_records:
        print(f"[WARNING] Dropped {dropped_records} all-gap record(s) while merging.", file=sys.stderr)

    if merged_contents:
        with open(out_file, "w") as out:
            out.write("\n".join(merged_contents) + "\n")
        # The merged families become one cluster; its representative is the first member,
        # which is itself listed as a member, as in MMseqs2 cluster output. Names as in the
        # FASTA and each once: mgnifam skips names missing from it and aborts on duplicates.
        if out_clusters and sequences:
            members = list(dict.fromkeys(record[1:].split()[0] for record in merged_contents))
            names = source_sequences(members, sequences)
            with open(out_clusters, "w") as out:
                for name in names:
                    out.write(f"{names[0]}\t{name}\n")
        print(f"[INFO] Merged {merged_files} files into {out_file}")
    else:
        print("[WARNING] No files merged (none matched the provided list).", file=sys.stderr)


def main(args: Sequence[str] | None = None) -> None:
    args = parse_args(args)

    family_ids = [x.strip() for x in args.list.split(",") if x.strip()]

    merge_selected_alignments(family_ids, args.folder, args.out_file, args.out_clusters, args.sequences)


if __name__ == "__main__":
    sys.exit(main())
