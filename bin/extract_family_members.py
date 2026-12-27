#!/usr/bin/env python

## Originally written by Evangelos Karatzas and released under the MIT license.
## Modified version for extracting family members.
## See git repository (https://github.com/nf-core/proteinfamilies) for full license text.
"""
Scans a folder of per-family FASTA files and writes a TSV mapping each family to all
of its member sequence IDs (columns: family_id, member_id). Optionally also writes the
region each member covers, for mgnifam compute_clans.
"""

import sys
import os
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import tempfile
import shutil
from typing import Sequence

from slice_names import open_text, ordered_region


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
        help="Number of threads to use for parallel processing.",
    )
    parser.add_argument(
        "-o",
        "--out_tsv",
        required=True,
        metavar="FILE",
        type=str,
        help="Output TSV file with family_id and member_id.",
    )
    parser.add_argument(
        "--with_regions",
        action="store_true",
        help="Also write <out_tsv without .tsv>_regions.tsv, without header, with family_id and member region (<protein>/<start>-<end>).",
    )
    return parser.parse_args(args)


def extract_members(filepath: str) -> list[tuple[str, int]]:
    """
    Extract all sequence IDs and lengths (without gaps) from a FASTA file.

    Args:
        filepath (str): Path to the FASTA (.faa or .faa.gz) file.

    Returns:
        list of tuple: (sequence ID, length) of each sequence.
    """
    ids, lengths = [], []
    with open_text(filepath) as f:
        for line in f:
            if line.startswith(">"):
                ids.append(line[1:].strip().split()[0])
                lengths.append(0)
            elif ids:
                lengths[-1] += len(line.strip()) - line.count("-") - line.count(".")
    return list(zip(ids, lengths))


def member_region(member_id: str, length: int) -> str:
    """The `<protein>/<start>-<end>` a member covers; without a usable range in its name, all of it (empty: nothing)."""
    protein, start, end = ordered_region(member_id)
    start = max(start, 1)  # some names count from 0
    if start > end or end >= 2**31:  # no range in the name, or one that mgnifam refuses
        return f"{member_id}/1-{length}" if length else ""  # mgnifam refuses 1-0
    return f"{protein}/{start}-{end}"


def process_fasta_file(filename: str, fasta_folder: str, tmp_dir: str) -> str:
    """
    Process a single FASTA file and write its family_id, member_id pairs to a temp TSV, and its
    family_id, region pairs to another.

    Args:
        filename (str): Filename of the FASTA file.
        fasta_folder (str): Directory containing the FASTA files.
        tmp_dir (str): Temporary directory for worker outputs.

    Returns:
        str: Path to the temporary TSV file for this family; the regions are at the same path plus '.regions'.
    """
    filepath = os.path.join(fasta_folder, filename)
    # Minus '.gz' and the last extension: family IDs may contain dots ('run.v2_1.faa.gz' -> 'run.v2_1')
    family_id = os.path.splitext(filename.removesuffix(".gz"))[0]
    members = extract_members(filepath)

    tmp_path = os.path.join(tmp_dir, f"{family_id}.tsv")
    with open(tmp_path, "w") as tmp_out, open(f"{tmp_path}.regions", "w") as tmp_regions:
        for mid, length in members:
            tmp_out.write(f"{family_id}\t{mid}\n")
            region = member_region(mid, length)
            if region:
                tmp_regions.write(f"{family_id}\t{region}\n")

    return tmp_path


def concatenate(paths: list[str], out_path: str, header: str = "") -> None:
    with open(out_path, "w") as out:
        out.write(header)
        for path in paths:
            with open(path) as f:
                shutil.copyfileobj(f, out)


def extract_family_members(fasta_folder: str, num_threads: int, out_tsv: str, with_regions: bool = False) -> None:
    """
    Process all FASTA files in a folder in parallel and write family/member IDs to a TSV.

    Each worker writes to a private temp file to avoid output contention; temp files are
    concatenated in sorted filename order so the output is deterministic across runs.

    Args:
        fasta_folder (str): Directory containing per-family FASTA files.
        num_threads (int): Number of worker processes to use.
        out_tsv (str): Destination path for the family/member TSV.
        with_regions (bool): Also write the family/region TSV.
    """
    all_files = sorted(os.listdir(fasta_folder))
    tmp_dir = tempfile.mkdtemp(prefix="fam_members_")

    try:
        with ProcessPoolExecutor(max_workers=num_threads) as executor:
            tmp_files = list(
                executor.map(
                    partial(process_fasta_file, fasta_folder=fasta_folder, tmp_dir=tmp_dir),
                    all_files
                )
            )

        concatenate(tmp_files, out_tsv, "family_id\tmember_id\n")
        if with_regions:
            concatenate([f"{tmpf}.regions" for tmpf in tmp_files], f"{out_tsv.removesuffix('.tsv')}_regions.tsv")

    finally:
        # Cleanup temp dir
        shutil.rmtree(tmp_dir)


def main(args: Sequence[str] | None = None) -> None:
    args = parse_args(args)
    extract_family_members(args.fasta_folder, args.num_threads, args.out_tsv, args.with_regions)


if __name__ == "__main__":
    sys.exit(main())
