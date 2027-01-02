#!/usr/bin/env python3
## Originally written by Evangelos Karatzas and released under the MIT license.
## See git repository (https://github.com/nf-core/proteinfamilies) for full license text.
"""
Shared by the scripts of this folder, not a command: reading and writing `<protein>/<start>-<end>`
slice names, and cutting hmmsearch domain hits from their sequences. Standard library only, as
some of the scripts run in a plain Python container. Executable, as Nextflow's task hash covers
only the executable files named in a task's script.
"""

import gzip
import math
import os
import re
import sys
from typing import Iterable, Iterator, TextIO

# A name `seq/start-end` is the slice start..end (1-based, inclusive) of protein `seq`
SLICE = re.compile(r"^(.*)/(\d+)-(\d+)$")


def open_text(path: str | os.PathLike) -> TextIO:
    """Open a plain or gzipped (`.gz`) text file for reading."""
    # descriptions may hold bytes that are not UTF-8
    return (gzip.open if str(path).endswith(".gz") else open)(path, "rt", errors="replace")


def utf8_name(name: str) -> str:
    """The sequence name as it is; stops if `open_text` replaced a byte of it, as two names could become the same."""
    if "\ufffd" in name:
        sys.exit(f"ERROR: the sequence name '{name}' holds bytes that are not UTF-8. Only descriptions can hold such bytes.")
    return name


def region(name: str) -> tuple[str, int, float]:
    """The protein a name belongs to and the residue range it covers (whole protein if no range)."""
    utf8_name(name)
    match = SLICE.match(name)
    if not match or not match[1]:
        return name, 1, math.inf
    return match[1], int(match[2]), int(match[3])


def ordered_region(name: str) -> tuple[str, float, float]:
    """`region`, with a reversed range (`seq/20-10`) put in order."""
    protein, start, end = region(name)
    return protein, min(start, end), max(start, end)


def slice_name(name: str, start: int, end: int) -> str:
    """
    Name a slice `name/start-end`. A name that already holds a `/s-e` range is itself a slice,
    so the new range is given in its parent's coordinates: `seq/10-200` [3, 180] -> `seq/12-189`.
    """
    match = SLICE.match(name)
    if match:
        offset = int(match[2]) - 1
        return f"{match[1]}/{start + offset}-{end + offset}"
    return f"{name}/{start}-{end}"


def validate_and_parse_hit_name(hit: str) -> tuple[str, int, int]:
    """
    Split a hit `name/env_from-env_to` at its last '/' into sequence name and envelope coordinates.

    Raises:
        ValueError: If the hit does not end in a valid range (integer-integer).
    """
    match = SLICE.match(hit)
    if not match:
        raise ValueError(f"Skipping hit with invalid format: {hit}.")
    return match[1], int(match[2]), int(match[3])


def passing_hits(domtbl: Iterable[str], length_threshold: float, evalue_threshold: float) -> Iterator[tuple[str, str]]:
    """
    Yield (query name, hit `seqname/env_from-env_to`) of the hmmsearch domain table lines that pass
    the length and E-value thresholds, in table order.

    The envelope region (cols 19–20) must cover at least length_threshold × qlen (col 5),
    and the i-Evalue (col 12) must be at most evalue_threshold: hmmsearch -E tests only the whole sequence.
    """
    for line in domtbl:
        if line.startswith("#"):
            continue  # Skip comments

        columns = line.split()
        try:
            qlen = float(columns[5])
            env_from = int(columns[19])
            env_to = int(columns[20])
            env_length = env_to - env_from + 1
            passes = env_length >= length_threshold * qlen and float(columns[12]) <= evalue_threshold
        except (IndexError, ValueError):
            continue  # Skip malformed lines

        if passes:
            yield columns[3], f"{utf8_name(columns[0])}/{env_from}-{env_to}"


def cut_hits(hits: Iterable[str], sequences: dict[str, str]) -> Iterator[tuple[str, str]]:
    """
    Yield (name, residues) of each hit, cropped to its envelope.

    Coordinates are 1-based (HMMER convention), converted to 0-based for slicing.
    If the extracted range spans the full sequence, the name omits the /from-to suffix.
    Hits that are malformed or not in the sequences are reported and skipped.
    """
    written = set()
    for hit in hits:
        try:
            sequence_name, env_from, env_to = validate_and_parse_hit_name(hit)
            sequence = sequences[sequence_name]
        except KeyError:
            print(f"Sequence {sequence_name} not found in the input FASTA.", file=sys.stderr)
            continue
        except ValueError as e:
            print(e, file=sys.stderr)
            continue

        residues = sequence[env_from - 1 : env_to]
        name = sequence_name if len(residues) == len(sequence) else slice_name(sequence_name, env_from, env_to)

        # Overlapping slices of one protein can give the same parent-coordinate name,
        # which means the same residues: keep one
        if name not in written:
            written.add(name)
            yield name, residues
