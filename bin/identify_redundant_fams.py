#!/usr/bin/env python

## Originally written by Evangelos Karatzas and released under the MIT license.
## See git repository (https://github.com/nf-core/proteinfamilies) for full license text.
"""
Identifies redundant and similar protein families from an all-vs-all hmmsearch of family
representatives. Redundant families (fully contained by another) are flagged for removal;
similar families (partial overlap) are paired for potential merging.

Updated (existing) families are never flagged: a family redundant with an updated one is,
and two updated families are kept both. With --skip_updated_family_merging, updated families
are left out of the similar pairs.
"""

import sys
import pandas as pd
import argparse
from typing import Sequence


def parse_args(args: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-m",
        "--mapping",
        required=True,
        metavar="FILE",
        type=str,
        help="CSV metadata mapping input.",
    )
    parser.add_argument(
        "-d",
        "--domtbl",
        required=True,
        metavar="FILE",
        type=str,
        help="TSV hmmsearch domtbl out results for filtering.",
    )
    parser.add_argument(
        "--skip_family_redundancy_removal",
        action="store_true",
        help="If set, skip filtering of similar families above redundancy threshold.",
    )
    parser.add_argument(
        "--skip_updated_family_redundancy_removal",
        action="store_true",
        help="If set, pairs with an updated family are left out of the redundancy check.",
    )
    parser.add_argument(
        "--skip_updated_family_merging",
        action="store_true",
        help="If set, updated families are left out of the similar pairs, so they are never merged.",
    )
    parser.add_argument(
        "-r",
        "--redundancy_length_threshold",
        default=1.0,
        metavar="FLOAT",
        type=float,
        help="Minimum length percentage threshold of annotated domain (env) against query to keep.",
    )
    parser.add_argument(
        "-s",
        "--similarity_length_threshold",
        required=True,
        default=0.9,
        metavar="FLOAT",
        type=float,
        help="Secondary similarity length threshold; families above this but below main threshold will be reported.",
    )
    parser.add_argument(
        "--redundant_ids_file",
        required=True,
        metavar="FILE",
        type=str,
        help="Name of the output file with redundant family ids.",
    )
    parser.add_argument(
        "--similar_ids_file",
        required=True,
        metavar="FILE",
        type=str,
        help="Output file for IDs of families appearing in similarities.csv.",
    )
    parser.add_argument(
        "--updated_ids",
        metavar="FILE",
        type=str,
        help="Text file with one updated (existing) family ID per line; these are never flagged as redundant.",
    )
    parser.add_argument(
        "--pairwise_similarities_file",
        default="similarities.csv",
        metavar="FILE",
        type=str,
        help="Output file for similar but non-redundant families.",
    )
    return parser.parse_args(args)


def remove_self_hits(
    domtbl_df: pd.DataFrame, representative_to_family: dict[str, str], families: set[str]
) -> pd.DataFrame:
    """
    Map target sequence IDs to their family IDs, then drop rows where a family's HMM
    found its own representative — these self-hits would otherwise be flagged as redundant.
    Targets that already are family IDs (representatives named by family, as the pipeline
    writes them so that families sharing a representative stay apart) are kept as they are.

    Args:
        domtbl_df (pandas.DataFrame): Parsed hmmsearch domain hits.
        representative_to_family (dict[str, str]): Mapping from representative ID to
            family ID.
        families (set[str]): All family IDs.

    Returns:
        pandas.DataFrame: Filtered hit table with self-hits removed.
    """
    domtbl_df["target name"] = domtbl_df["target name"].map(
        lambda target: target if target in families else representative_to_family.get(target)
    )
    domtbl_df = domtbl_df[domtbl_df["target name"] != domtbl_df["query name"]]

    return domtbl_df


def filter_and_label_similar(
    domtbl_df: pd.DataFrame,
    redundancy_length_threshold: float,
    similarity_length_threshold: float,
    skip_family_redundancy_removal: bool,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Return two DataFrames:
    - redundant candidates (>= redundancy_length_threshold)
    - similar but non-redundant (>= similarity_length_threshold and < redundancy_length_threshold)

    Args:
        domtbl_df (pandas.DataFrame): Parsed hmmsearch domain hits.
        redundancy_length_threshold (float): Coverage threshold for declaring redundancy.
        similarity_length_threshold (float): Coverage threshold for declaring similarity.
        skip_family_redundancy_removal (bool): Whether to suppress redundant-family output.

    Returns:
        tuple[pandas.DataFrame, pandas.DataFrame]: Redundant candidates and similar
            non-redundant hits.
    """
    domtbl_df["similarity_score"] = (
        (domtbl_df["env to"] - domtbl_df["env from"] + 1) / domtbl_df["qlen"]
    )

    if skip_family_redundancy_removal:
        redundant_df = pd.DataFrame(columns=domtbl_df.columns) # empty df
        similar_df = domtbl_df[
            domtbl_df["similarity_score"] >= similarity_length_threshold
        ]
    else:
        redundant_df = domtbl_df[
            domtbl_df["similarity_score"] >= redundancy_length_threshold
        ]
        similar_df = domtbl_df[
            (domtbl_df["similarity_score"] >= similarity_length_threshold)
            & (domtbl_df["similarity_score"] < redundancy_length_threshold)
        ]

    return redundant_df, similar_df


def read_ids(filepath: str | None) -> set[str]:
    """
    Args:
        filepath (str | None): Text file with one family ID per line, or None.

    Returns:
        set[str]: The non-empty IDs, empty if no file is given.
    """
    if not filepath:
        return set()
    with open(filepath) as f:
        return set(line.strip() for line in f if line.strip())


def process_redundant(
    redundant_df: pd.DataFrame,
    family_to_rank: dict[str, tuple],
    redundant_ids_file: str,
    skip_family_redundancy_removal: bool,
    updated_ids: set[str],
    skip_updated_family_redundancy_removal: bool = False,
) -> set[str]:
    """
    Go through the families of the redundant pairs in a fixed order, updated ones first, then by
    rank (larger first), and discard a family only when it is redundant with one already kept: a
    discarded family never removes another. An updated family is never discarded, so two redundant
    updated families are both kept; with skip_updated_family_redundancy_removal, pairs with an
    updated family are skipped. Returns the set of redundant family names.

    Args:
        redundant_df (pandas.DataFrame): Redundant candidate hits.
        family_to_rank (dict[str, tuple]): Mapping from family ID to its sort key, best family first.
        redundant_ids_file (str): Output path for redundant family IDs.
        skip_family_redundancy_removal (bool): Whether to suppress redundant-family output.
        updated_ids (set[str]): Updated (existing) family IDs, never marked redundant.
        skip_updated_family_redundancy_removal (bool): Whether to skip pairs with an updated family.

    Returns:
        set[str]: Family IDs selected for removal.
    """
    redundant_fam_names = set()

    if skip_family_redundancy_removal:
        return redundant_fam_names

    neighbours: dict[str, set[str]] = {}
    for query, target in zip(redundant_df["query name"], redundant_df["target name"]):
        if skip_updated_family_redundancy_removal and (query in updated_ids or target in updated_ids):
            continue
        neighbours.setdefault(query, set()).add(target)
        neighbours.setdefault(target, set()).add(query)

    kept = set()
    # The name comes last: it depends on the chunks, but a few families share everything before it
    for name in sorted(neighbours, key=lambda n: (n not in updated_ids, family_to_rank[n], n)):
        if name in updated_ids or not neighbours[name] & kept:
            kept.add(name)
        else:
            redundant_fam_names.add(name)

    with open(redundant_ids_file, "w") as f:
        for name in sorted(redundant_fam_names):
            f.write(name + "\n")

    return redundant_fam_names


def process_similar(
    similar_df: pd.DataFrame,
    redundant_fam_names: set[str],
    pairwise_similarities_file: str,
    similar_ids_file: str,
    unmergeable_ids: set[str],
) -> None:
    """
    Write pairwise similarity pairs (excluding already-redundant and unmergeable families) to CSV, and
    the set of all family IDs that appear in at least one similarity pair to a text file.
    Returns early without writing if no similar pairs remain.

    Args:
        similar_df (pandas.DataFrame): Similar but non-redundant hit pairs.
        redundant_fam_names (set[str]): Families already marked redundant.
        pairwise_similarities_file (str): Output CSV for surviving pairwise similarities.
        similar_ids_file (str): Output path for family IDs that appear in similarities.
        unmergeable_ids (set[str]): Families that must not be paired for merging.

    Returns:
        None: Outputs are written for their side effects only.
    """
    if similar_df.empty:
        return

    # remove any similarity rows involving families already marked redundant, or unmergeable
    excluded = redundant_fam_names | unmergeable_ids
    similar_df = similar_df[
        ~similar_df["query name"].isin(excluded)
        & ~similar_df["target name"].isin(excluded)
    ]

    if similar_df.empty:
        return

    similar_out = similar_df[["query name", "target name", "similarity_score"]].copy()
    similar_out = similar_out.rename(
        columns={"query name": "family_1", "target name": "family_2"}
    )
    similar_out.to_csv(pairwise_similarities_file, index=False)

    # collect all unique family IDs that appear at least once in similarities
    similar_ids = set(similar_out["family_1"]) | set(similar_out["family_2"])
    with open(similar_ids_file, "w") as f:
        for fam in sorted(similar_ids):
            f.write(f"{fam}\n")


def process_family_similarity(
    mapping: str,
    domtbl: str,
    redundancy_length_threshold: float,
    similarity_length_threshold: float,
    redundant_ids_file: str,
    similar_ids_file: str,
    pairwise_similarities_file: str,
    skip_family_redundancy_removal: bool,
    updated_ids: set[str],
    unmergeable_ids: set[str],
    skip_updated_family_redundancy_removal: bool = False,
) -> None:
    """
    Classify family relationships as redundant or similar from hmmsearch hits.

    Args:
        mapping (str): Metadata CSV containing family IDs, sizes, and representatives.
        domtbl (str): Whitespace-delimited hmmsearch domain table.
        redundancy_length_threshold (float): Coverage threshold for declaring redundancy.
        similarity_length_threshold (float): Coverage threshold for declaring similarity.
        redundant_ids_file (str): Output path for redundant family IDs.
        similar_ids_file (str): Output path for family IDs in similarity relationships.
        pairwise_similarities_file (str): Output CSV for similar non-redundant pairs.
        skip_family_redundancy_removal (bool): Whether to suppress redundant-family output.
        updated_ids (set[str]): Updated (existing) family IDs, never marked redundant.
        unmergeable_ids (set[str]): Families that must not be paired for merging.
        skip_updated_family_redundancy_removal (bool): Whether to skip pairs with an updated family.
    """
    mapping_df = pd.read_csv(
        mapping,
        comment="#",
        usecols=["Family Id", "Size", "Representative Length", "Representative Id"],
        # names such as '001', '1e5' or 'NA' stay as written
        dtype={"Family Id": str, "Representative Id": str},
        keep_default_na=False,
    )
    # names= allows a table without hits
    domtbl_df = pd.read_csv(
        domtbl,
        sep=r"\s+",
        comment="#",
        header=None,
        names=range(23),
        index_col=False,
        usecols=[0, 3, 5, 19, 20],
        dtype={0: str, 3: str},
        keep_default_na=False,
    ).rename(
        columns={
            0: "target name",
            3: "query name",
            5: "qlen",
            19: "env from",
            20: "env to",
        }
    )

    representative_to_family = dict(
        zip(mapping_df["Representative Id"], mapping_df["Family Id"])
    )
    # The ID holds the region of a cut representative
    family_to_rank = {
        family: (-size, -length, representative)
        for family, size, length, representative in zip(
            mapping_df["Family Id"],
            mapping_df["Size"],
            mapping_df["Representative Length"],
            mapping_df["Representative Id"],
        )
    }

    domtbl_df = remove_self_hits(domtbl_df, representative_to_family, set(family_to_rank))

    redundant_df, similar_df = filter_and_label_similar(domtbl_df, redundancy_length_threshold, similarity_length_threshold, skip_family_redundancy_removal)

    redundant_fam_names = process_redundant(redundant_df, family_to_rank, redundant_ids_file, skip_family_redundancy_removal, updated_ids, skip_updated_family_redundancy_removal)

    process_similar(similar_df, redundant_fam_names, pairwise_similarities_file, similar_ids_file, unmergeable_ids)


def main(args: Sequence[str] | None = None) -> None:
    args = parse_args(args)

    # Pre-create both output files as empty so Nextflow sees them even if neither
    # redundant nor similar families are found and the functions return early.
    open(args.redundant_ids_file, "w").close()
    open(args.similar_ids_file, "w").close()

    process_family_similarity(
        args.mapping,
        args.domtbl,
        args.redundancy_length_threshold,
        args.similarity_length_threshold,
        args.redundant_ids_file,
        args.similar_ids_file,
        args.pairwise_similarities_file,
        args.skip_family_redundancy_removal,
        read_ids(args.updated_ids),
        # updated families are unmergeable when their merging is skipped
        read_ids(args.updated_ids) if args.skip_updated_family_merging else set(),
        args.skip_updated_family_redundancy_removal
    )


if __name__ == "__main__":
    sys.exit(main())
