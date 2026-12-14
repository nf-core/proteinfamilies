# nf-core/proteinfamilies: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Output layout

Final results are published at the same paths whatever the parameters; files of the intermediate steps are published under `intermediates/` only with `--save_intermediates`.

```
<outdir>/
├── qc/<samplename>/            SeqFu statistics before/after preprocessing, preprocessed input FASTA, duplicate log
├── clustering/<samplename>/    initial cluster membership TSV, cluster size distribution
├── families/
│   ├── samplesheet.csv         id,fasta of each sample's family representatives (input for nf-core/proteinfold and nf-core/proteinannotator)
│   └── <samplename>/           the sample's final families (created, updated and passed through)
│       ├── <samplename>.lib.gz                HMM library
│       ├── <samplename>_seed_msas.tar.gz      seed MSAs
│       ├── <samplename>_full_msas.tar.gz      full MSAs (aligned FASTA)
│       ├── <samplename>_faa.tar.gz            member sequences (FASTA)
│       ├── <samplename>_members.tsv           family members
│       ├── <samplename>_reps.faa              family representatives
│       ├── <samplename>_meta_mqc.csv          family metadata for MultiQC
│       ├── <samplename>_merged_families.tsv
│       ├── <samplename>_passed_through_existing_families.tsv
│       └── redundancy/                        redundant and similar family ids, similarities, merge pools
├── phylogeny/<samplename>/     family trees (with --run_phylogenetic_inference)
├── intermediates/              intermediate files (with --save_intermediates)
├── multiqc/
└── pipeline_info/
```

A file is published when it has content, so some are absent for some samples:

- `<samplename>.lib.gz` needs at least one final family (every final family has an HMM). It is absent only for a sample with no final families (e.g. every cluster below `--clustering_min_cluster_size` and no families to update).
- `<samplename>_full_msas.tar.gz` needs at least one final family with a full MSA; `<samplename>_seed_msas.tar.gz` at least one with a seed MSA.
- `<samplename>_faa.tar.gz`, `<samplename>_members.tsv`, `<samplename>_reps.faa` and `<samplename>_meta_mqc.csv` need at least one final family with a FASTA (that is, with a full MSA). A sample whose only final families are HMM-only pass-throughs gets the library only and is not listed in `families/samplesheet.csv`.
- `<samplename>_merged_families.tsv` is written only when a merge produced a family, `<samplename>_passed_through_existing_families.tsv` only for samples with families to update.
- `redundancy/redundant_fam_ids.txt` and `redundancy/similar_fam_ids.txt` are written unless both `--family_redundancy_removal` and `--family_merging` are `none` (they may be empty); `redundancy/similarities.csv` only when similar family pairs are found; `redundancy/pooled_components.txt` when similar families are pooled for merging (it may be empty when every pool is dropped). A pool whose merge produces no family is listed there only, and its families stay.

The archives and the library have the shape of the samplesheet's `existing_hmms`, `existing_seed_msas` and `existing_full_msas` columns, so a later run can update these families with new sequences (see [Updating existing families](usage.md#updating-existing-families)). To browse an archive, extract it with `tar -xzf <archive>`.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

Quality check:

- [SeqFu](#seqfu) for input amino acid sequences quality check (QC)
- [SeqKit](#seqkit) for preprocessing input amino acid sequences (i.e., gap removal, convert to upper case, validate, filter by length, replace special characters such as `/`, and remove duplicate sequences)

Initial clustering:

- [MMseqs2](#mmseqs2) initial clustering of input amino acid sequences and filtering with membership threshold

Multiple sequence alignment:

- [FAMSA](#famsa) aligner option. Best speed and sensitivity option to build seed multiple sequence alignment for the families
- [mafft](#mafft) aligner option. Fast but not as sensitive as FAMSA to build seed multiple sequence alignment for the families
- [ClipKIT](#clipkit) to optionally clip gapped portions of the seed multiple sequence alignment (MSA), recalculating each row's `/start-end` coordinates

Generating family models:

- [hmmer](#hmmer) to build the family HMM (hmmbuild) and to optionally 'fish' additional sequences from the input fasta file (hmmsearch), with given thresholds, into the family and also build the family full MSA (hmmalign)
- [mgnifam](#mgnifam) alternative to the alignment and model building steps above, selected with `--family_generation_algorithm iterative`. It repeats HMM building, sequence recruitment and realignment per cluster up to three rounds, or until each family converges or is discarded

Removing redundancy:

- [hmmer](#hmmer-for-redundancy-removal) to match family representative sequences against other family models in order to keep non redundant and/or merge similar ones
- [MMseqs2](#mmseqs2-for-redundancy-removal) to strictly cluster the sequences within each of the remaining families, in order to still capture the evolutionary diversity within a family, but without keeping all the almost identical sequences
- [FAMSA](#famsa-for-redundancy-removal) aligner option. Re-align full MSA with final set of sequences
- [mafft](#mafft-for-redundancy-removal) aligner option. Re-align full MSA with final set of sequences
- [HH-suite3](#hh-suite3) to reformat raw full `.sto` MSAs to `.fas`, in case the user did not select to remove in-family sequence redundancy, that automatically re-aligns sequences with either FAMSA or mafft

Updating families:

- [untar](#untar) to decompress tarballs of existing MSAs
- [Pool existing members](#pool-existing-members) to pool the members of existing full MSAs with the input sequences
- [hmmer](#hmmer-for-updating-families) to match the pooled sequences to existing families with hmmsearch
- [MMseqs2](#mmseqs2-for-updating-families) to strictly cluster the hits of each family to update
- [Rebuilding updated families](#rebuilding-updated-families) like newly created ones: new seed MSA (FAMSA or mafft, optionally trimmed with ClipKIT), new HMM (hmmbuild), and new full MSA recruited from the same pool (hmmsearch, hmmalign)
- Updated families then go through [redundancy removal](#hmmer-for-redundancy-removal) together with the sample's created families

Phylogenetic tree inference:

- [CMAPLE](#cmaple) - Reconstruct phylogenetic trees from family member sequences

Reporting:

- [Final families](#final-families): HMM library and archives of each sample's final families, ready to update them in a later run, with their members, representatives and redundancy reports
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

Downstream pipelines:

- [Downstream samplesheet](#downstream-samplesheet) of the final family representative sequences, as input for nf-core/proteinfold and nf-core/proteinannotator

### SeqFu

<details markdown="1">
<summary>Output files</summary>

- `qc/`
  - `<samplename>/`
    - `<samplename>_before.tsv`: Statistics for the input amino acid sequences before preprocessing
    - `<samplename>_before_mqc.txt`: Statistics for the input amino acid sequences in MultiQC-ready format before preprocessing
    - `<samplename>_after.tsv`: (optional) Statistics for the input amino acid sequences after preprocessing
    - `<samplename>_after_mqc.txt`: (optional) Statistics for the input amino acid sequences in MultiQC-ready format after preprocessing
    - `<samplename>.log`: (optional) Output file with count of duplicate sequences that were found and removed

</details>

The `seqfu` module is used for statistics generation of input amino acid sequences, both before and after preprocessing.

[SeqFu](https://github.com/telatin/seqfu2) is a cross-platform compiled suite of tools to manipulate and inspect FASTA and FASTQ files.

### SeqKit

<details markdown="1">
<summary>Output files</summary>

- `qc/`
  - `<samplename>/`
    - `<samplename>.faa`: preprocessed input sequences, the curated set the families are built from (not written with `--skip_preprocessing`)

</details>

The `seqkit` module is used for initial preprocessing of the input amino acid sequences.

[SeqKit](https://github.com/shenwei356/seqkit) is a cross-platform and ultrafast toolkit for FASTA/Q file manipulation.

### MMseqs2

<details markdown="1">
<summary>Output files</summary>

- `clustering/`
  - `<samplename>/`
    - `<samplename>.tsv`: tab-separated table containing 2 columns; the first one with the cluster representative sequences, and the second with the cluster members
    - `<samplename>_clustering_distribution_mqc.csv`: CSV file with initial clustering metadata, from each sample, to print with MultiQC (column headers: Id,Cluster Size,Number of Clusters)
- `intermediates/mmseqs/initial_clustering/`
  - `mmseqs_createdb/`
    - `*`: (optional) mmseqs format db of fasta sequences
  - `mmseqs_linclust/`
    - `*`: (optional) mmseqs format clustered db
  - `mmseqs_cluster/`
    - `*`: (optional) mmseqs format clustered db
- `intermediates/fasta/`
  - `mmseqs_initial_clustering_filtered/`
    - `<samplename>/`
      - `chunked_fasta/`
        - `*.faa`: (optional) fasta files with amino acid sequences of each cluster above the membership threshold

</details>

The `clustering/<samplename>/<samplename>.tsv` contains the mmseqs clustering of sequences, which will then be filtered by size and split into chunks for further parallel processing.
The `chunked_fasta` intermediate folder contains these fasta files of sequences for each cluster.
These per cluster fasta files act as input to produce downstream families in the next steps of the pipeline.
The original mmseqs db and the clustered mmseqs db are intermediates, not further utilised in this pipeline.

[MMseqs2](https://github.com/soedinglab/MMseqs2) clusters amino acid fasta files via either the 'cluster' or the 'linclust' algorithms.
Both run with `--linclust-version 1` (see [usage](usage.md#parameter-specifications)).

### FAMSA aligner

<details markdown="1">
<summary>Output files</summary>

- `intermediates/seed_msa/`
  - `raw/`
    - `famsa_align/`
      - `<samplename>/`
        - `<samplename>_*.aln`: fasta files with aligned amino acid sequences
  - `filtered/`
    - `<samplename>/`
      - `<samplename>_*.*`: filtered seed alignments after family redundancy removal
- `intermediates/remove_redundancy/`
  - `merge_families/`
    - `seed_msa/`
      - `raw/`
        - `famsa_align/`
          - `<samplename>/`
            - `<samplename>_*.aln`: fasta files with aligned amino acid sequences from merged families

</details>

This folder contains the generated seed MSA family files, if `famsa` was chosen as the `--alignment_tool`.
These MSA files only contain the original sequences of each cluster as calculated by mmseqs.

[FAMSA](https://github.com/refresh-bio/FAMSA) is a progressive algorithm for large-scale multiple sequence alignments.

### mafft aligner

<details markdown="1">
<summary>Output files</summary>

- `intermediates/seed_msa/`
  - `raw/`
    - `mafft_align/`
      - `<samplename>/`
        - `<samplename>_*.fas`: fasta files with aligned amino acid sequences
  - `filtered/`
    - `<samplename>/`
      - `<samplename>_*.*`: filtered seed alignments after family redundancy removal
- `intermediates/remove_redundancy/`
  - `merge_families/`
    - `seed_msa/`
      - `raw/`
        - `mafft_align/`
          - `<samplename>/`
            - `<samplename>_*.*`: fasta files with aligned amino acid sequences from merged families

</details>

This folder contains the generated seed MSA family files, if `mafft` was chosen as the `--alignment_tool`.
These MSA files only contain the original sequences of each cluster as calculated by mmseqs.

[mafft](https://github.com/GSLBiotech/mafft) is a fast but not very sensitive multiple sequence alignment tool.

### ClipKIT

<details markdown="1">
<summary>Output files</summary>

- `intermediates/seed_msa/`
  - `raw/`
    - `trimmed/`
      - `<samplename>/`
        - `<samplename>_*.aln`: gap-clipped seed MSAs (FASTA format), rows that lost residues renamed `<sequence>/<start>-<end>` to the residues they hold
  - `filtered/`
    - `<samplename>/`
      - `<samplename>_*.*`: filtered seed alignments after family redundancy removal
- `intermediates/remove_redundancy/`
  - `merge_families/`
    - `seed_msa/`
      - `raw/`
        - `trimmed/`
          - `<samplename>/`
            - `<samplename>_*.aln`: gap-clipped seed MSAs (FASTA format) of merged families, rows that lost residues renamed `<sequence>/<start>-<end>` to the residues they hold

</details>

If the `--skip_seed_msa_trimming` parameter was set to `false`, then `clipkit` runs, and according to the `--seed_msa_trimming_max_gap_fraction` parameter,
gaps (above that threshold, across all aligned sequences) are either removed only at the ends of the MSA if `seed_msa_trimming_ends_only` is set to `true`, or throughout the alignment otherwise.
Each trimmed row that lost residues is then renamed `<sequence>/<start>-<end>` (shifting an existing range) to the residues it still holds; rows that lost none keep their name, and rows left without residues are dropped.
Results are stored in the `intermediates/seed_msa/raw` folder. Full MSAs are never trimmed; when `--skip_recruiting` is set, the trimmed seed MSA also serves as the full MSA and the family FASTA holds its rows.

[ClipKIT](https://github.com/JLSteenwyk/ClipKIT) is a fast and flexible alignment trimming tool that keeps phylogenetically informative sites and removes others.

### hmmer

<details markdown="1">
<summary>Output files</summary>

- `intermediates/hmmer/`
  - `hmmsearch/`
    - `<samplename>/`
      - `<samplename>_*.domtbl.gz`: (optional) hmmsearch results along parameters info
      - `<samplename>_*.txt.gz`: (optional) hmmsearch execution log
- `intermediates/hmm/`
  - `filtered/`
    - `<samplename>/`
      - `<samplename>_*.hmm.gz`: filtered non-redundant compressed hmm model for the family
  - `raw/`
    - `hmmer_hmmbuild/`
      - `<samplename>/`
        - `<samplename>_*.hmm.gz`: compressed hmm model for the family
        - `<samplename>_*.hmmbuild.txt`: (optional) hmmbuild execution log
- `intermediates/full_msa/`
  - `raw/`
    - `hmmer_hmmalign/`
      - `<samplename>/`
        - `<samplename>_*.sto.gz`: compressed family full MSA produced by hmmalign (before checking for redundancy)
  - `filtered/`
    - `hmmsearch/`
      - `<samplename>/`
        - `<samplename>_*.*`: filtered full alignments after family redundancy removal
- `intermediates/fasta/`
  - `hmmsearch_filtered_recruited/`
    - `<samplename>/`
      - `<samplename>_*.faa.gz`: (optional) filtered fasta sequences after hmmsearch and applied thresholds
  - `non_redundant_family_filtered/`
    - `<samplename>/`
      - `<samplename>_*.faa.gz`: (optional) filtered full alignment sequences after family redundancy removal in fasta format (`.fasta.gz` with `--family_generation_algorithm iterative`)
- `intermediates/remove_redundancy/`
  - `merge_families/`
    - `hmmer/`
      - `hmmsearch/`
        - `<samplename>/`
          - `<samplename>_*.domtbl.gz`: (optional) hmmsearch results along parameters info
          - `<samplename>_*.txt.gz`: (optional) hmmsearch execution log
    - `hmm/`
      - `raw/`
        - `hmmer_hmmbuild/`
          - `<samplename>/`
            - `<samplename>_*.hmm.gz`: compressed hmm model for the merged family
            - `<samplename>_*.hmmbuild.txt`: (optional) hmmbuild execution log
    - `full_msa/`
      - `raw/`
        - `hmmer_hmmalign/`
          - `<samplename>/`
            - `<samplename>_*.sto.gz`: compressed merged family full MSA produced by hmmalign (after checking for redundancy)
    - `fasta/`
      - `hmmsearch_filtered_recruited/`
        - `<samplename>/`
          - `<samplename>_*.faa.gz`: (optional) filtered fasta sequences of merged families after hmmsearch and applied thresholds

</details>

The `intermediates/hmm/raw` folder contains all originally created family HMMs, under a subfolder named after the tool that built them
(`hmmer_hmmbuild/` for the standard algorithm, `mgnifam/` for the iterative one), as with the seed and full MSA outputs. These models will be used downstream to recruit additional sequences in families, to compute
full MSAs if `--skip_recruiting` is set to `false`, and/or to remove among-family redundancies unless `--family_redundancy_removal none` is set.
Unless both `--family_redundancy_removal` and `--family_merging` are set to `none`, the `intermediates/hmm/filtered` folder will also be produced with the filtered subset of the original raw HMMs.
The final HMMs of each sample are in its HMM library (see [Final families](#final-families)), which can be given as `existing_hmms`,
optionally along with the families' seed and full MSA archives, to recruit sequences from a new input fasta file into the families, rebuilding their seed MSA, HMM and full MSA.

[hmmer](https://github.com/EddyRivasLab/hmmer) is a fast and flexible alignment trimming tool that keeps phylogenetically informative sites and removes others.

### mgnifam

Only produced when `--family_generation_algorithm iterative` is set, in place of the FAMSA/mafft, ClipKIT and hmmer outputs of the standard algorithm.

<details markdown="1">
<summary>Output files</summary>

- `intermediates/seed_msa/`
  - `raw/`
    - `mgnifam/`
      - `<samplename>/`
        - `<samplename>_*.fas.gz`: compressed family seed MSA, reformatted from Stockholm to aligned fasta
- `intermediates/full_msa/`
  - `raw/`
    - `mgnifam/`
      - `<samplename>/`
        - `<samplename>_*.sto.gz`: compressed family full MSA, including the recruited members (before checking for redundancy)
- `intermediates/hmm/`
  - `raw/`
    - `mgnifam/`
      - `<samplename>/`
        - `<samplename>_*.hmm.gz`: compressed hmm model for the family
- `intermediates/fasta/`
  - `mgnifam_family_members/`
    - `<samplename>/`
      - `<samplename>_*.fasta.gz`: (optional) family member sequences, taken from the full MSA with the gaps removed
- `intermediates/generate_families_iteratively/`
  - `<samplename>/`
    - `<samplename>_*/`: one directory per cluster chunk
      - `<samplename>_*_families.tsv`: (optional) roster of the families generated from the cluster chunk
      - `<samplename>_*_metadata.csv`: (optional) metadata describing the generated families
      - `<samplename>_*_reps.fasta.gz`: (optional) compressed representative sequences of the generated families
      - `<samplename>_*_successful.txt`: (optional) clusters that successfully converged into families
      - `<samplename>_*_converged.txt`: (optional) clusters that converged during family generation
      - `<samplename>_*_discarded.csv`: (optional) clusters discarded during family generation, with the reason for each
      - `<samplename>_*.log`: (optional) diagnostic log of the family generation run
      - `<samplename>_*_mgnifam_stats.json`: (optional) MultiQC-ready run summary: family counts, discard reasons, and histograms of seed and full MSA size, model length and representative length
      - `rf/`
        - `<samplename>_*.txt`: (optional) per-family reference annotation (RF) line, marking the match-state columns of the seed alignment
- `intermediates/remove_redundancy/`
  - `merge_families/`
    - `hmm/raw/mgnifam/`, `full_msa/raw/mgnifam/`, `generate_families_iteratively/`: the same outputs for the families rebuilt after merging

</details>

Each file is named after the chunk of clusters it came from and the family's position within it, so `<samplename>_2_5` is the fifth family of the sample's second chunk.

The discarded records are the main way to tell why a cluster produced no family: mgnifam drops clusters whose representative falls outside the length bounds, or whose starting membership does not survive recruitment.

The converged records indicate which of the families optimized their model within three iterations.

[mgnifam](https://github.com/vagkaratzas/mgnifam) iteratively builds protein family HMM profiles from sequence clusters and expands them against a protein database, using pyfamsa, pytrimal and pyhmmer internally.

### hmmer for redundancy removal

<details markdown="1">
<summary>Output files</summary>

- `families/`
  - `<samplename>/`
    - `redundancy/`
      - `redundant_fam_ids.txt`: redundant family identifiers that are being dropped
      - `similar_fam_ids.txt`: identifiers of families in similar pairs, the candidates for merging
      - `similarities.csv`: CSV file containing pairwise family similarities above user-defined threshold
      - `pooled_components.txt`: comma separated clusters of similar family ids, each merged into one family if the merge produces one
    - `<samplename>_merged_families.tsv`: each merged family (`merged_family`) with the comma separated families it replaces (`members`); written for samples with a merge that produced a family. With `--family_generation_algorithm iterative`, the families built from a merge are named `<merged_family>_<n>`
- `intermediates/remove_redundancy/`
  - `hmmer/`
    - `concatenated/`
      - `<samplename>.hmm.gz`: (optional) concatenated compressed hmm model for all families in a given sample (pre redundancy removal)
    - `hmmsearch/`
      - `<samplename>/`
        - `<samplename>_*.domtbl.gz`: (optional) hmmsearch results of family reps against families' HMMs
  - `family_reps/`
    - `<samplename>/`
      - `<samplename>_meta_mqc.csv`: (optional) CSV file with metadata (column headers: Sample Name,Family Id,Size,Representative Length,Representative Id,Region,Sequence)
      - `<samplename>_reps.faa`: (optional) fasta file of all family representative sequences (one sequence per family)
  - `merge_families/`
    - `<samplename>/`
      - `<merged_id>.fas`: (optional) merged seed alignment of each pooled component
  - `skipped_ids/`
    - `<samplename>.txt`: (optional) concatenated redundant and similar (single) family ids that are filtered out

</details>

Unless both `--family_redundancy_removal` and `--family_merging` are set to `none`, the `hmmer/hmmsearch` module is used
to identify family representative sequences that are identical or similar (respectively) to other family HMMs.
In case of redundancy, the smaller sized families are flagged for removal.
Updated families (samples with `existing_hmms`) go through these steps together with the sample's created families and keep their names (the existing HMM `NAME`) in every output from here on, next to the created `<samplename>_*` families.
An updated family is never flagged: a created family redundant with it is, and two redundant updated families are both kept. With `--family_redundancy_removal created_only`, updated families bypass the redundancy check.
With `--family_merging created_only`, updated families are left out of merging. With `--skip_update_refinement`, updated families are never merged either, as merging rebuilds a family's HMM from its seed MSA.
A merged family recruits from the sequences its families were built from: the update pool (input sequences plus existing full MSA members) when it holds an updated family, otherwise the sequences the created families came from.
A merge holds at most one updated family: two updated families are never pooled together, and when created families link several of them, those updated families are left out and the created families are pooled among themselves. Pooled families are replaced by their merged family; similar families left out of every pool are kept.
A merged family holding an updated family keeps its name, so it keeps its identity across updates; with `--merged_family_name new` (and always with `--family_generation_algorithm iterative`) it is named like other merges, after the sample and its created families' numbers, followed by the updated family's name.
Unless `--family_merging none` is set, and if `family_similarity_min_model_coverage` is correctly set
lower than `family_redundancy_min_model_coverage` (or `--family_redundancy_removal none` is set), then similar family seed alignments can be merged
and go through the `generate_families` subworkflow once more.
The `remove_redundancy` folders hold intermediate results, published under `intermediates/` with `--save_intermediates`.

[hmmer](https://github.com/EddyRivasLab/hmmer) is a fast and flexible alignment trimming tool that keeps phylogenetically informative sites and removes others.

### MMseqs2 for redundancy removal

<details markdown="1">
<summary>Output files</summary>

- `intermediates/mmseqs/`
  - `redundancy_clustering/`
    - `mmseqs_createtsv/`
      - `<samplename>/`
        - `<samplename>_*.tsv`: tab-separated table containing 2 columns; the first one with the cluster representative sequences, and the second with the cluster members
    - `mmseqs_createdb/`
      - `<samplename>/`
        - `*`: (optional) mmseqs format db of fasta sequences
    - `mmseqs_linclust/`
      - `<samplename>/`
        - `*`: (optional) mmseqs format clustered db
    - `mmseqs_cluster/`
      - `<samplename>/`
        - `*`: (optional) mmseqs format clustered db
- `intermediates/fasta/`
  - `non_redundant_sequences_filtered/`
    - `<samplename>/`
      - `<samplename>_reps.faa`: (optional) fasta file of all family representative sequences (one sequence per family)

</details>

If `--skip_sequence_redundancy_removal` is set to `false`, the mmseqs clustering subworkflow will be executed
to strictly cluster in-family sequences (by default `--seq_redundancy_min_seq_identity 0.9`, `--seq_redundancy_min_coverage 0.9`
and `--seq_redundancy_cov_mode 0`, i.e. coverage of both the query and the target sequence), keeping only cluster representatives
before recalculating the family MSAs.

[MMseqs2](https://github.com/soedinglab/MMseqs2) clusters amino acid fasta files via either the 'cluster' or the 'linclust' algorithms.
Both run with `--linclust-version 1` (see [usage](usage.md#parameter-specifications)).

### FAMSA for redundancy removal

<details markdown="1">
<summary>Output files</summary>

- `intermediates/full_msa/`
  - `filtered/`
    - `famsa_align/`
      - `<samplename>/`
        - `<samplename>_*.aln`: family full MSA (after checking for sequence redundancy)

</details>

If `--skip_sequence_redundancy_removal` is set to `false`, then the full MSAs will be recalculated after in-family sequence redundancy is removed.
If the `--alignment_tool` is `famsa`, then this `famsa_align` intermediate folder holds the re-aligned full MSA files, which go into the sample's full MSA archive (see [Final families](#final-families)).

[FAMSA](https://github.com/refresh-bio/FAMSA) is a progressive algorithm for large-scale multiple sequence alignments.

### mafft for redundancy removal

<details markdown="1">
<summary>Output files</summary>

- `intermediates/full_msa/`
  - `filtered/`
    - `mafft_align/`
      - `<samplename>/`
        - `<samplename>_*.fas`: family full MSA (after checking for sequence redundancy)

</details>

If `--skip_sequence_redundancy_removal` is set to `false`, then the full MSAs will be recalculated after in-family sequence redundancy is removed.
If the `--alignment_tool` is `mafft`, then this `mafft_align` intermediate folder holds the re-aligned full MSA files, which go into the sample's full MSA archive (see [Final families](#final-families)).

[mafft](https://github.com/GSLBiotech/mafft) is a fast but not very sensitive multiple sequence alignment tool.

### HH-suite3

<details markdown="1">
<summary>Output files</summary>

- `intermediates/full_msa/`
  - `filtered/`
    - `hhsuite_reformat/`
      - `<samplename>/`
        - `<samplename>_*.fas.gz`: reformatted filtered full MSA files
  - `raw/`
    - `hhsuite_reformat/`
      - `<samplename>/`
        - `<samplename>_*.fas.gz`: reformatted raw full MSA files

</details>

If `--skip_sequence_redundancy_removal` is set to `true`, then either the raw (if both `--family_redundancy_removal` and `--family_merging` are set to `none`) or the filtered (otherwise) full `.sto` MSAs (recruited with hmmalign, for created and updated families) will be reformatted to `.fas`.

[HH-suite3](https://github.com/soedinglab/hh-suite) is an open-source software package for sensitive protein sequence searching based on the pairwise alignment of hidden Markov models (HMMs).

### untar

<details markdown="1">
<summary>Output files</summary>

- `intermediates/untar/`
  - `msa/`
    - `<samplename>/`
      - `<family_id>.*`: (optional) decompressed input seed or full MSA tarball

</details>

### Pool existing members

When `existing_full_msas` are given, their members (gaps removed) are pooled with the sample's input sequences, so that the existing families keep the old members that still hit.
A member `seq/<start>-<end>` is skipped if its region lies inside an input sequence of the same protein `seq` (a name without a range is the whole protein) or inside another member, so exact and nested duplicates are pooled once; partially overlapping members are kept.
Pooled members that no family hits again are dropped; only input sequences without hits go on to create new families. The pool is an intermediate file and not published.

### hmmer for updating families

<details markdown="1">
<summary>Output files</summary>

- `intermediates/update_families/`
  - `hmmer/`
    - `concatenated/`
      - `<samplename>.hmm.gz`: (optional) concatenated compressed HMM models for all families in a given sample, to be used as input for hmmsearch, to determine which families will be updated with new sequences
    - `hmmsearch/`
      - `<samplename>/`
        - `<samplename>.domtbl.gz`: (optional) hmmsearch results of the pooled sequences against existing families' HMMs
  - `split_family_hits/`
    - `hits/`
      - `<family_id>.faa`: (optional) hit sequences for each existing family, cut to the hit envelope
  - `unassigned/`
    - `<samplename>_unassigned.faa.gz`: (optional) input sequences in no updated family, which will be passed to normal execution mode to create new families
- `families/`
  - `<samplename>/`
    - `<samplename>_passed_through_existing_families.tsv`: existing families passed through as given, with the reason (`no hits`, or `no recruits` when the rebuilt HMM recruited nothing); header only if every family was updated

</details>

The `update_families` execution mode is run for samples with `existing_hmms` in the input samplesheet.
The `hmmer/hmmsearch` module is used to match the pooled sequences against the existing family models.
Families with hits are rebuilt (see [Rebuilding updated families](#rebuilding-updated-families)); families without hits, or whose rebuilt HMM recruits nothing, pass through as given (existing HMM into the sample's HMM library, existing seed and full MSA) and are listed in `families/<samplename>/<samplename>_passed_through_existing_families.tsv`. An input sequence is unassigned unless an updated family holds a member cut from it, so sequences only the rebuilt HMMs recruit stay in their family instead of also creating new ones.

[hmmer](https://github.com/EddyRivasLab/hmmer) is a suite of tools for searching sequence databases for homologs with profile hidden Markov models.

### MMseqs2 for updating families

<details markdown="1">
<summary>Output files</summary>

- `intermediates/mmseqs/`
  - `update_families/`
    - `mmseqs_createtsv/`
      - `<samplename>/`
        - `<family_id>.tsv`: tab-separated table containing 2 columns; the first one with the cluster representative sequences, and the second with the cluster members
    - `mmseqs_createdb/`
      - `<samplename>/`
        - `<family_id>/`
          - `*`: (optional) mmseqs format db of fasta sequences
    - `mmseqs_linclust/`
      - `<samplename>/`
        - `<family_id>/`
          - `*`: (optional) mmseqs format clustered db
    - `mmseqs_cluster/`
      - `<samplename>/`
        - `<family_id>/`
          - `*`: (optional) mmseqs format clustered db

</details>

If `--skip_sequence_redundancy_removal` is set to `false`, the mmseqs suite strictly clusters each family's hits, keeping a non redundant set to build the new seed MSA from.

[MMseqs2](https://github.com/soedinglab/MMseqs2) clusters amino acid fasta files via either the 'cluster' or the 'linclust' algorithms.
Both run with `--linclust-version 1` (see [usage](usage.md#parameter-specifications)).

### Rebuilding updated families

<details markdown="1">
<summary>Output files</summary>

- `intermediates/update_families/`
  - `seed_msa/`
    - `raw/`
      - `famsa_align/` or `mafft_align/`
        - `<samplename>/`
          - `<family_id>.{aln,fas}`: new family seed MSA
      - `trimmed/`
        - `<samplename>/`
          - `<family_id>.aln`: gap-clipped new seed MSA (FASTA format), rows that lost residues renamed `<sequence>/<start>-<end>` to the residues they hold. Not written when `--skip_seed_msa_trimming` is set
  - `hmm/`
    - `raw/`
      - `hmmer_hmmbuild/`
        - `<samplename>/`
          - `<family_id>.hmm.gz`: compressed new family HMM
  - `hmmer/`
    - `hmmsearch/`
      - `<samplename>/`
        - `<family_id>.domtbl.gz`: (optional) recruiting hmmsearch results of the new HMM against the pool
  - `fasta/`
    - `hmmsearch_filtered_recruited/`
      - `<samplename>/`
        - `<family_id>.faa.gz`: (optional) recruited sequences of the new full MSA
  - `full_msa/`
    - `raw/`
      - `hmmer_hmmalign/`
        - `<samplename>/`
          - `<family_id>.sto.gz`: compressed new family full MSA produced by hmmalign

</details>

Each updated family is rebuilt like a newly created one (see [FAMSA](#famsa-aligner), [mafft](#mafft-aligner), [ClipKIT](#clipkit) and [hmmer](#hmmer)), keeping its family name:
its (non redundant) hits are aligned into a new seed MSA, optionally trimmed, built into a new HMM, and the new HMM recruits the family's full MSA from the same pool of input sequences and existing members.
With `--skip_recruiting`, the new seed MSA also serves as the full MSA.
With `--skip_update_refinement`, families are not rebuilt: the existing HMM is kept and aligns the family's hits into the new full MSA (`intermediates/update_families/full_msa/raw/hmmer_hmmalign/`), and no new seed MSA or HMM is written.
The updated families then go through [redundancy removal](#hmmer-for-redundancy-removal) with the created families, so their final seed MSAs, HMMs and full MSAs are published with them (see [Final families](#final-families)).
Hits on sequences already named `<sequence>/<start>-<end>` (e.g. pooled existing members) are named in the parent sequence's coordinates.

### CMAPLE

<details markdown="1">
<summary>Output files</summary>

- `phylogeny/`
  - `<samplename>/`
    - `<family_name>.treefile`: the maximum parsimonious likelihood estimation phylogenetic tree of full MSA family sequences in Newick format.
    - `<family_name>.log`: a log file containing detailed information about the tree reconstruction process.

</details>

[CMAPLE](https://github.com/iqtree/cmaple) MAximum Parsimonious Likelihood Estimation in C/C++.

With `--run_phylogenetic_inference`, the full MSA treefiles will be calculated for the final protein families.
The generated treefiles can be visualized externally with any Newick phylogenetic tree viewer.

### Final families

<details markdown="1">
<summary>Output files</summary>

- `families/`
  - `samplesheet.csv`: `id,fasta` of each sample's `<samplename>_reps.faa` (see [Downstream samplesheet](#downstream-samplesheet))
  - `<samplename>/`
    - `<samplename>.lib.gz`: compressed HMM library of every final family of the sample (created after redundancy removal, updated, and passed through)
    - `<samplename>_seed_msas.tar.gz`: their seed MSAs (families without one, e.g. updated with `--skip_update_refinement` and no provided seed, are absent)
    - `<samplename>_full_msas.tar.gz`: their full MSAs (aligned FASTA)
    - `<samplename>_faa.tar.gz`: their member sequences (FASTA)
    - `<samplename>_members.tsv`: 2-column TSV file with family ids and all sequence member ids
    - `<samplename>_reps.faa`: fasta file of all family representative sequences (one sequence per family)
    - `<samplename>_meta_mqc.csv`: CSV file with metadata to print with MultiQC (column headers: Sample Name,Family Id,Size,Representative Length,Representative Id,Region,Sequence)
    - `<samplename>_merged_families.tsv`, `<samplename>_passed_through_existing_families.tsv`, `redundancy/`: see [hmmer for redundancy removal](#hmmer-for-redundancy-removal) and [hmmer for updating families](#hmmer-for-updating-families)

</details>

Every final family of a sample is included: created, updated, and passed-through families (passed-through families given with a full MSA also have members, the degapped rows of that full MSA).
The library and the MSA archives have the shape of the samplesheet's `existing_hmms`, `existing_seed_msas` and `existing_full_msas` columns, so a later run can update these families with new sequences (see [Updating existing families](usage.md#updating-existing-families)).
The `*_meta_mqc.csv` file is used to report family metadata and statistics in the browser, via the MultiQC software.
The `*_reps.faa` protein fasta file contains all family representative sequences in one place.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

The pipeline's own sections follow the families through the run:

- **SeqFu stats** (`Before preprocessing`, `After preprocessing`): sequence statistics of each sample's input, one row per sample.
- **Family generation**, counting families as generated, before redundancy removal and merging. Both algorithms report the same sections: Families In and % Successful in the general statistics, Family outcomes (successful, or the discard reason), Full MSA size and Model length; updates add Model length change.
  - `--family_generation_algorithm iterative`: the `mgnifam` section, one sample per chunk (`<id>_<chunk>`), from mgnifam's run summaries (needs MultiQC 1.36).
  - `--family_generation_algorithm standard`: the `Family generation` section, one sample per input (`<id>`).
  - Updated families (always the standard engine, with either algorithm): `Family generation`, one sample per updated input (`<id>_updated`). Family outcomes lists the existing families that passed through unchanged (`no hits`, `no recruits`).
  - With both algorithms in one report (iterative creation plus updates), the general statistics show each section's Families In and % Successful in its own column.
- **Redundancy removal**: per sample, the families entering family redundancy removal and merging, split into final, removed as redundant and merged away (the source families of the merges that produced a family, minus the merged families built from them).
- **Family Metadata**: the final families, one row per family (`multiqc_data/multiqc_family_metadata.txt`): Sample, Family Id, Size, Representative Length, Representative Id, Region, Sequence. Region is the representative's `start-end` within its source sequence (`1-<length>` when the representative is a whole sequence).

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.

### Downstream samplesheet

<details markdown="1">
<summary>Output files</summary>

- `families/`
  - `samplesheet.csv`: samplesheet with two columns, `id` (the sample name) and `fasta` (the path to the sample's `<samplename>_reps.faa`), to be used as the input of `nf-core/proteinfold` or `nf-core/proteinannotator`

</details>

[nf-core/proteinfold](https://nf-co.re/proteinfold) is a bioinformatics best-practice analysis pipeline for protein 3D structure prediction. An `nf-core/proteinfold` run command would look something like this:

```
nextflow run proteinfold -profile singularity,gpu --input /path/to/proteinfamilies/results/families/samplesheet.csv --outdir result --split_fasta --use_gpu true --mode alphafold2 --alphafold2_mode split_msa_prediction --alphafold2_db '/path/to/alphafold_db' --alphafold2_params_link '/path/to/alphafold_db/' --foldseek_search easysearch --foldseek_db pdb --foldseek_db_path '/path/to/foldseek/8-ef4e960/pdb/'
```

[nf-core/proteinannotator](https://nf-co.re/proteinannotator) is a bioinformatics pipeline that runs statistics of input protein fasta files and identifies the function of proteins based on their sequence data, using state-of-the-art protein annotation tools such as InterProScan. An `nf-core/proteinannotator` run command would look something like this:

```
nextflow run proteinannotator -profile singularity --input /path/to/proteinfamilies/results/families/samplesheet.csv --outdir result
```

For more information, visit the usage pages of [nf-core/proteinfold](https://nf-co.re/proteinfold/dev/docs/usage) and [nf-core/proteinannotator](https://nf-co.re/proteinannotator/dev/docs/usage).
