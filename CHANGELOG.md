# nf-core/proteinfamilies: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v3.0.0 - Feta - [2026/12/18]

### :warning: Major enhancements

- The `iterative` algorithm (`--family_generation_algorithm iterative`) is experimental: not yet benchmarked against the `standard` algorithm, with either MMseqs2 clustering version (`--linclust-version 1` or Linclust2); `standard` stays the default.
- Updates rebuild each family with hits (new seed MSA, HMM and full MSA) from the new sequences plus the old members, and updated families go through redundancy removal and merging with the new ones.
- Every run writes each sample's final families to `families/<id>/`: an HMM library and seed MSA, full MSA and FASTA archives, ready to update in a later run.
- The MultiQC report shows family generation (both algorithms and updates) and redundancy removal for each sample.
- Family members keep the coordinates of their source protein (`<sequence>/<start>-<end>`), also after seed MSA trimming.
- Fixes that change results: updates with a gzipped FASTA searched only the first existing family, and updated families could differ between identical runs.
- Breaking: new samplesheet columns (`id,fasta,existing_hmms,existing_seed_msas,existing_full_msas`), parameters renamed by pipeline stage, and new output paths (tables below). Intermediate files are only published with `--save_intermediates`.

### `Added`

- [#208](https://github.com/nf-core/proteinfamilies/pull/208)
  - The family metadata table (`families/<id>/<id>_meta_mqc.csv`, MultiQC `Family Metadata`) has a `Region` column: the representative's `start-end` within its source sequence, `1-<length>` when it is a whole sequence ([#119](https://github.com/nf-core/proteinfamilies/issues/119)). (by @vagkaratzas)
  - With `--family_generation_algorithm iterative`, mgnifam's per-chunk run summaries (`*_mgnifam_stats.json`) go to MultiQC, which reports them (family outcomes, full MSA size, model length) from MultiQC 1.36 on. Summaries of merged families' re-runs are left out, as they would count those families twice. (by @vagkaratzas)
  - With `--family_generation_algorithm standard`, the MultiQC report gets the same sections for the created families, one sample per input under `Family generation`: Families In and % Successful in the general stats, Family outcomes (successful, or discarded as `no recruits`), Full MSA size and Model length (local module `GENERATION_STATS`). (by @vagkaratzas)
  - Updated families (standard engine, with either algorithm) get the same sections as `<id>_updated`, plus Model length change; Family outcomes lists the existing families that passed through (`no hits`, `no recruits`). A samplesheet id equal to an update-routed sample's `<id>_updated` stops the run, as both would share one report sample. (by @vagkaratzas)
  - New MultiQC section `Redundancy removal`: per sample, the families entering family redundancy removal and merging split into final, removed as redundant and merged away. (by @vagkaratzas)
  - `docs/output.md` describes the MultiQC report's sections by pipeline stage. (by @vagkaratzas)
- [#202](https://github.com/nf-core/proteinfamilies/pull/202)
  - Updated families go through redundancy removal together with the sample's created families: an updated family is never removed (a created family redundant with it is, two redundant updated families are both kept), and it can merge with similar families, recruiting from the update pool. With `--skip_update_refinement`, updated families are never merged, so their existing HMMs are kept. (by @vagkaratzas)
  - Added `--family_redundancy_removal` and `--family_merging` (`all` by default, `created_only` or `none`): `created_only` leaves updated families out of the family redundancy check (created families may then duplicate them) or out of merging. (by @vagkaratzas)
  - Merged families are listed with the families they replace in `families/<id>/<id>_merged_families.tsv`. (by @vagkaratzas)
  - Added `--merged_family_name` (`existing` by default, or `new`): a merged family holding an updated family keeps its name, so it keeps its identity across updates (standard algorithm). A merge holds at most one updated family, so existing families are never merged together. (by @vagkaratzas)
  - Passed-through families with a provided full MSA get its degapped members as their family FASTA (written by `POOL_EXISTING_MEMBERS`), so they are listed in the family members and representatives. (by @vagkaratzas)
- [#198](https://github.com/nf-core/proteinfamilies/pull/198)
  - Each sample's final families (created, updated and passed through) are written to `families/<id>/` as an HMM library (`<id>.lib.gz`) and `<id>_{seed_msas,full_msas}.tar.gz` archives, ready to be given as `existing_*` columns to update them in a later run (nf-core `tar` module). (by @vagkaratzas)
  - Added `--skip_update_refinement` (default `false`): updated families keep their existing HMM, which aligns its hits into the new full MSA, and a provided seed MSA passes through unchanged. (by @vagkaratzas)
  - Existing families without any hit during an update, or whose rebuilt HMM recruits nothing, pass through as given (their HMM, seed and full MSA) and are listed with the reason in `families/<id>/<id>_passed_through_existing_families.tsv`. A sample without any hit no longer crashes `BRANCH_HITS_FASTA`: all its sequences go to family creation. (by @vagkaratzas)

### `Changed`

- [#225](https://github.com/nf-core/proteinfamilies/pull/225) - Release review: docs fixed and restructured, v2 to v3 migration tables moved here from `docs/usage.md`, parameter guidance moved into the schema help, `iterative` marked experimental, local module `meta.yml` links no longer point to a branch, and `awsfulltest` pins nf-schema 2.7.3. (by @vagkaratzas)
- [#220](https://github.com/nf-core/proteinfamilies/pull/220)
  - Updated nf-core modules and subworkflows (tool versions in the table below). (by @vagkaratzas)
  - MMseqs2 20 clusters with `--linclust-version 1`: its new default, Linclust2, gives different families and has not been benchmarked here. Clusters are close to those of MMseqs2 18 but not identical, so clusters near the size threshold can come or go (on the `test_update` profile, two update samples create one family instead of two). (by @vagkaratzas)
- [#217](https://github.com/nf-core/proteinfamilies/pull/217) - nf-core tools template update to 4.2.2. (by @vagkaratzas)
- [#211](https://github.com/nf-core/proteinfamilies/pull/211) - nf-core tools template update to 4.2.1. (by @vagkaratzas)
- [#208](https://github.com/nf-core/proteinfamilies/pull/208)
  - SeqFu stats in the MultiQC report: one section per preprocessing stage (`Before preprocessing`, `After preprocessing`) with one row per sample id, instead of one `SeqFu stats` section per sample and stage named after the FASTA file. (by @vagkaratzas)
- [#207](https://github.com/nf-core/proteinfamilies/pull/207) - Updated the metro maps to v3.0.0: nf-core module stations only, solid lines for steps run per sample and dotted for steps run per family, updated families rejoining the clustering and family generation steps, and the new inputs and outputs. (by @vagkaratzas)
- [#205](https://github.com/nf-core/proteinfamilies/pull/205) - **Breaking:** parameters and outputs cleanup (see the Parameters and Output paths tables below).
  - Removed `--hmmsearch_write_target` and `--hmmsearch_write_domain`: the per-domain table is always needed, the per-target table was never used. (by @vagkaratzas)
  - Parameters renamed by pipeline stage (`clustering_*`, `iterative_*`, `seed_msa_trimming_*`, `search_*`, `recruit_*`, `family_redundancy_*`, `family_similarity_*`, `seq_redundancy_*`), with names that do not depend on the tool (e.g. `--hmmsearch_query_length_threshold` → `--recruit_min_model_coverage`, `--skip_additional_sequence_recruiting` → `--skip_recruiting`). (by @vagkaratzas)
  - `--remove_duplicates_on_sequence` is replaced by `--deduplicate_by` (`name` by default, or `sequence`). (by @vagkaratzas)
  - `--skip_phylogenetic_inference` (default `true`) is replaced by `--run_phylogenetic_inference` (default `false`): opt-in steps are `run_*`, default-on steps `skip_*`. (by @vagkaratzas)
  - Final results are published at paths that no longer depend on parameters: each sample's final families (created, updated and passed through) in `families/<id>/`, as an HMM library (`<id>.lib.gz`) and seed MSA, full MSA and FASTA archives (new `TAR_FASTA`), with `<id>_members.tsv`, `<id>_reps.faa`, `<id>_meta_mqc.csv`, merge and pass-through reports, and `redundancy/`; initial clustering in `clustering/<id>/`, trees in `phylogeny/<id>/`. Every other file is an intermediate, published under `intermediates/` only with the new `--save_intermediates`, which replaces the seven `--save_*` parameters. `--save_non_redundant_seqs_fasta` is removed (family FASTA always archived), and so is `<id>_hmms.tar.gz` (the library is used as `existing_hmms`). (by @vagkaratzas)
  - The two downstream samplesheets (`proteinfold/`, `proteinannotator/`, each with a copy of the reps FASTA) are replaced by one always-written `families/samplesheet.csv`; `--skip_proteinfold_samplesheet` and `--skip_proteinannotator_samplesheet` are removed. (by @vagkaratzas)
  - Amino acid FASTA files written by the pipeline end in `.faa`: the preprocessed input `qc/<id>/<id>.faa`, the family FASTA archive `families/<id>/<id>_faa.tar.gz`, and the outputs of local modules `FILTER_RECRUITED`, `EXTRACT_UNASSIGNED_SEQS`, `POOL_EXISTING_MEMBERS` and `SPLIT_FAMILY_HITS`. Intermediates written by nf-core modules (seqkit, mgnifam) keep `.fasta`. (by @vagkaratzas)
  - Removed the `test_multi_sample_with_gz` profile: `test_update` already runs several samples, one with a gzipped FASTA. (by @vagkaratzas)
  - Pipeline parameters are typed in a `params` block of `main.nf`, so boolean and number values given on the command line (e.g. `--skip_preprocessing`, `--min_seq_length 50`) pass validation with Nextflow 26.04's strict parser; `nextflow.config` keeps only the parameters the config reads. The `nextflow_config` and `schema_params` nf-core lint tests are off until nf-core/tools supports typed parameters. (by @vagkaratzas)
- [#202](https://github.com/nf-core/proteinfamilies/pull/202) - **Breaking:** `--skip_family_redundancy_removal` and `--skip_family_merging` are replaced by `--family_redundancy_removal none` and `--family_merging none`. (by @vagkaratzas)
- [#202](https://github.com/nf-core/proteinfamilies/pull/202) - **Breaking:** updated families' final files are published with the created families' (`families/<id>/`, intermediates under `intermediates/`, e.g. `intermediates/hmm/filtered/`); `update_families/family_reps/` and `update_families/full_msa/raw/hhsuite_reformat/` are removed. `FILTER_NON_REDUNDANT_FAMS` keeps files of every format it is given. (by @vagkaratzas)
- [#202](https://github.com/nf-core/proteinfamilies/pull/202) - Existing HMM `NAME`s may only contain letters, digits, `.`, `_` and `-`, as they become file names and shell arguments; `SPLIT_HMMS` stops the pipeline otherwise (it only rejected `/` before). (by @vagkaratzas)
- [#198](https://github.com/nf-core/proteinfamilies/pull/198) - **Breaking:** samplesheet v3 and update rework (standard engine).
  - Samplesheet columns are now `id,fasta,existing_hmms,existing_seed_msas,existing_full_msas` (was `sample,fasta,existing_hmms_to_update,existing_msas_to_update`). Existing HMMs alone route a sample to the update path; both MSA archives are optional, and MSAs without HMMs fail validation. (by @vagkaratzas)
  - Existing HMMs may be given as a `.tar.gz` archive of HMM files or as one HMM library (`.hmm`, `.lib`, plain or gzipped, e.g. a previous run's `<id>.lib.gz`); local module `SPLIT_HMMS` writes one gzipped `<NAME>.hmm.gz` per model, so each model is a family named by its `NAME` and unchanged families mix with rebuilt ones in the HMM library. Each seed and full MSA file must be named after an HMM `NAME`, no family may be given twice, and existing families may not be named like the families the run creates for the sample (`<id>_<number>...`); the pipeline stops otherwise. Sample `id`s must be unique, and unknown samplesheet columns (e.g. v2 column names) fail validation instead of being ignored. (by @vagkaratzas)
  - Updated families are rebuilt like created ones (`GENERATE_FAMILIES`): their hits give a new (trimmed) seed MSA and HMM, which recruits the new full MSA (hmmalign, reformatted to aligned FASTA like created families' full MSAs) from the input sequences pooled with the members of the existing full MSAs (aligned FASTA or Stockholm). `--skip_additional_sequence_recruiting` and the hmmsearch/recruiting `save_*` params now also apply to updated families. Existing full-MSA members are searched again rather than re-aligned blindly, and never create new families. Input sequences go to family creation only if no updated family holds them, so sequences recruited by a rebuilt HMM no longer also create new families. A member is pooled only if its region is not already inside an input sequence of the same protein or inside another member (exact and nested duplicates pooled once, partial overlaps kept); seed MSAs are never searched. (by @vagkaratzas)
  - Added a `test_update` pipeline nf-test (update samples with each combination of existing files, run together with a create-only sample; archives checked by member content). (by @vagkaratzas)
  - Updated family intermediates moved to `intermediates/update_families/{seed_msa,hmm,full_msa}/raw/<tool>/<id>/` (as created families); `update_families/fasta/<id>/` removed. (by @vagkaratzas)
  - Local module `BRANCH_HITS_FASTA` renamed to `SPLIT_FAMILY_HITS`: it only splits the hits per family now, unassigned input sequences come from `EXTRACT_UNASSIGNED_SEQS`. (by @vagkaratzas)
- [#197](https://github.com/nf-core/proteinfamilies/pull/197) - **Breaking:** seed MSAs are trimmed inside `ALIGN_SEQUENCES`, full MSAs never (except with `--skip_additional_sequence_recruiting`, where the seed MSA is also the full MSA); `--skip_msa_trimming` renamed to `--skip_seed_msa_trimming`, `--clipkit_out_format` and `--save_update_families_{pre_clipped,clipped}_fasta` removed, `clipkit/` output folders renamed to `trimmed/` (`.aln`). Family FASTA files now always match their full MSA. Added a `test_mgnifam` pipeline nf-test. (by @vagkaratzas)

### `Fixed`

- [#225](https://github.com/nf-core/proteinfamilies/pull/225)
  - With `--run_phylogenetic_inference`, existing families passed through an update with a full MSA get a tree too; Stockholm full MSAs are reformatted to aligned FASTA for CMAPLE first. `test_update` now runs CMAPLE. (by @vagkaratzas)
  - Redundancy removal keeps two families apart when they share a representative sequence: a larger family's hits on it counted for one of them only, so only that one was flagged redundant. (by @vagkaratzas)
- [#218](https://github.com/nf-core/proteinfamilies/pull/218)
  - With `--family_generation_algorithm iterative`, merges no longer fail with exit 3 (`duplicate names in alignment sequences`) or come out empty: the merged cluster lists each member once, by protein, without the `/<start>-<end>` of its seed records ([#213](https://github.com/nf-core/proteinfamilies/issues/213), [#215](https://github.com/nf-core/proteinfamilies/issues/215)). (by @vagkaratzas)
  - A merge that produces no family (its model recruits nothing, or mgnifam discards it) keeps its source families instead of dropping them; `<id>_merged_families.tsv` and the MultiQC `Merged away` count list only the merges that produced a family ([#214](https://github.com/nf-core/proteinfamilies/issues/214)). (by @vagkaratzas)
- [#210](https://github.com/nf-core/proteinfamilies/pull/210) - The `test` profile's 2- and 3-minute task time limits are raised to 5 minutes, the smallest `test_full` limit: on the local executor the limit includes pulling the task's container image, so tasks were killed on a cold image cache, and Nextflow before 26.10.0 then aborts the whole run ([#209](https://github.com/nf-core/proteinfamilies/issues/209)). (by @danilomonge)
- [#208](https://github.com/nf-core/proteinfamilies/pull/208) - A created cluster (or merged family) whose HMM recruits no sequence no longer leaves its HMM in `<id>.lib.gz` and its seed MSA in `<id>_seed_msas.tar.gz` without a family to match. (by @vagkaratzas)
- [#198](https://github.com/nf-core/proteinfamilies/pull/198)
  - Updated families no longer change between identical runs: `BRANCH_HITS_FASTA` wrote each family's hits in Python set order, which varies per run, so seed alignments, HMMs and full MSAs could differ. Hits are now written sorted. (by @vagkaratzas)
  - Fixed samplesheet rows with existing HMMs but no MSAs (or the reverse) being silently dropped: they matched neither the create nor the update path. (by @vagkaratzas)
  - Input sequences already named `<sequence>/<start>-<end>` give family members, when creating and when updating families, named in the parent sequence's coordinates (`seqA/10-200` hit on 3-180 → `seqA/12-189`) instead of nested ranges (`seqA/10-200/3-180`); overlapping slices of one protein hit on shared residues give that member once (merging such slices is tracked in [#201](https://github.com/nf-core/proteinfamilies/issues/201)). During updates, such a sequence was also written to the unassigned sequences despite its hit. (by @vagkaratzas)
  - Fixed updates silently searching only the first existing family when the sample FASTA is gzipped: HMMER cannot rewind a gzip stream between query HMMs, so the FASTA is now decompressed before `hmmsearch`. (by @vagkaratzas)
- [#197](https://github.com/nf-core/proteinfamilies/pull/197) - Trimmed MSA rows that lost residues are renamed `<sequence>/<start>-<end>` to the residues they still hold; untouched rows keep their name ([#119](https://github.com/nf-core/proteinfamilies/issues/119)). (by @vagkaratzas)

### `Dependencies`

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| mgnifam | 4.0.0            | 4.1.0       |
| mmseqs2 | 18.8cc5c         | 20.ae60e    |

### Parameters

| Old parameter                                    | New parameter                            |
| ------------------------------------------------ | ---------------------------------------- |
| `--cluster_seq_identity`                         | `--clustering_min_seq_identity`          |
| `--cluster_coverage`                             | `--clustering_min_coverage`              |
| `--cluster_cov_mode`                             | `--clustering_cov_mode`                  |
| `--cluster_size_threshold`                       | `--clustering_min_cluster_size`          |
| `--clusters_per_chunk`                           | `--iterative_clusters_per_chunk`         |
| `--skip_msa_trimming`                            | `--skip_seed_msa_trimming`               |
| `--trim_ends_only`                               | `--seed_msa_trimming_ends_only`          |
| `--gap_threshold`                                | `--seed_msa_trimming_max_gap_fraction`   |
| `--skip_additional_sequence_recruiting`          | `--skip_recruiting`                      |
| `--hmmsearch_evalue_cutoff`                      | `--search_evalue_cutoff`                 |
| `--hmmsearch_query_length_threshold`             | `--recruit_min_model_coverage`           |
| `--hmmsearch_family_redundancy_length_threshold` | `--family_redundancy_min_model_coverage` |
| `--hmmsearch_family_similarity_length_threshold` | `--family_similarity_min_model_coverage` |
| `--skip_family_redundancy_removal`               | `--family_redundancy_removal none`       |
| `--skip_family_merging`                          | `--family_merging none`                  |
| `--cluster_seq_identity_for_redundancy`          | `--seq_redundancy_min_seq_identity`      |
| `--cluster_coverage_for_redundancy`              | `--seq_redundancy_min_coverage`          |
| `--cluster_cov_mode_for_redundancy`              | `--seq_redundancy_cov_mode`              |
| `--remove_duplicates_on_sequence`                | `--deduplicate_by sequence`              |
| `--skip_phylogenetic_inference false`            | `--run_phylogenetic_inference`           |
| `--save_mmseqs_db`                               | `--save_intermediates`                   |
| `--save_mmseqs_clustering`                       | `--save_intermediates`                   |
| `--save_mmseqs_chunked_fasta`                    | `--save_intermediates`                   |
| `--save_hmmsearch_results`                       | `--save_intermediates`                   |
| `--save_hmmsearch_filtered_fasta`                | `--save_intermediates`                   |
| `--save_iterative_family_metadata`               | `--save_intermediates`                   |
| `--save_non_redundant_fams_fasta`                | `--save_intermediates`                   |
| `--clipkit_out_format`                           |                                          |
| `--hmmsearch_write_target`                       |                                          |
| `--hmmsearch_write_domain`                       |                                          |
| `--save_non_redundant_seqs_fasta`                |                                          |
| `--save_update_families_pre_clipped_fasta`       |                                          |
| `--save_update_families_clipped_fasta`           |                                          |
| `--skip_proteinfold_samplesheet`                 |                                          |
| `--skip_proteinannotator_samplesheet`            |                                          |
|                                                  | `--merged_family_name`                   |
|                                                  | `--skip_update_refinement`               |

> **NB:** Parameter has been **updated** if both old and new parameter information is present.
> **NB:** Parameter has been **added** if just the new parameter information is present.
> **NB:** Parameter has been **removed** if new parameter information isn't present.
> An old name on the command line is ignored with a warning, and the run uses the default.

### Output paths

| Old path                                                      | New path                                               |
| ------------------------------------------------------------- | ------------------------------------------------------ |
| `hmm/library/<id>.lib.gz`                                     | `families/<id>/<id>.lib.gz`                            |
| `archives/<id>/<id>_hmms.tar.gz`                              | `families/<id>/<id>.lib.gz`                            |
| `seed_msa/filtered/`                                          | `families/<id>/<id>_seed_msas.tar.gz`                  |
| `full_msa/filtered/`                                          | `families/<id>/<id>_full_msas.tar.gz`                  |
| `fasta/non_redundant_sequences_filtered/`                     | `families/<id>/<id>_faa.tar.gz`                        |
| `hmm/filtered/`                                               | `families/<id>/<id>.lib.gz`                            |
| `family_reps/<id>/<id>.tsv`                                   | `families/<id>/<id>_members.tsv`                       |
| `family_reps/<id>/<id>_reps.faa`                              | `families/<id>/<id>_reps.faa`                          |
| `family_reps/<id>/<id>_meta_mqc.csv`                          | `families/<id>/<id>_meta_mqc.csv`                      |
| `remove_redundancy/<id>/`                                     | `families/<id>/redundancy/`                            |
| `remove_redundancy/merge_families/<id>/pooled_components.txt` | `families/<id>/redundancy/pooled_components.txt`       |
| `remove_redundancy/merged_families/`                          | `families/<id>/`                                       |
| `update_families/passed_through_families/`                    | `families/<id>/`                                       |
| `proteinfold/, proteinannotator/`                             | `families/samplesheet.csv`                             |
| `mmseqs/initial_clustering/mmseqs_createtsv/<id>.tsv`         | `clustering/<id>/<id>.tsv`                             |
| `<id>_clustering_distribution_mqc.csv`                        | `clustering/<id>/<id>_clustering_distribution_mqc.csv` |
| `phylogeny/cmaple/<id>/`                                      | `phylogeny/<id>/`                                      |

> **NB:** Every other output is an intermediate, published under `intermediates/` (same sub-path as before) only with `--save_intermediates`.

## v2.6.0 - [2026/10/01]

### `Changed`

- [#192](https://github.com/nf-core/proteinfamilies/pull/192)
  - Updated nf-core modules and subworkflows to latest. `mgnifam` 4.0.0 now also writes a `<chunk>_mgnifam_stats.json` run summary, published with `--save_intermediates`, and renames and reorders the columns of `<chunk>_metadata.csv`. Since mgnifam 3.0.0 a chunk in which a family crashed internally exits `3`, which stops the pipeline. (by @vagkaratzas)
  - Added missing Font Awesome icons to the parameters and parameter groups of `nextflow_schema.json` ([#185](https://github.com/nf-core/proteinfamilies/issues/185)). (by @vagkaratzas)
- [#189](https://github.com/nf-core/proteinfamilies/pull/189) - nf-core tools template update to 4.1.0. (by @vagkaratzas)

### `Fixed`

- [#193](https://github.com/nf-core/proteinfamilies/pull/193)
  - Family numbering and member order no longer follow the unstable row order of the MMseqs2 clustering TSV: clusters are sorted by representative ID and members by ID, so repeated runs give identically named families and representatives. (by @vagkaratzas)
  - Fixed the Nextflow head job running out of heap (`java.lang.OutOfMemoryError: Java heap space`) on large samples: each `MERGE_FAMILIES:MERGE_SEEDS` task now stages only the seed MSAs of its own pool instead of every seed MSA of the sample ([#191](https://github.com/nf-core/proteinfamilies/issues/191)). (by @vagkaratzas)
  - Fixed sample and family names containing dots (e.g. sample `run.v2`, or Pfam-style `PF00069.29` families in the update tarballs) being cut at their first dot when family IDs are read from file names. This crashed family redundancy removal and the iterative algorithm, kept redundant families, paired each updated family's new hits with other families' MSAs, and wrote wrong family IDs to the members TSVs and the MultiQC family table. Family IDs now drop only `.gz` and the last extension. (by @vagkaratzas)

### `Dependencies`

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| mgnifam | 2.0.0            | 4.0.0       |

## v2.5.0 - [2026/08/11]

### `Added`

- [#182](https://github.com/nf-core/proteinfamilies/pull/182) - Added an alternative, iterative family generation algorithm, selectable with `--family_generation_algorithm iterative`. It hands whole chunks of clusters (`--clusters_per_chunk`) to `mgnifam`, which repeats HMM building, sequence recruitment and realignment per cluster until each family converges or is discarded. Applies to both newly created and merged families. (by @vagkaratzas)

### `Fixed`

- [#182](https://github.com/nf-core/proteinfamilies/pull/182) - Fixed `MERGE_FAMILIES:MERGE_SEEDS` using the first sample's seed MSAs for every sample: pooled families are now paired with their own sample's seeds. (by @vagkaratzas)
- [#177](https://github.com/nf-core/proteinfamilies/pull/177)
  - Fixed `OSError: [Errno 36] File name too long` in `MERGE_FAMILIES:MERGE_SEEDS` when a pool combines many families: `merged_id` now collapses to a stable hash once the readable form would exceed the filesystem name-length limit. (by @vagkaratzas, bug reported by @Yixuan39)
  - Fixed `FAMSA_ALIGN` aborting with exit status 134 on merged families: `MERGE_SEEDS` now drops all-gap records, which `CLIPKIT` can leave behind when a member's residues all fall in trimmed columns, and which FAMSA cannot realign. (by @vagkaratzas, bug reported by @Yixuan39)

### `Changed`

- [#186](https://github.com/nf-core/proteinfamilies/pull/186) - Raw family HMMs are now published under a subfolder named after the tool that built them, `hmm/raw/hmmer_hmmbuild/` or `hmm/raw/mgnifam/`, matching how the seed and full MSA outputs are already organised. (by @vagkaratzas, suggested by @nickp60)
- [#186](https://github.com/nf-core/proteinfamilies/pull/186) - Restricted samplesheet sample names to letters, digits, dots, underscores and dashes. Family names are parsed back out of file names with `split("<sample>_")`, which takes a regex, so a sample name carrying a regex metacharacter could mis-split; the sample name also builds output paths. (by @vagkaratzas, raised by @erikrikarddaniel)
- [#182](https://github.com/nf-core/proteinfamilies/pull/182) - Updated `CHUNK_CLUSTERS` and `MERGE_SEEDS` to optionally output `TSV`, required by the iterative family generation subworkflow. (by @vagkaratzas)
- [#179](https://github.com/nf-core/proteinfamilies/pull/179) - nf-core tools template update to 4.0.3. (by @vagkaratzas)

### `Dependencies`

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| seqkit  | 2.9.0            | 2.13.0      |
| mgnifam | -                | 2.0.0       |
| gunzip  | -                | 1.13        |

## v2.4.0 - [2026/06/09]

### `Changed`

- [#171](https://github.com/nf-core/proteinfamilies/pull/171)
  - Updated nf-core modules and subworkflows to latest, removing all remaining ch_versions. (by @vagkaratzas)
  - Updated pipeline-level nf-schema to 2.7.2. (by @vagkaratzas)
- [#170](https://github.com/nf-core/proteinfamilies/pull/170) - Updated local modules to versions topic output. (by @vagkaratzas)

### `Dependencies`

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| multiqc | 1.34             | 1.35        |

## v2.3.0 - [2026/05/06]

### `Added`

- [#159](https://github.com/nf-core/proteinfamilies/pull/159) - Added functionality to generate a HMM library file (compressed) with its respective final protein families HMMs, per input sample. Family library files can be found at `hmm/library` (by @juanfmx2) (Hackathon 2026)
- [#154](https://github.com/nf-core/proteinfamilies/pull/154) - Added optional save parameters for `update_families` mode: `--save_update_families_pre_clipped_fasta`, and `--save_update_families_clipped_fasta` (with gaps removed) to save FASTA files from updated family MSAs at various stages of the subworkflow (`update_families/fasta/pre_clipped/`, `update_families/fasta/pre_clipped_non_redundant_sequences/`, and `update_families/fasta/post_clipped/`). (by @eparisis) (Hackathon 2026)

### `Changed`

- [#162](https://github.com/nf-core/proteinfamilies/pull/162) - nf-core tools template update to 4.0.2. (by @vagkaratzas)
- [#154](https://github.com/nf-core/proteinfamilies/pull/154) - Moved `update_families` non-redundant sequence FASTA output from `mmseqs/update_families/non_redundant_sequences/` to `update_families/fasta/pre_clipped_non_redundant_sequences/${meta.id}/` (now controlled by `--save_update_families_pre_clipped_fasta`). (by @eparisis) (Hackathon 2026)
- [#153](https://github.com/nf-core/proteinfamilies/pull/153) - Typo fixes and unused boilerplate removal. (by @vagkaratzas)
- [#152](https://github.com/nf-core/proteinfamilies/pull/152)
  - Removed an always-truthy if condition. (by @vagkaratzas)
  - Moved a wrongly placed `.first()` to now properly report all sample representative sequences on the MultiQC report. (by @vagkaratzas)
- [#150](https://github.com/nf-core/proteinfamilies/pull/150) - Pipeline logos and workflow maps updated. (by @vagkaratzas)
- [#149](https://github.com/nf-core/proteinfamilies/pull/149) - Updated the nf-core/proteinfamilies article citation to the GigaScience publication. (by @vagkaratzas)
- [#147](https://github.com/nf-core/proteinfamilies/pull/147) - Modules, subworkflows and pipeline code updates to fix linting warnings and errors. (by @vagkaratzas)

### `Dependencies`

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| clipkit | 2.4.1            | 2.11.4      |
| multiqc | 1.33             | 1.34        |

## v2.2.0 - [2025/12/18]

### `Added`

- [#143](https://github.com/nf-core/proteinfamilies/pull/143)
  - Added the `cmaple` module for optional phylogenetic tree inference for final family full MSAs. (by @vagkaratzas)
  - Added extra nf-tests for the `REMOVE_REDUNDANCY` subworkflow. (by @vagkaratzas)
- [#140](https://github.com/nf-core/proteinfamilies/pull/140) - Using the new workflow output syntax to publish the downstream `nf-core/proteinannotator` samplesheet. (by @vagkaratzas)

### `Changed`

- [#143](https://github.com/nf-core/proteinfamilies/pull/143) - Updated metro-maps, citations, README.md and output.md to include `cmaple` phylogenetic trees. (by @vagkaratzas)
- [#141](https://github.com/nf-core/proteinfamilies/pull/141) - Aligning the default output directory of the new output syntax with the publishing directory of the pipeline. (by @vagkaratzas)
- [#140](https://github.com/nf-core/proteinfamilies/pull/140)
  - Updated metro-map to also depict the optional creation of downstream samplesheets for `nf-core/proteinfold` and `nf-core/proteinannotator`. Also swapped `seqkit/rmdup` and `seqkit/replace` modules to their proper execution sequence. (by @vagkaratzas)
  - Updated the `test_full` profile time and memory requirements to avoid AWS failures on release. (by @vagkaratzas)

### `Fixed`

- [#143](https://github.com/nf-core/proteinfamilies/pull/143)
  - Fixed a bug in `REMOVE_REDUNDANCY` subworkflow, where the combination of these skip flags `--skip_sequence_redundancy_removal true`, `--skip_additional_sequence_recruiting true` and `--skip_additional_sequence_recruiting false`, would execute `HHSUITE_REFORMAT_FILTERED` to reformat Stockholm alignments while they were already in fasta (or clipkit) format. (by @vagkaratzas)
  - Fixed a bug in `REMOVE_REDUNDANCY` subworkflow, where unmerged similar families would be removed along with redundant ones, when `--skip_family_merging` was `true` and `--skip_family_redundancy_removal` was `false`. (by @vagkaratzas)

### `Dependencies`

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| multiqc | 1.32             | 1.33        |
| cmaple  | -                | 1.1.0       |

## v2.1.0 - [2025/11/25]

### `Added`

- [#133](https://github.com/nf-core/proteinfamilies/pull/133) - Using the new workflow output syntax to publish the downstream `nf-core/proteinfold` samplesheet. (by @vagkaratzas)
- [#132](https://github.com/nf-core/proteinfamilies/pull/132) - Added optimized memory and time resources for `test` and `test_full` profiles. (by @vagkaratzas)

### `Changed`

- [#136](https://github.com/nf-core/proteinfamilies/pull/136) - Based on protein family reproducibility benchmarks, `cluster` is now the default MMseqs2 mode, due to its increased sensitivity compared to `linclust`. (by @vagkaratzas)
- [#135](https://github.com/nf-core/proteinfamilies/pull/135) - nf-core tools template update to 3.5.1. (by @vagkaratzas)

### `Dependencies`

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| mmseqs  | 17.b804f         | 18.8cc5c    |
| multiqc | 1.31             | 1.32        |

## v2.0.0 - [2025/10/14]

### `Added`

- [#124](https://github.com/nf-core/proteinfamilies/pull/124)
  - Added new subworkflow `MERGE_FAMILIES` that can optionally merge similar (but not redundant) generated protein families. (by @vagkaratzas)
  - Added new functionality to the local module `IDENTIFY_REDUNDANT_FAMS` which now also detects and outputs the identifiers of similar families that can optionally be merged downstream. These identifiers are written to _"/remove_redundancy/&lt;samplename&gt;/similar_fam_ids.txt"_, and the corresponding family pairwise similarity scores to _"/remove_redundancy/&lt;samplename&gt;/similarities.csv"_. (by @vagkaratzas)
  - Added new local module `POOL_SIMILAR_COMPONENTS` that generates family clusters, from a family-similarity edgelist. (by @vagkaratzas)
  - Added new local module `MERGE_SEEDS` that merges seed alignments of similar families, before restarting the family generation subworkflow. (by @vagkaratzas)
- [#118](https://github.com/nf-core/proteinfamilies/pull/118)
  - Added preprint citation to the repo. (by @vagkaratzas)
  - Added separate metro-map files for dark and light browser modes. (by @vagkaratzas)
  - Added new local module `EXTRACT_FAMILY_MEMBERS` which outputs a two-column TSV file containing the final family identifiers and their corresponding member sequence identifiers. The file is saved at _"/family_reps/&lt;samplename&gt;/&lt;samplename&gt;.tsv"_. (by @vagkaratzas)
- [#117](https://github.com/nf-core/proteinfamilies/pull/117)
  - Added `SEQKIT_SEQ` for optional sequence preprocessing in the quality check subworkflow. (by @vagkaratzas)
  - Added `SEQKIT_REPLACE` for optional sequence name parsing in the quality check subworkflow. (by @vagkaratzas)
  - Added `SEQKIT_RMDUP` for optional removal of duplicate names and sequences in the quality check subworkflow. (by @vagkaratzas)

### `Changed`

- [#128](https://github.com/nf-core/proteinfamilies/pull/128) - nf-core tools template update to 3.4.1.
- [#124](https://github.com/nf-core/proteinfamilies/pull/124)
  - Conditional workflow flags switched to their `skip` opposites; `--trim_msa` to `--skip_msa_trimming`, `--recruit_sequences_with_models` to `--skip_additional_sequence_recruiting`, `--remove_family_redundancy` to `--skip_family_redundancy_removal`, `--remove_sequence_redundancy` to `--skip_sequence_redundancy_removal`. (by @vagkaratzas)
- [#118](https://github.com/nf-core/proteinfamilies/pull/118)
  - Swapped the local `CHECK_QUALITY` subworkflow with the new nf-core one `FAA_SEQFU_SEQKIT`. (by @vagkaratzas)
  - Based on protein family reproducibility benchmarks (i.e., computationally reproducing manually curated protein family resources), the `cluster_seq_identity` and `cluster_coverage` parameter default values have been updated to `0.3` and `0.5` (down from `0.5` and `0.9`) respectively. (by @vagkaratzas)
- [#117](https://github.com/nf-core/proteinfamilies/pull/117) - Swapped the local `SEQKIT_STATS` and the local `SEQKIT_STATS_TO_MQC` modules with the `SEQFU_STATS` one, which runs a bit faster and produces a MultiQC-ready output without the need for manual parsing. (by @vagkaratzas)

### `Dependencies`

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| seqfu   | -                | 1.20.3      |
| multiqc | 1.30             | 1.31        |

### `Deprecated`

- [#124](https://github.com/nf-core/proteinfamilies/pull/124) - Deprecated `--trim_msa`, `--recruit_sequences_with_models`, `--remove_family_redundancy` and `--remove_sequence_redundancy`. (by @vagkaratzas)

## v1.3.1 - [2025/09/22]

### `Fixed`

- [#112](https://github.com/nf-core/proteinfamilies/pull/112) - Fixed a bug in `EXTRACT_FAMILY_REPS`, where all sequences were pasted into the family representative one, and updated the relevant local nf-test. (by @vagkaratzas)

### `Changed`

- [#106](https://github.com/nf-core/proteinfamilies/pull/106) - Swapped the local `EXECUTE_CLUSTERING` subworkflow with the new nf-core `MMSEQS_FASTA_CLUSTER` one. (by @vagkaratzas)

### `Dependencies`

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| multiqc | 1.29             | 1.30        |

## v1.3.0 - [2025/08/06]

### `Changed`

- [#104](https://github.com/nf-core/proteinfamilies/pull/104) - Pulling `params` from local subworkflows into main workflow.
- [#103](https://github.com/nf-core/proteinfamilies/pull/103) - Parallelized execution for the `EXTRACT_FAMILY_REPS` local module and changed its input from `full_msa` to `fasta`.
- [#100](https://github.com/nf-core/proteinfamilies/pull/100) - `CAT_CAT` module replaced with `FIND_CONCATENATE` to avoid large scale `Argument list too long` errors.
- [#98](https://github.com/nf-core/proteinfamilies/pull/98) - nf-core tools template update to 3.3.2.

### `Added`

- [#105](https://github.com/nf-core/proteinfamilies/pull/105) - `CHECK_QUALITY` subworkflow added at the start of the pipeline.
  It utilizes the `seqkit/stats` nf-core module to generate a `MultiQC`-ready report with statistics for the input amino acid sequences.
  The metro-map has been updated to reflect this change.

## v1.2.0 - [2025/06/13]

### `Added`

- [#93](https://github.com/nf-core/proteinfamilies/pull/93)
  - Added nf-test and `meta.yml` file for local subworkflow `GENERATE_FAMILIES`.
  - Added nf-test and `meta.yml` file for local subworkflow `REMOVE_REDUNDANCY`.
  - Added nf-test and `meta.yml` file for local subworkflow `UPDATE_FAMILIES`.
- [#88](https://github.com/nf-core/proteinfamilies/pull/88)
  - Added nf-test and `meta.yml` file for local module `BRANCH_HITS_FASTA`.
  - Added nf-test and `meta.yml` file for local module `FILTER_NON_REDUNDANT_FAMS`.
  - Added nf-test and `meta.yml` file for local module `IDENTIFY_REDUNDANT_FAMS`.
  - Added nf-test and `meta.yml` file for local module `EXTRACT_FAMILY_REPS`.
  - Added the default pipeline end-to-end nf-test.

### `Changed`

- [#81](https://github.com/nf-core/proteinfamilies/pull/81) - nf-core tools template update to 3.3.1.

### `Fixed`

- [#80](https://github.com/nf-core/proteinfamilies/pull/80) - Fixed a bug where, due to a missing check for equal family sizes, non-redundant families were erroneously marked as redundant through transitive relationships and were removed

### `Dependencies`

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| multiqc | 1.28             | 1.29        |

## v1.1.1 - [2025/05/17]

### `Changed`

- [#77](https://github.com/nf-core/proteinfamilies/pull/77) - Default branch changed from `master` to `main`.
- [#73](https://github.com/nf-core/proteinfamilies/pull/73) - Changed the fasta parsing library of the `CHUNK_CLUSTERS` local module, from `pyfastx` back to the latest version of `biopython`, and parallelized its writing mechanism, achieving decreased execution time.

### `Dependencies`

| Tool      | Previous version | New version |
| --------- | ---------------- | ----------- |
| biopython | 1.84             | 1.85        |
| pyfastx   | 2.2.0            |             |

### `Removed`

- [#73](https://github.com/nf-core/proteinfamilies/pull/73) - Deprecated `pyfastx` module version of `CHUNK_CLUSTERS`, since it was struggling performance-wise with larger datasets.

## v1.1.0 - [2025/05/06]

### `Added`

- [#69](https://github.com/nf-core/proteinfamilies/pull/69)
  - Added the `hhsuite/reformat` nf-core module to reformat `.sto` alignments to `.fas` when in-family sequence redundancy is not removed.
  - Added the option to save intermediate and final family fasta files throughout the workflow with various `save` parameters.
- [#58](https://github.com/nf-core/proteinfamilies/pull/58) - Added nf-test and `meta.yml` file for local module `REMOVE_REDUNDANCY_SEQS` (Hackathon 2025)
- [#56](https://github.com/nf-core/proteinfamilies/pull/56) - Added nf-test and `meta.yml` file for local module `FILTER_RECRUITED` (Hackathon 2025)
- [#55](https://github.com/nf-core/proteinfamilies/pull/55) - Added nf-test and `meta.yml` file for local module `CHUNK_CLUSTERS` (Hackathon 2025)
- [#54](https://github.com/nf-core/proteinfamilies/pull/54) - Added nf-test for local subworkflow `ALIGN_SEQUENCES` (Hackathon 2025)
- [#53](https://github.com/nf-core/proteinfamilies/pull/53) - Added nf-test for local subworkflow `EXECUTE_CLUSTERING` (Hackathon 2025)
- [#51](https://github.com/nf-core/proteinfamilies/pull/51) - Added nf-test and `meta.yml` file for local module `CALCULATE_CLUSTER_DISTRIBUTION` (Hackathon 2025)
- [#34](https://github.com/nf-core/proteinfamilies/pull/34) - Added the `EXTRACT_UNIQUE_CLUSTER_REPS` module, that calculates initial `MMseqs` clustering metadata, for each sample, to print with `MultiQC` (Id,Cluster Size,Number of Clusters)

### `Fixed`

- [#69](https://github.com/nf-core/proteinfamilies/pull/69) - Fixed a bug where redundant family alignments were not published properly, if intra-family redundancy removal mechanism was switched off [#68](https://github.com/nf-core/proteinfamilies/pull/68)
- [#65](https://github.com/nf-core/proteinfamilies/pull/65) - Fixed a bug in `CHUNK_CLUSTERS`, where pipeline would crash if the module filtered out all clusters, due to a high membership threshold [#64](https://github.com/nf-core/proteinfamilies/pull/64)
- [#35](https://github.com/nf-core/proteinfamilies/pull/35) - Fixed a bug in `remove_redundant_fams.py`, where comparison was between strings instead of integers to keep larger family
- [#33](https://github.com/nf-core/proteinfamilies/pull/33) - Fixed an always-true condition at the `filter_non_redundant_hmms.py` script, by adding missing parentheses
- [#29](https://github.com/nf-core/proteinfamilies/pull/29) - Fixed `hmmalign` empty input crash error, by preventing the `FILTER_RECRUITED` module from creating an empty output .fasta.gz file, when there are no remaining sequences after filtering the `hmmsearch` results [#28](https://github.com/nf-core/proteinfamilies/issues/28)

### `Changed`

- [#69](https://github.com/nf-core/proteinfamilies/pull/69)
  - Changed the publish directory architecture for HMMs, seed MSAs, full MSAs and family FASTA files, to make it more intuitive.
  - `REMOVE_REDUNDANT_FAMS` local module converted to `IDENTIFY_REDUNDANT_FAMS` to extract redundant family ids which will then be used downstream.
  - `FILTER_NON_REDUNDANT_HMMS` local module converted to `FILTER_NON_REDUNDANT_FAMS` and reused four times (HMM, seed MSA, full MSA, FASTA).
  - Changed the output format of the `EXTRACT_FAMILY_REPS` and `REMOVE_REDUNDANT_SEQS` local modules from `.fa` to `.faa`.
  - Metro-map updated with new `hhsuite/reformat` module.
- [#57](https://github.com/nf-core/proteinfamilies/pull/57) - slight improvements of `nextflow_schema.json` (Hackathon 2025)
- [#57](https://github.com/nf-core/proteinfamilies/pull/57) - slight improtmenets of `assets/schema_input.json` (Hackathon 2025)
- [#34](https://github.com/nf-core/proteinfamilies/pull/34) - Swapped the `SeqIO` python library with `pyfastx` for the `CHUNK_CLUSTERS` module, quartering its duration
- [#32](https://github.com/nf-core/proteinfamilies/pull/32) - Updated `ClipKIT` 2.4.0 -> 2.4.1, that now also allows ends-only trimming, to completely replace the custom `CLIP_ENDS` module. Users can now also define its output format by setting the `--clipkit_out_format` parameter (default: `clipkit`)

### `Dependencies`

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| ClipKIT | 2.4.0            | 2.4.1       |
| pyfastx |                  | 2.2.0       |
| hhsuite |                  | 3.3.0       |
| multiqc | 1.27             | 1.28        |

### `Deprecated`

- [#32](https://github.com/nf-core/proteinfamilies/pull/32) - Deprecated `CLIP_ENDS` module and `--clipping_tool` parameter. The only option now is `ClipKIT`, covering both previous modes, via setting `--trim_ends_only`

## v1.0.0 - [2025/02/05]

Initial release of nf-core/proteinfamilies, created with the [nf-core](https://nf-co.re/) template

### `Added`

- Amino acid sequence clustering (mmseqs)
- Multiple sequence alignment (famsa, mafft, clipkit)
- Hidden Markov Model generation (hmmer)
- Between families redundancy removal (hmmer)
- In-family sequence redundancy removal (mmseqs)
- Family updating (hmmer, seqkit, mmseqs, famsa, mafft, clipkit)
- Family statistics presentation (multiqc)
