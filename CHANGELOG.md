# nf-core/proteinfamilies: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v3.2.0dev - [unreleased]

## v3.1.0 - Graviera - [2027/01/02]

### `Added`

- [#212](https://github.com/nf-core/proteinfamilies/issues/212)
  - `--run_clans` groups each sample's final families into clans: families that largely cover the same residues of the same proteins. It is off by default and changes no other result. The clans, the similar family pairs and a summary are in `families/<id>/clans/`, and the MultiQC report counts them. (by @vagkaratzas)

### `Fixed`

- [#273](https://github.com/nf-core/proteinfamilies/pull/273)
  - `--run_phylogenetic_inference` no longer stops the run when CMAPLE cannot finish its tree search on a divergent family: the family is tried again with `--search FAST`, which gives a less optimised tree. (by @vagkaratzas)
- [#269](https://github.com/nf-core/proteinfamilies/issues/269)
  - Sequence and HMM descriptions with bytes that are not UTF-8 no longer stop a run; in sequence descriptions such a byte becomes `�`. An input sequence whose name has such a byte stops the run with a clear error. (by @vagkaratzas)
- [#256](https://github.com/nf-core/proteinfamilies/issues/256)
  - Families of the `standard` algorithm, updated families and merged families only take domains that are significant on their own: the independent E-value of the domain must be at most `--search_evalue_cutoff`. Before, only the whole sequence was tested, so a protein with one good domain could bring in a second, insignificant one. Results change slightly. (by @vagkaratzas)
- [#255](https://github.com/nf-core/proteinfamilies/issues/255)
  - With `--skip_recruiting`, an update no longer makes new families from sequences that hit an updated family but were dropped as near-duplicates. (by @vagkaratzas)
- [#254](https://github.com/nf-core/proteinfamilies/issues/254)
  - A `>` inside a sequence description, such as `3'->5' exoribonuclease`, no longer stops the `standard` algorithm or gives wrong records when families are merged or updated. (by @vagkaratzas)
- [#253](https://github.com/nf-core/proteinfamilies/issues/253)
  - Sequences with UniProt, NCBI or PDB names (`sp|P12345|NAME`, also `tr|`, `gb|`, `ref|`, `gi|`, `pdb|` and `lcl|`) are clustered correctly. Before, `standard` stopped in the alignment step and `iterative` finished without families. (by @vagkaratzas)
- [#252](https://github.com/nf-core/proteinfamilies/issues/252)
  - An input FASTA named like an output (`<id>_<n>.faa.gz`, `<id>_unassigned.faa.gz` or `<id>_pool.faa`) is no longer overwritten in runs with `--skip_preprocessing`. (by @vagkaratzas)
- [#244](https://github.com/nf-core/proteinfamilies/issues/244)
  - Family names such as `001`, `1e5` or `NA` are read as text in redundancy removal and family merging, and a sample whose families have no hits among each other no longer stops the run. (by @vagkaratzas)
- [#243](https://github.com/nf-core/proteinfamilies/issues/243)
  - Merging families works with `--alignment_tool mafft`, and with `--skip_seed_msa_trimming --skip_recruiting` the FASTA files of merged families no longer contain alignment gaps. (by @vagkaratzas)
- [#242](https://github.com/nf-core/proteinfamilies/issues/242)
  - `--seed_msa_trimming_max_gap_fraction` means the same in both algorithms: `iterative` used it as the lowest share of residues instead of the highest share of gaps. Only values other than the default 0.5 were affected. (by @vagkaratzas)
- [#241](https://github.com/nf-core/proteinfamilies/issues/241)
  - The pipeline stops when a cluster file cannot be written, instead of finishing without that cluster. `standard` and the removal of redundant sequences also stop when cluster members are not in the FASTA. (by @vagkaratzas)
- [#240](https://github.com/nf-core/proteinfamilies/issues/240)
  - An update no longer fails when every input sequence of a sample already belongs to one of its families; the sample keeps its updated families and creates none. (by @vagkaratzas)
- [#239](https://github.com/nf-core/proteinfamilies/issues/239)
  - `-resume` no longer repeats most of an update: the removal of redundant sequences wrote its output over the hits of the step before it. (by @vagkaratzas)
- [#238](https://github.com/nf-core/proteinfamilies/issues/238)
  - Redundancy removal keeps more families: only a family that is kept removes another, so proteins are no longer lost to a family that was itself removed. Families of equal size are decided by the length and ID of their representative, and by name only if these are equal too, so the result depends less on `--iterative_clusters_per_chunk`. (by @vagkaratzas)
- [#200](https://github.com/nf-core/proteinfamilies/issues/200)
  - With `--skip_update_refinement`, the representative of an updated family is its best hit (highest bit score of the domain), not its first member by name. Redundancy removal compares these families by it. Their FASTA headers give the score as `domain_score=`, and so do their full MSA headers, except with `--skip_sequence_redundancy_removal`. (by @vagkaratzas)

### `Changed`

- [#232](https://github.com/nf-core/proteinfamilies/issues/232)
  - `--family_similarity_min_model_coverage` and `--recruit_min_model_coverage` are 0.8 by default (before 0.9), in both algorithms: more similar families are merged, and shorter hits can join a family. In a benchmark on curated families, `standard` recovered more sequences (92% against 89%) with a higher mean F1 (0.94 against 0.92); `iterative` was as accurate, with fewer sequences in two or more families. Lowering only the first one loses members of merged families. To get the old thresholds, set both to 0.9. (by @vagkaratzas, loss of members spotted by @kroy3)
  - The `iterative` algorithm is no longer called experimental: the documentation links to its benchmark against `standard`, which stays the default. (by @vagkaratzas)
- [#253](https://github.com/nf-core/proteinfamilies/issues/253)
  - The clustering tables (`clustering/<id>/<id>.tsv`) hold whole FASTA headers in double quotes instead of sequence names; the first word is the name. (by @vagkaratzas)
- [#245](https://github.com/nf-core/proteinfamilies/issues/245)
  - `--iterative_clusters_per_chunk` must be at least 1 (`-1` was accepted and gave no families and no error), and `hmmsearch` no longer writes alignments to its text output, which saves disk space in the work directory. (by @vagkaratzas)
- [#236](https://github.com/nf-core/proteinfamilies/issues/236)
  - Continuous integration tests a pipeline run that merges families. (by @vagkaratzas)
  - The full-size test (`-profile test_full`) has a third sample whose families merge, groups the families into clans, and has limits for the processes that had none. (by @vagkaratzas)
- [#231](https://github.com/nf-core/proteinfamilies/issues/231)
  - Results of `--family_generation_algorithm iterative` change with mgnifam 5.0.0: each domain of a final member must be significant on its own (`--search_evalue_cutoff`), the published HMM is the one that found the members, and the first seed alignment is trimmed at its ends like the later ones. (by @vagkaratzas)
  - `iterative` no longer reads names like `<protein>_<start>_<end>` as slices; use `<protein>/<start>-<end>`. The run stops if a family takes in a sequence whose name starts with `#` or `//`, or ends like a slice that does not match its length, for example because of a `*` at its end. (by @vagkaratzas)
  - The representative of an `iterative` family is no longer a fragment or much longer than the model when a better member exists, and `U`, `O` or `J` in a sequence no longer stops the run. Some families differed from run to run; now they do not. (by @vagkaratzas)
  - The tables and records of mgnifam in `intermediates/` name families like their files do (`<id>_<chunk>_<n>`, before only `<n>`). (by @vagkaratzas)
- [#230](https://github.com/nf-core/proteinfamilies/issues/230)
  - The tests use the v3.1 test data, which names slices `<protein>/<start>-<end>`. (by @vagkaratzas)
- [#219](https://github.com/nf-core/proteinfamilies/issues/219)
  - An update can reuse its sample `id`: existing families named `<id>_<number>` keep their names, and new ones are named `<id>_r2_<number>`. Before, the run stopped; it still stops if another sample would name its new families the same. (by @vagkaratzas)
  - New table `families/<id>/<id>_family_names.tsv`: every created, updated and merged family with its origin and, for merged ones, the families it was built from, also those dropped later. (by @vagkaratzas)
  - Where a family comes from is kept with it and no longer read from its name. Other names and results do not change. (by @vagkaratzas)
- [#200](https://github.com/nf-core/proteinfamilies/issues/200)
  - Six scripts share the reading of `<protein>/<start>-<end>` names and the extraction of hmmsearch hits, in `bin/slice_names.py`. Outputs do not change. (by @vagkaratzas)

### `Dependencies`

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| mgnifam | 4.1.0            | 5.0.0       |

## v3.0.1 - Feta - [2026/12/20]

### `Fixed`

- [#235](https://github.com/nf-core/proteinfamilies/pull/235)
  - Runs that merge families no longer stop at random with `ConcurrentModificationException` ([#234](https://github.com/nf-core/proteinfamilies/issues/234)). (by @vagkaratzas)
  - The full-size AWS test starts again: it launches Nextflow with the `v2` syntax parser, which typed parameters need. (by @vagkaratzas)

## v3.0.0 - Feta - [2026/12/18]

### :warning: Major enhancements

- The `iterative` algorithm (`--family_generation_algorithm iterative`) is experimental: not yet benchmarked against the `standard` algorithm, with either MMseqs2 clustering version (`--linclust-version 1` or Linclust2); `standard` stays the default.
- Updates rebuild each family with hits (new seed MSA, HMM and full MSA) from the new sequences plus the old members, and updated families go through redundancy removal and merging with the new ones.
- Every run writes each sample's final families to `families/<id>/`: an HMM library and seed MSA, full MSA and FASTA archives, ready to update in a later run.
- The MultiQC report shows family generation (both algorithms and updates) and redundancy removal for each sample.
- Family members keep the coordinates of their source protein (`<sequence>/<start>-<end>`), also after seed MSA trimming.
- Input sequences keep their names: a `/` is no longer replaced with `_`.
- Fixes that change results: updates with a gzipped FASTA searched only the first existing family, and updated families could differ between identical runs.
- Breaking: new samplesheet columns (`id,fasta,existing_hmms,existing_seed_msas,existing_full_msas`), parameters renamed by pipeline stage, and new output paths (tables below). Intermediate files are only published with `--save_intermediates`.

### `Added`

- [#208](https://github.com/nf-core/proteinfamilies/pull/208)
  - The MultiQC report has a `Family generation` section for the `standard` algorithm and for updates (`<id>_updated`): `Families In`, `% Successful`, family outcomes, full MSA size and model length. The `iterative` algorithm gets it from MultiQC 1.36 on. (by @vagkaratzas)
  - The MultiQC report has a `Redundancy removal` section: final, redundant and merged families per sample. (by @vagkaratzas)
  - The family metadata table has a `Region` column: where the representative lies in its source sequence ([#119](https://github.com/nf-core/proteinfamilies/issues/119)). (by @vagkaratzas)
- [#202](https://github.com/nf-core/proteinfamilies/pull/202)
  - Updated families go through redundancy removal and merging with the new families. An updated family is never removed, and two updated families are never merged together. (by @vagkaratzas)
  - `--family_redundancy_removal` and `--family_merging` choose which families take part: `all` (default), `created_only` or `none`. (by @vagkaratzas)
  - `--merged_family_name` chooses the name of a merge that holds an updated family: `existing` (default) or `new`. (by @vagkaratzas)
  - `families/<id>/<id>_merged_families.tsv` lists merged families and the families they replace. (by @vagkaratzas)
- [#198](https://github.com/nf-core/proteinfamilies/pull/198)
  - `--skip_update_refinement` keeps the existing HMMs in an update, and only aligns the new hits to them. (by @vagkaratzas)
  - Existing families without hits, or whose rebuilt HMM recruits nothing, are kept as given and listed in `families/<id>/<id>_passed_through_existing_families.tsv`. (by @vagkaratzas)

### `Changed`

- [#220](https://github.com/nf-core/proteinfamilies/pull/220) - Updated nf-core modules and subworkflows. MMseqs2 20 runs with `--linclust-version 1`, as its new default (Linclust2) is not benchmarked here: clusters are close to those of MMseqs2 18, but not identical. (by @vagkaratzas)
- [#217](https://github.com/nf-core/proteinfamilies/pull/217), [#211](https://github.com/nf-core/proteinfamilies/pull/211) - nf-core tools template updates to 4.2.1 and 4.2.2. (by @vagkaratzas)
- [#208](https://github.com/nf-core/proteinfamilies/pull/208) - SeqFu stats in the MultiQC report: one section before and one after preprocessing, with one row per sample. (by @vagkaratzas)
- [#207](https://github.com/nf-core/proteinfamilies/pull/207) - Updated the metro maps to v3.0.0. (by @vagkaratzas)
- [#205](https://github.com/nf-core/proteinfamilies/pull/205)
  - **Breaking:** parameters are renamed by pipeline stage (see [Parameters](#parameters)). `--run_phylogenetic_inference` replaces `--skip_phylogenetic_inference`, and is off by default as before. (by @vagkaratzas)
  - **Breaking:** final results are in `families/<id>/`, `clustering/<id>/` and `phylogeny/<id>/` (see [Output paths](#output-paths)). Every other file is only published with `--save_intermediates`, which replaces the `--save_*` parameters. (by @vagkaratzas)
  - **Breaking:** one `families/samplesheet.csv`, always written, replaces the proteinfold and proteinannotator samplesheets. (by @vagkaratzas)
  - Amino acid FASTA files written by the pipeline end in `.faa`. (by @vagkaratzas)
  - Removed the `test_multi_sample_with_gz` profile; `test_update` covers it. (by @vagkaratzas)
- [#202](https://github.com/nf-core/proteinfamilies/pull/202) - Existing HMM `NAME`s may only contain letters, digits, `.`, `_` and `-`; the pipeline stops otherwise. (by @vagkaratzas)
- [#198](https://github.com/nf-core/proteinfamilies/pull/198)
  - **Breaking:** the samplesheet columns are `id,fasta,existing_hmms,existing_seed_msas,existing_full_msas` (were `sample,fasta,existing_hmms_to_update,existing_msas_to_update`). Both MSA columns are optional, sample `id`s must be unique, and unknown columns stop the run. (by @vagkaratzas)
  - **Breaking:** each seed and full MSA file must be named after an HMM `NAME`, and existing families may not be named like the ones the run creates (`<id>_<number>...`). (by @vagkaratzas)
  - Existing HMMs may be a `.tar.gz` archive or one HMM library, e.g. the `<id>.lib.gz` of a previous run. (by @vagkaratzas)
  - Updated families are rebuilt like new ones, from the input sequences plus the members of the existing full MSAs. Input sequences go to family creation only if no updated family holds them. (by @vagkaratzas)
- [#197](https://github.com/nf-core/proteinfamilies/pull/197) - **Breaking:** only seed MSAs are trimmed, never full MSAs (except with `--skip_recruiting`, where the seed MSA is also the full MSA). Family FASTA files now always match their full MSA. (by @vagkaratzas)

### `Fixed`

- [#229](https://github.com/nf-core/proteinfamilies/pull/229)
  - Input sequence names with a `/` are kept; before, it was replaced with `_`. Updates no longer hold the same residues twice when such inputs match members of the existing full MSAs ([#228](https://github.com/nf-core/proteinfamilies/issues/228)). (by @vagkaratzas)
  - Merges with `--family_generation_algorithm iterative` no longer lose members that come from sequences named `<sequence>/<start>-<end>` ([#227](https://github.com/nf-core/proteinfamilies/issues/227)). (by @vagkaratzas)
- [#225](https://github.com/nf-core/proteinfamilies/pull/225)
  - With `--run_phylogenetic_inference`, existing families kept as given with a full MSA get a tree too. (by @vagkaratzas)
  - Two families that share a representative sequence are both checked for redundancy; before, only one was. (by @vagkaratzas)
- [#218](https://github.com/nf-core/proteinfamilies/pull/218)
  - Merges with `--family_generation_algorithm iterative` no longer fail with `duplicate names in alignment sequences`, or come out empty ([#213](https://github.com/nf-core/proteinfamilies/issues/213), [#215](https://github.com/nf-core/proteinfamilies/issues/215)). (by @vagkaratzas)
  - A merge that produces no family keeps its source families instead of dropping them ([#214](https://github.com/nf-core/proteinfamilies/issues/214)). (by @vagkaratzas)
- [#210](https://github.com/nf-core/proteinfamilies/pull/210) - The `test` profile's time limits are raised to 5 minutes, as tasks were killed while pulling their container image ([#209](https://github.com/nf-core/proteinfamilies/issues/209)). (by @danilomonge)
- [#208](https://github.com/nf-core/proteinfamilies/pull/208) - A family whose HMM recruits no sequence no longer leaves its HMM and seed MSA in the final results. (by @vagkaratzas)
- [#198](https://github.com/nf-core/proteinfamilies/pull/198)
  - Updates with a gzipped FASTA search all existing families; before, only the first one was searched. (by @vagkaratzas)
  - Updated families no longer change between identical runs. (by @vagkaratzas)
  - Samplesheet rows with existing HMMs but no MSAs are no longer silently dropped. (by @vagkaratzas)
  - Hits on input sequences named `<sequence>/<start>-<end>` are named in the coordinates of `<sequence>`: `seqA/10-200` hit on 3-180 gives `seqA/12-189`, not `seqA/10-200/3-180`. (by @vagkaratzas)
- [#197](https://github.com/nf-core/proteinfamilies/pull/197) - Trimmed MSA rows are renamed to the residues they still hold, `<sequence>/<start>-<end>` ([#119](https://github.com/nf-core/proteinfamilies/issues/119)). (by @vagkaratzas)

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
