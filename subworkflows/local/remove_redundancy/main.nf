/*
    REMOVAL OF REDUNDANT SEQUENCES AND FAMILIES

    Two independent redundancy stages applied in order:
    1. Family-level: concatenates all HMMs, searches family representatives against them,
       merges similar families (if enabled), and removes fully redundant ones.
    2. Sequence-level: clusters all sequences within each family and removes duplicates,
       then re-aligns the remaining members.
    Either or both stages can be skipped via parameters.

    Created and updated families enter together, told apart by their meta's origin. Updated
    families are never dropped: a created family redundant with an updated one is. Families
    without a seed MSA cannot merge.
*/

include { EXTRACT_FAMILY_REPS                                        } from '../../../modules/local/extract_family_reps/main'
include { FIND_CONCATENATE as FIND_CONCATENATE_HMMS                  } from '../../../modules/nf-core/find/concatenate'
include { HMMER_HMMSEARCH                                            } from '../../../modules/nf-core/hmmer/hmmsearch/main'
include { IDENTIFY_REDUNDANT_FAMS                                    } from '../../../modules/local/identify_redundant_fams/main'
include { MERGE_FAMILIES                                             } from '../../../subworkflows/local/merge_families/main'
include { FIND_CONCATENATE as FIND_CONCATENATE_SKIP_IDS              } from '../../../modules/nf-core/find/concatenate'
include { fileStem                                                   } from '../../../subworkflows/local/utils_nfcore_proteinfamilies_pipeline'
include { FILTER_NON_REDUNDANT_FAMS as FILTER_NON_REDUNDANT_HMM      } from '../../../modules/local/filter_non_redundant_fams/main'
include { FILTER_NON_REDUNDANT_FAMS as FILTER_NON_REDUNDANT_SEED_MSA } from '../../../modules/local/filter_non_redundant_fams/main'
include { FILTER_NON_REDUNDANT_FAMS as FILTER_NON_REDUNDANT_FULL_MSA } from '../../../modules/local/filter_non_redundant_fams/main'
include { FILTER_NON_REDUNDANT_FAMS as FILTER_NON_REDUNDANT_FASTA    } from '../../../modules/local/filter_non_redundant_fams/main'
include { MMSEQS_FASTA_CLUSTER                                       } from '../../../subworkflows/nf-core/mmseqs_fasta_cluster'
include { REMOVE_REDUNDANT_SEQS                                      } from '../../../modules/local/remove_redundant_seqs/main'
include { ALIGN_SEQUENCES                                            } from '../../../subworkflows/local/align_sequences'
include { HHSUITE_REFORMAT as HHSUITE_REFORMAT_FILTERED              } from '../../../modules/nf-core/hhsuite/reformat/main'
include { HHSUITE_REFORMAT as HHSUITE_REFORMAT_RAW                   } from '../../../modules/nf-core/hhsuite/reformat/main'

workflow REMOVE_REDUNDANCY {
    take:
    sequences                                    // tuple val(meta), path(faa): the sequences families were created from
    update_pool                                  // tuple val(meta), path(fasta): update samples' searched pool
    seed_msa                                     // tuple val(meta), path({aln,fas}), meta [id, family, label, origin], and stem if created
    full_msa                                     // tuple val(meta), path({sto.gz,aln,fas}), same meta
    fasta                                        // tuple val(meta), path(faa.gz), same meta
    hmm                                          // tuple val(meta), path(hmm.gz), same meta
    family_redundancy_removal                    // string ["all", "created_only", "none"]
    family_merging                               // string ["all", "created_only", "none"]
    family_redundancy_min_model_coverage         // number [0.0, 1.0]
    family_similarity_min_model_coverage         // number [0.0, 1.0]
    skip_sequence_redundancy_removal             // boolean
    clustering_tool                              // string ["linclust", "cluster"]
    family_generation_algorithm                  // string ["standard", "iterative"]
    alignment_tool                               // string ["famsa", "mafft"]
    skip_seed_msa_trimming                       // boolean
    skip_recruiting                              // boolean
    recruit_min_model_coverage                   // number [0.0, 1.0]
    merged_family_name                           // string ["existing", "new"]

    main:
    ch_merged_seed_msa = channel.empty()
    ch_merged_full_msa = channel.empty()
    ch_merged_fasta    = channel.empty()
    ch_merged_hmm      = channel.empty()
    ch_merged_families = channel.empty()
    ch_pooled_ids      = channel.empty()
    ch_output_hmm      = channel.empty()
    ch_redundant_count = channel.empty()
    ch_pooled_count    = channel.empty()
    ch_produced_count  = channel.empty()
    // Families entering
    ch_generated_count = countPerSample( fasta )
    ch_entering        = fasta

    // FAMILY REDUNDANCY REMOVAL MECHANISM
    // Block runs if either feature is enabled — both share the same HMM-search infrastructure.
    if (family_redundancy_removal != 'none' || family_merging != 'none') {
        ch_fasta    = perSample(fasta)
        ch_hmm      = perSample(hmm)
        ch_seed_msa = perSample(seed_msa)
        ch_full_msa = perSample(full_msa)

        EXTRACT_FAMILY_REPS( ch_fasta )

        FIND_CONCATENATE_HMMS( ch_hmm )

        ch_input_for_hmmsearch = FIND_CONCATENATE_HMMS.out.file_out
            .combine(EXTRACT_FAMILY_REPS.out.fasta, by: 0)
            .map { meta, model, seqs -> [meta, model, seqs, false, false, true] }

        HMMER_HMMSEARCH( ch_input_for_hmmsearch )

        // Per sample: the updated families
        ch_updated_families = hmm
            .map { meta, _model -> [[id: meta.id], meta] }
            .groupTuple()
            .map { meta, families -> [meta, families.findAll { family -> family.origin == 'updated' }.collect { family -> family.family }.sort()] }

        // Join to ensure in sync
        ch_input_for_redundant_fam_identification = EXTRACT_FAMILY_REPS.out.map
            .join(HMMER_HMMSEARCH.out.domain_summary)
            .join(ch_updated_families)
            .multiMap { meta, map, domtbl, updated ->
                map: [meta, map]
                domtbl: [meta, domtbl]
                updated: [meta, updated]
            }

        IDENTIFY_REDUNDANT_FAMS (
            ch_input_for_redundant_fam_identification.map,
            ch_input_for_redundant_fam_identification.domtbl,
            ch_input_for_redundant_fam_identification.updated,
            family_redundancy_min_model_coverage,
            family_similarity_min_model_coverage
        )

        if (family_merging != 'none') {
            // A merge recruits from the sequences its families were built from: created families
            // from `sequences`, updated ones from their sample's update pool
            ch_merge_sequences = sequences
                .map { meta, faa -> [[id: meta.id, pool: 'create'], faa] }
                .mix(update_pool.map { meta, faa -> [[id: meta.id, pool: 'update'], faa] })

            MERGE_FAMILIES (
                IDENTIFY_REDUNDANT_FAMS.out.similarities.join(ch_updated_families),
                seed_msa,
                ch_merge_sequences,
                family_generation_algorithm,
                alignment_tool,
                skip_seed_msa_trimming,
                skip_recruiting,
                recruit_min_model_coverage,
                merged_family_name
            )

            ch_merged_seed_msa = MERGE_FAMILIES.out.seed_msa
            ch_merged_full_msa = MERGE_FAMILIES.out.full_msa
            ch_merged_fasta    = MERGE_FAMILIES.out.fasta
            ch_merged_hmm      = MERGE_FAMILIES.out.hmm
            ch_merged_families = MERGE_FAMILIES.out.merged_families
            ch_pooled_ids      = MERGE_FAMILIES.out.pooled_ids
        }

        // with --family_redundancy_removal none, redundant_ids is returned empty by the script
        ch_redundant_count = IDENTIFY_REDUNDANT_FAMS.out.redundant_ids
            .map { meta, ids -> [ meta, ids.readLines().findAll { line -> line.trim() }.size() ] }
        // Merged away = source families replaced - merged families produced: an n-way merge
        // replaces n families by one
        ch_pooled_count = ch_merged_families
            .map { meta, merges -> [ meta, merges.sum { merge -> merge[1].tokenize(',').size() } ] }
        ch_produced_count = countPerSample( ch_merged_fasta )
        ch_skip_ids = IDENTIFY_REDUNDANT_FAMS.out.redundant_ids
        // similar families are only removed once their merge produced a family (e.g., _1 and _7
        // replaced by _1_7); the others stay
        ch_skip_ids = ch_skip_ids.concat( ch_pooled_ids ).groupTuple(by: 0)

        FIND_CONCATENATE_SKIP_IDS( ch_skip_ids )

        // Join to ensure in sync. Merged families are kept as they are, next to the filtered
        // originals: a merge may take the name of an updated family it replaces. A sample whose
        // families have no seed MSA (updated without refinement) has no seed MSAs to filter.
        ch_input_for_fam_removal = FIND_CONCATENATE_SKIP_IDS.out.file_out
            .join(ch_fasta)
            .join(ch_hmm)
            .join(ch_full_msa)
            .join(ch_seed_msa, remainder: true)
            .join(perSample(ch_merged_fasta), remainder: true)
            .join(perSample(ch_merged_hmm), remainder: true)
            .join(perSample(ch_merged_seed_msa), remainder: true)
            .join(perSample(ch_merged_full_msa), remainder: true)
            .multiMap { meta, ids, seq, model, full, seed, merged_seq, merged_model, merged_seed, merged_full ->
                ids: [meta, ids]
                seq: [meta, seq, merged_seq ?: []]
                model: [meta, model, merged_model ?: []]
                seed: [meta, seed ?: [], merged_seed ?: []]
                full: [meta, full, merged_full ?: []]
            }

        FILTER_NON_REDUNDANT_HMM( ch_input_for_fam_removal.model, ch_input_for_fam_removal.ids )
        ch_output_hmm = FILTER_NON_REDUNDANT_HMM.out.filtered
            .transpose()   // unpack [meta, [f1,f2,...]] → individual [meta, file] tuples

        ch_seeds_for_removal = ch_input_for_fam_removal.seed
            .join(ch_input_for_fam_removal.ids)
            .filter { _meta, seed, merged_seed, _ids -> seed || merged_seed }
            .multiMap { meta, seed, merged_seed, ids ->
                seed: [meta, seed, merged_seed]
                ids: [meta, ids]
            }
        FILTER_NON_REDUNDANT_SEED_MSA( ch_seeds_for_removal.seed, ch_seeds_for_removal.ids )
        seed_msa = FILTER_NON_REDUNDANT_SEED_MSA.out.filtered
            .transpose()

        FILTER_NON_REDUNDANT_FULL_MSA( ch_input_for_fam_removal.full, ch_input_for_fam_removal.ids )

        full_msa = FILTER_NON_REDUNDANT_FULL_MSA.out.filtered
            .transpose()
            .map { meta, file -> [[id: meta.id, family: fileStem(file)], file] }

        FILTER_NON_REDUNDANT_FASTA( ch_input_for_fam_removal.seq, ch_input_for_fam_removal.ids  )

        fasta = FILTER_NON_REDUNDANT_FASTA.out.filtered
            .transpose()
            .map { meta, file -> [[id: meta.id, family: fileStem(file)], file] }
    } else {
        ch_output_hmm = hmm  // raw individual [meta(id,family), file] tuples
    }
    // END FAMILY REDUNDANCY REMOVAL MECHANISM

    // Per sample: generated = final + removed as redundant + merged away (zeros when both
    // family_redundancy_removal and family_merging are none)
    ch_counts = ch_generated_count
        .join( countPerSample( fasta ), remainder: true )
        .join( ch_redundant_count, remainder: true )
        .join( ch_pooled_count, remainder: true )
        .join( ch_produced_count, remainder: true )
        .map { meta, generated, final_count, redundant, pooled, produced ->
            def counts = [
                generated: generated ?: 0,
                final_families: final_count ?: 0,
                removed_redundant: redundant ?: 0,
                merged_away: (pooled ?: 0) - (produced ?: 0)
            ]
            if (counts.generated != counts.final_families + counts.removed_redundant + counts.merged_away) {
                log.warn("[nf-core/proteinfamilies] Family redundancy counts of ${meta.id} do not add up: ${counts}")
            }
            [ meta, counts ]
        }

    // Per sample: every family that entered or was merged here, also those dropped since
    ch_family_names = ch_entering
        .mix( ch_merged_fasta )
        .map { meta, _fasta -> [[id: meta.id], meta] }
        .groupTuple()
        .map { meta, families ->
            def repeated = repeatedNames(families)
            if (repeated) {
                error("[nf-core/proteinfamilies] ERROR: More than one family of sample '${meta.id}' is named ${repeated.join(', ')}.")
            }
            def rows = families.collect { family -> [family.family, family.origin, (family.members ?: []).join(',')] }
            [meta, rows.sort { a, b -> a[0] <=> b[0] ?: a[1] <=> b[1] }]
        }

    if (!skip_sequence_redundancy_removal) {
        // SEQUENCE REDUNDANCY REMOVAL MECHANISM
        MMSEQS_FASTA_CLUSTER( fasta, clustering_tool ) // fasta channel contains all sequences of full MSA

        REMOVE_REDUNDANT_SEQS( MMSEQS_FASTA_CLUSTER.out.clusters, MMSEQS_FASTA_CLUSTER.out.seqs )
        fasta = REMOVE_REDUNDANT_SEQS.out.fasta

        // Full MSAs are never trimmed, so the fasta keeps matching them
        full_msa = ALIGN_SEQUENCES( REMOVE_REDUNDANT_SEQS.out.fasta, alignment_tool, true ).alignments
        // END SEQUENCE REDUNDANCY REMOVAL MECHANISM
    } else {
        // REFORMATTING FULL MSA
        // Recruited full MSAs (hmmalign, Stockholm) become aligned FASTA; seed MSAs reused as full
        // MSAs (no recruiting) already are. Two module aliases are required because Nextflow
        // prevents calling the same import more than once in a workflow: HHSUITE_REFORMAT_FILTERED
        // for full MSAs after filtering/merging, HHSUITE_REFORMAT_RAW when neither ran.
        ch_full_msa_format = full_msa.branch { _meta, msa ->
            stockholm: msa.name.endsWith('.sto.gz')
            fasta: true
        }
        if (family_redundancy_removal != 'none' || family_merging != 'none') {
            ch_reformatted = HHSUITE_REFORMAT_FILTERED( ch_full_msa_format.stockholm, "sto", "fas" ).msa
        } else { // did not go through filtering processes
            ch_reformatted = HHSUITE_REFORMAT_RAW( ch_full_msa_format.stockholm, "sto", "fas" ).msa
        }
        full_msa = ch_full_msa_format.fasta.mix(ch_reformatted)
        // END REFORMATTING FULL MSA
    }

    emit:
    seed_msa        = seed_msa
    fasta           = fasta
    full_msa        = full_msa
    hmm             = ch_output_hmm
    merged_families = ch_merged_families // [meta, [[merged_id, 'member,...'], ...]], samples with merges only
    family_names    = ch_family_names    // [meta, [[family, origin, 'member,...'], ...]], members of merged families only
    counts          = ch_counts          // [meta, [generated, final_families, removed_redundant, merged_away]], for MultiQC
}

// Names that several of a sample's families (metas) share. A merged family may have the name of
// the updated family it replaces
def repeatedNames(families) {
    families
        .groupBy { family -> family.family }
        .findAll { name, same ->
            def merged = same.findAll { family -> family.origin == 'merged' && name in family.members }
            same.size() > 1 && !(same.size() == 2 && merged.size() == 1)
        }
        .keySet()
        .sort()
}

// One [[id], number of files] per sample
def countPerSample(ch_files) {
    perSample(ch_files).map { meta, files -> [meta, files.size()] }
}

// One [[id], [files]] per sample
def perSample(ch_files) {
    ch_files
        .map { meta, file -> [[id: meta.id], file] }
        .groupTuple(by: 0)
}
