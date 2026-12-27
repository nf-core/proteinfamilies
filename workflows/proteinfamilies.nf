/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_proteinfamilies_pipeline'

include { FAA_SEQFU_SEQKIT                                    } from '../subworkflows/nf-core/faa_seqfu_seqkit/main'
include { UPDATE_FAMILIES                                     } from '../subworkflows/local/update_families'
include { MMSEQS_FASTA_CLUSTER                                } from '../subworkflows/nf-core/mmseqs_fasta_cluster'
include { CALCULATE_CLUSTER_DISTRIBUTION                      } from '../modules/local/calculate_cluster_distribution/main'
include { CHUNK_AND_GENERATE_FAMILIES                         } from '../subworkflows/local/chunk_and_generate_families'
include { REMOVE_REDUNDANCY                                   } from '../subworkflows/local/remove_redundancy'
include { FIND_CONCATENATE as FIND_CONCATENATE_HMM_LIBRARY    } from '../modules/nf-core/find/concatenate'
include { TAR as TAR_SEED_MSAS                                } from '../modules/nf-core/tar/main'
include { TAR as TAR_FULL_MSAS                                } from '../modules/nf-core/tar/main'
include { TAR as TAR_FASTA                                    } from '../modules/nf-core/tar/main'
include { CMAPLE                                              } from '../modules/nf-core/cmaple/main'
include { HHSUITE_REFORMAT as HHSUITE_REFORMAT_PASSED_THROUGH } from '../modules/nf-core/hhsuite/reformat/main'
include { EXTRACT_FAMILY_MEMBERS                              } from '../modules/local/extract_family_members/main'
include { MGNIFAM_COMPUTECLANS                                } from '../modules/nf-core/mgnifam/computeclans/main'
include { EXTRACT_FAMILY_REPS                                 } from '../modules/local/extract_family_reps/main'
include { GENERATION_STATS as GENERATION_STATS_CREATE         } from '../modules/local/generation_stats/main'
include { GENERATION_STATS as GENERATION_STATS_UPDATE         } from '../modules/local/generation_stats/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Two-path pipeline: samples providing existing HMMs go through UPDATE_FAMILIES to recruit
// new sequences into those families; all other samples take the de-novo path
// (cluster → align → HMM build). Sequences not assigned to any existing family during the
// update path are forwarded to the de-novo path so nothing is discarded. Updated and created
// families then go through redundancy removal together; families the update did not return
// pass through as given.
workflow PROTEINFAMILIES {
    take:
    ch_samplesheet // channel: samplesheet read in from --input
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_multiqc_files = channel.empty()
    ch_samplesheet_for_create = channel.empty()
    ch_samplesheet_for_update = channel.empty()

    ch_input_for_qc = ch_samplesheet
        .map { meta, fasta, _existing_hmms, _existing_seed_msas, _existing_full_msas ->
            [ meta, fasta ]
        }

    FAA_SEQFU_SEQKIT( ch_input_for_qc, params.skip_preprocessing )

    // Replace input fasta and join back in samplesheet to ensure in sync in case of multiple sequence files
    ch_samplesheet_updated = ch_samplesheet
        .combine(FAA_SEQFU_SEQKIT.out.fasta, by: 0)
        .map {
            meta, _fasta, existing_hmms, existing_seed_msas, existing_full_msas, updated_fasta ->
            [ meta, updated_fasta, existing_hmms, existing_seed_msas, existing_full_msas ]
        }

    // Existing HMMs route a sample to the update path (MSAs without HMMs fail schema validation).
    // Absent samplesheet columns yield [], given ones a file path.
    ch_branch_result = ch_samplesheet_updated
        .branch { _meta, _updated_fasta, existing_hmms, _existing_seed_msas, _existing_full_msas ->
            to_update: existing_hmms != []
            to_create: true
        }

    // Entries with existing models go to UPDATE_FAMILIES; entries with sequences only go to de-novo creation.
    ch_samplesheet_for_create = ch_branch_result.to_create
        .map { meta, updated_fasta, _existing_hmms, _existing_seed_msas, _existing_full_msas ->
            [meta, updated_fasta]
        }
    ch_samplesheet_for_update = ch_branch_result.to_update

    UPDATE_FAMILIES (
        ch_samplesheet_for_update,
        params.recruit_min_model_coverage,
        params.skip_sequence_redundancy_removal,
        params.clustering_tool,
        params.alignment_tool,
        params.skip_seed_msa_trimming,
        params.skip_recruiting,
        params.skip_update_refinement
    )

    // Existing families the update did not return pass through, listed per sample with the
    // reason (published in main.nf)
    ch_passed_through_families = UPDATE_FAMILIES.out.passed_through_families
        .collectFile { meta, families ->
            [ "${meta.id}_passed_through_existing_families.tsv", "family\treason\n" + families.collect { family, reason -> "${family}\t${reason}\n" }.join() ]
        }

    // Generation-stage report of the update (standard engine with either algorithm), one
    // '<id>_updated' sample per update-routed input, mirroring the MultiQC mgnifam module
    def ch_updated = UPDATE_FAMILIES.out.fasta
        .join( UPDATE_FAMILIES.out.hmm )
        .map { meta, faa, model -> [ [id: meta.id], [faa, model] ] }
        .groupTuple()
    GENERATION_STATS_UPDATE(
        UPDATE_FAMILIES.out.existing_hmm
            .map { meta, model -> [ [id: meta.id], model ] }
            .groupTuple()
            .join( UPDATE_FAMILIES.out.passed_through_families )
            .join( ch_updated, remainder: true )
            .map { meta, existing, passed_through, families ->
                [
                    meta,
                    existing.size(),
                    passed_through.countBy { family_reason -> family_reason[1] }, // e.g. 'no hits', 'no recruits'
                    (families ?: [])*.getAt(0),
                    (families ?: [])*.getAt(1),
                    existing
                ]
            },
        ''
    )
    ch_multiqc_files = ch_multiqc_files.mix( GENERATION_STATS_UPDATE.out.multiqc.map { _meta, files -> files } )

    // New families are named after their sample, or as the update found free
    ch_name_stems = ch_samplesheet_for_create
        .map { meta, _fasta -> [ meta, meta.id ] }
        .mix( UPDATE_FAMILIES.out.name_stems )

    // Sequences not assigned to any existing family during update feed the de-novo creation path.
    ch_samplesheet_for_create = ch_samplesheet_for_create.mix( UPDATE_FAMILIES.out.no_hit_seqs )

    // Creating new families
    MMSEQS_FASTA_CLUSTER (
        ch_samplesheet_for_create,
        params.clustering_tool
    )

    CALCULATE_CLUSTER_DISTRIBUTION( MMSEQS_FASTA_CLUSTER.out.clusters )

    // Cluster chunking, multiple sequence alignments, model building and sequence recruiting
    CHUNK_AND_GENERATE_FAMILIES (
        MMSEQS_FASTA_CLUSTER.out.seqs,
        MMSEQS_FASTA_CLUSTER.out.clusters,
        params.family_generation_algorithm,
        params.clustering_min_cluster_size,
        params.iterative_clusters_per_chunk,
        params.alignment_tool,
        params.skip_seed_msa_trimming,
        params.skip_recruiting,
        params.recruit_min_model_coverage,
        ch_name_stems
    )

    // Generation-stage report of the standard algorithm, mirroring the MultiQC mgnifam module that
    // reports the iterative one: one sample per create-routed input, also when no cluster reached
    // generation (all below clustering_min_cluster_size) or no family came out
    if (params.family_generation_algorithm == 'standard') {
        def ch_clusters_in = CHUNK_AND_GENERATE_FAMILIES.out.chunks
            .map { meta, _chunk -> [ [id: meta.id], 1 ] }
            .groupTuple()
            .map { meta, ones -> [ meta, ones.size() ] }
        // Successful families: a cluster whose HMM recruits nothing loses its FASTA and HMM, so the join keeps only families
        def ch_created = CHUNK_AND_GENERATE_FAMILIES.out.fasta
            .join( CHUNK_AND_GENERATE_FAMILIES.out.hmm )
            .map { meta, faa, model -> [ [id: meta.id], [faa, model] ] }
            .groupTuple()
        GENERATION_STATS_CREATE(
            MMSEQS_FASTA_CLUSTER.out.seqs
                .map { meta, _seqs -> [ [id: meta.id], true ] }
                .join( ch_clusters_in, remainder: true )
                .join( ch_created, remainder: true )
                .map { meta, _input, clusters_in, families ->
                    [ meta, clusters_in ?: 0, [:], (families ?: [])*.getAt(0), (families ?: [])*.getAt(1), [] ]
                },
            params.skip_recruiting ? '' : 'no recruits' // a cluster whose HMM recruits nothing yields no family
        )
        ch_multiqc_files = ch_multiqc_files.mix( GENERATION_STATS_CREATE.out.multiqc.map { _meta, files -> files } )
    }

    // Created and updated families
    REMOVE_REDUNDANCY (
        ch_samplesheet_for_create,
        UPDATE_FAMILIES.out.pool,
        CHUNK_AND_GENERATE_FAMILIES.out.seed_msa.mix( UPDATE_FAMILIES.out.seed_msa ),
        CHUNK_AND_GENERATE_FAMILIES.out.full_msa.mix( UPDATE_FAMILIES.out.full_msa ),
        CHUNK_AND_GENERATE_FAMILIES.out.fasta.mix( UPDATE_FAMILIES.out.fasta ),
        CHUNK_AND_GENERATE_FAMILIES.out.hmm.mix( UPDATE_FAMILIES.out.hmm ),
        params.family_redundancy_removal,
        params.family_merging,
        params.family_redundancy_min_model_coverage,
        params.family_similarity_min_model_coverage,
        params.skip_sequence_redundancy_removal,
        params.clustering_tool,
        params.family_generation_algorithm,
        params.alignment_tool,
        params.skip_seed_msa_trimming,
        params.skip_recruiting,
        params.recruit_min_model_coverage,
        params.merged_family_name
    )

    // Each merged family with the families it replaced, listed per sample (published in main.nf)
    ch_merged_families = REMOVE_REDUNDANCY.out.merged_families
        .collectFile { meta, merges ->
            [ "${meta.id}_merged_families.tsv", "merged_family\tmembers\n" + merges.sort(false) { merge -> merge[0] }.collect { merged_id, members -> "${merged_id}\t${members}\n" }.join() ]
        }

    // Every created, updated and merged family, listed per sample (published in main.nf)
    ch_family_names = REMOVE_REDUNDANCY.out.family_names
        .collectFile { meta, families ->
            [ "${meta.id}_family_names.tsv", "family\torigin\tmembers\n" + families.collect { family -> "${family.join('\t')}\n" }.join() ]
        }

    // Collect all final HMMs per sample and concatenate into a .lib.gz library
    ch_hmm_for_library = finalFilesPerSample( UPDATE_FAMILIES.out.passed_through_hmm, REMOVE_REDUNDANCY.out.hmm )

    FIND_CONCATENATE_HMM_LIBRARY( ch_hmm_for_library )

    // Archive each sample's final families in the shape of the samplesheet's existing_* columns
    // (the library above is their existing_hmms), so they can be updated in a later run
    TAR_SEED_MSAS( finalFilesPerSample( UPDATE_FAMILIES.out.passed_through_seed_msa, REMOVE_REDUNDANCY.out.seed_msa ), '.gz' )
    TAR_FULL_MSAS( finalFilesPerSample( UPDATE_FAMILIES.out.passed_through_full_msa, REMOVE_REDUNDANCY.out.full_msa ), '.gz' )

    // Infer Phylogenetic relations of full MSAs
    if (params.run_phylogenetic_inference) {
        // Passed-through full MSAs are the user's own, so may be Stockholm, which CMAPLE cannot read
        ch_passed_through_full_msa = UPDATE_FAMILIES.out.passed_through_full_msa
            .branch { _meta, msa ->
                stockholm: isStockholm(msa)
                fasta: true
            }
        HHSUITE_REFORMAT_PASSED_THROUGH( ch_passed_through_full_msa.stockholm, "sto", "fas" )

        CMAPLE (
            REMOVE_REDUNDANCY.out.full_msa
                .mix( ch_passed_through_full_msa.fasta, HHSUITE_REFORMAT_PASSED_THROUGH.out.msa )
                .map { meta, file -> [ meta, file, [] ] }
        )
    }

    // Post-processing
    ch_fasta = finalFilesPerSample( UPDATE_FAMILIES.out.passed_through_fasta, REMOVE_REDUNDANCY.out.fasta )

    TAR_FASTA( ch_fasta, '.gz' )

    EXTRACT_FAMILY_MEMBERS( ch_fasta )

    EXTRACT_FAMILY_REPS( ch_fasta )

    // Group the final families into clans; every member is given as a region, so no FASTA is needed
    if (params.run_clans) {
        MGNIFAM_COMPUTECLANS( EXTRACT_FAMILY_MEMBERS.out.regions.map { meta, regions -> [ meta, regions, [] ] } )
        // A stub run leaves the summary empty
        ch_multiqc_files = ch_multiqc_files.mix( clansSection( MGNIFAM_COMPUTECLANS.out.summary.filter { _meta, summary -> summary.size() > 0 } ) )
    }

    //
    // Collate and save software versions
    //
    // channel.topic("versions") replaced legacy ch_versions by catching version emissions from any
    // process that publishes to the 'versions' topic. distinct() prevents duplicates when many
    // parallel tasks emit the same tool version. Branched into Path instances (versions.yml
    // files from legacy modules) and [process, tool, version] tuples (from topic-aware modules).
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(topic_versions.versions_file)
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'nf_core_'  +  'proteinfamilies_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    ch_multiqc_files = ch_multiqc_files.mix(seqfuStageSections(FAA_SEQFU_SEQKIT.out.multiqc_files).collect().ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(CALCULATE_CLUSTER_DISTRIBUTION.out.mqc.collect { file -> file[1] }.ifEmpty([]))
    // Generation-stage summaries only: MERGE_FAMILIES's mgnifam re-runs would count merged families twice
    ch_multiqc_files = ch_multiqc_files.mix(CHUNK_AND_GENERATE_FAMILIES.out.stats.collect { file -> file[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(EXTRACT_FAMILY_REPS.out.map.collect { file -> file[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(redundancySection(REMOVE_REDUNDANCY.out.counts).collect().ifEmpty([]))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'proteinfamilies'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    emit:
    family_reps             = EXTRACT_FAMILY_REPS.out.fasta
    passed_through_families = ch_passed_through_families
    merged_families         = ch_merged_families
    family_names            = ch_family_names
    multiqc_report          = MULTIQC.out.report.map { _meta, report -> report } // channel: /path/to/multiqc_report.html
}

// Passed-through and redundancy-removed family files of each sample, grouped under a
// family-free [id] meta
def finalFilesPerSample(ch_passed_through, ch_families) {
    ch_passed_through
        .mix(ch_families)
        .map { meta, file -> [ [id: meta.id], file ] }
        .groupTuple()
}

// An MSA is Stockholm by its header line, since existing MSAs may have any file name
def isStockholm(msa) {
    msa.withInputStream { stream ->
        def input = msa.extension == 'gz' ? new java.util.zip.GZIPInputStream(stream) : stream
        input.newReader().readLine()?.trim()?.startsWith('# STOCKHOLM')
    }
}

// One stacked bar per sample: the families entering redundancy removal split into those kept
// (merged families included), removed as redundant, and merged away
def redundancySection(ch_counts) {
    ch_counts.collectFile { meta, counts ->
        def section = [
            id: 'family_redundancy',
            section_name: 'Redundancy removal',
            description: 'Families entering family redundancy removal and merging, and what became of them. Existing families passed through unchanged by an update skip this step.',
            plot_type: 'bargraph',
            pconfig: [ id: 'family-redundancy-plot', title: 'Redundancy removal: families', ylab: 'Families' ],
            categories: [
                'Final': [ name: 'Final' ],
                'Removed as redundant': [ name: 'Removed as redundant' ],
                'Merged away': [ name: 'Merged away' ]
            ],
            data: [
                (meta.id): [
                    'Final': counts.final_families,
                    'Removed as redundant': counts.removed_redundant,
                    'Merged away': counts.merged_away
                ]
            ]
        ]
        [ "${meta.id}_family_redundancy_mqc.json", groovy.json.JsonOutput.toJson(section) ]
    }
}

// One table row per sample: its final families with members, and how many of them are in clans
def clansSection(ch_summary) {
    ch_summary.collectFile { meta, summary ->
        def counts = new groovy.json.JsonSlurper().parseText(summary.text).counts
        def section = [
            id: 'family_clans',
            section_name: 'Family clans',
            description: 'Final families of each sample grouped into clans: families that largely cover the same residues of the same proteins. Families without members are not counted.',
            plot_type: 'table',
            pconfig: [ id: 'family-clans-table', title: 'Family clans' ],
            headers: [
                'families': [ title: 'Families', format: '{:,d}' ],
                'clans': [ title: 'Clans', format: '{:,d}' ],
                'families_in_clans': [ title: 'Families in clans', format: '{:,d}' ]
            ],
            data: [ (meta.id): counts.subMap(['families', 'clans', 'families_in_clans']) ]
        ]
        [ "${meta.id}_family_clans_mqc.json", groovy.json.JsonOutput.toJson(section) ]
    }
}

// SeqFu titles every report 'SeqFu stats' and names its row after the FASTA file, so each sample
// got its own section and stages differed only by file prefix. Rewrite each report into one
// section per stage ('Before/After preprocessing' under 'SeqFu stats'), one row per sample id
// (two samples may share a FASTA file name).
def seqfuStageSections(ch_seqfu_mqc) {
    ch_seqfu_mqc.collectFile { meta, mqc ->
        def stage = mqc.name.endsWith('_before_mqc.txt') ? 'before' : 'after'
        def lines = mqc.readLines().collect { line ->
            if (line.startsWith('# section_name:')) {
                return "# id: 'seqfu_${stage}'\n# parent_id: 'seqfu'\n# parent_name: 'SeqFu stats'\n# section_name: '${stage.capitalize()} preprocessing'"
            }
            if (line.startsWith('#') || line.startsWith('Sample\t') || !line) {
                return line
            }
            return meta.id + line.substring(line.indexOf('\t'))
        }
        [ "${meta.id}_seqfu_${stage}_mqc.txt", lines.join('\n') + '\n' ]
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
