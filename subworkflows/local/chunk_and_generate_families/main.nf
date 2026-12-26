/*
    CLUSTER CHUNKING AND FAMILY MODEL GENERATION

    Splits a sample's clusters into chunks and turns each chunk into family models with the
    selected algorithm. Chunking lives here because its form follows the algorithm: the
    standard one aligns one cluster per task and so takes a FASTA per cluster, while the
    iterative one builds many families per task and so takes a TSV of clusters plus the
    sequence pool to recruit from.

    Both algorithms emit the same per-family channels, so everything downstream is unaware
    of which one ran. The iterative one also emits mgnifam's per-chunk run summaries for MultiQC.

    Every chunk gets its meta here, and nothing downstream reads it back from a name:
      family - the family's name, unique within its sample ('s_3')
      label  - the name without its stem ('3'), from which merged names are built
      stem   - what the sample's new families are named after ('s', see nameStem)
      origin - 'created', next to 'updated' (UPDATE_FAMILIES) and 'merged' (MERGE_FAMILIES)
    The iterative algorithm extends family and label by '_<n>' for each family of a chunk.
*/

include { CHUNK_CLUSTERS               } from '../../../modules/local/chunk_clusters/main'
include { GENERATE_FAMILIES            } from '../../../subworkflows/local/generate_families'
include { GENERATE_FAMILIES_ITERATIVELY } from '../../../subworkflows/local/generate_families_iteratively'
include { validateNameStems            } from '../../../subworkflows/local/utils_nfcore_proteinfamilies_pipeline'

workflow CHUNK_AND_GENERATE_FAMILIES {
    take:
    sequences                           // tuple val(meta), path(fasta)
    clusters                            // tuple val(meta), path(tsv)
    family_generation_algorithm         // string ["standard", "iterative"]
    clustering_min_cluster_size         // integer
    iterative_clusters_per_chunk        // integer
    alignment_tool                      // string ["famsa", "mafft"]
    skip_seed_msa_trimming              // boolean
    skip_recruiting                     // boolean
    recruit_min_model_coverage          // number [0.0, 1.0]
    name_stems                          // tuple val(meta), val(stem)

    main:
    validateNameStems( name_stems )

    def iterative = family_generation_algorithm == 'iterative'

    CHUNK_CLUSTERS( clusters, sequences, clustering_min_cluster_size, iterative ? 'tsv' : 'fasta', iterative_clusters_per_chunk )

    // tokenize('_').last() extracts the numeric suffix from filenames like 'sample_1.faa.gz' as the chunk ID.
    ch_chunks = ( iterative ? CHUNK_CLUSTERS.out.cluster_chunks : CHUNK_CLUSTERS.out.fasta_chunks )
        .transpose()
        .combine(name_stems, by: 0)
        .map { meta, file_path, stem ->
            def label = file(file_path, checkIfExists: true).baseName.tokenize('_').last()
            [ [id: meta.id, family: "${stem}_${label}".toString(), label: label, stem: stem, origin: 'created'], file_path ]
        }

    def ch_stats = channel.empty()
    if (iterative) {
        GENERATE_FAMILIES_ITERATIVELY( sequences, ch_chunks )
        ch_families = GENERATE_FAMILIES_ITERATIVELY.out
        ch_stats    = GENERATE_FAMILIES_ITERATIVELY.out.stats
    } else {
        GENERATE_FAMILIES (
            sequences,
            ch_chunks,
            alignment_tool,
            skip_seed_msa_trimming,
            skip_recruiting,
            recruit_min_model_coverage
        )
        ch_families = GENERATE_FAMILIES.out
    }

    emit:
    seed_msa = ch_families.seed_msa
    full_msa = ch_families.full_msa
    fasta    = ch_families.fasta
    hmm      = ch_families.hmm
    stats    = ch_stats // iterative only: per-chunk mgnifam run summaries
    chunks   = ch_chunks // the chunks generation started from (standard: one cluster each)
}
