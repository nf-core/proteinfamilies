/*
    FAMILY MERGING

    Groups similar families into pools, merges their seed MSAs into a single combined
    seed, then rebuilds final family models via GENERATE_FAMILIES. The merged_id
    encodes which original families were combined (e.g., 'sample_1_7' from 'sample_1'
    and 'sample_7'); for very large pools it collapses to a stable hash so the
    resulting output filename stays within the filesystem's name-length limit. With
    merged_family_name 'existing', a merge holding an updated family (at most one, see
    POOL_SIMILAR_COMPONENTS) takes its name instead. A merged family's meta holds the
    merged_id and members of its merge, so no output is matched to a merge by name.
*/

include { POOL_SIMILAR_COMPONENTS       } from '../../../modules/local/pool_similar_components/main'
include { MERGE_SEEDS                   } from '../../../modules/local/merge_seeds/main'
include { GENERATE_FAMILIES             } from '../../../subworkflows/local/generate_families'
include { GENERATE_FAMILIES_ITERATIVELY } from '../../../subworkflows/local/generate_families_iteratively'

workflow MERGE_FAMILIES {
    take:
    similarities                        // tuple val(meta), path(csv), val(updated_families)
    seed_msa                            // tuple val(meta), path(aln), one per family, meta [id, family, label, origin], and stem if created
    sequences                           // tuple val(meta), path(fasta), meta [id, pool: 'create' or 'update']
    family_generation_algorithm         // string ["standard", "iterative"]
    alignment_tool                      // string ["famsa", "mafft"]
    skip_seed_msa_trimming              // boolean
    skip_recruiting                     // boolean
    recruit_min_model_coverage          // number [0.0, 1.0]
    merged_family_name                  // string ["existing", "new"]

    main:

    POOL_SIMILAR_COMPONENTS( similarities )

    // Pair each pool with its own sample's seeds, keeping only the pool's members: staging every
    // seed of the sample into every task exhausts the head job's heap on large samples.
    // Seeds are keyed by family once per sample, so each pool is a lookup, not a scan.
    ch_seeds_by_family = seed_msa
        .map { meta, seed -> [ [id: meta.id], [ meta, seed ] ] }
        .groupTuple()
        .map { meta, families -> [ meta, families.collectEntries { family, seed -> [ family.family, [ family, seed ] ] } ] }

    // A merge recruits from the pool in its meta. A merge holding an updated family keeps that
    // name in the standard algorithm only: mgnifam names every family it builds `<prefix>_<n>`
    def keep_updated_name = merged_family_name == 'existing' && family_generation_algorithm == 'standard'
    ch_input_for_merge_seeds = POOL_SIMILAR_COMPONENTS.out.pooled_components
        .splitCsv( by:1 )
        .combine(ch_seeds_by_family, by: 0)
        .map { meta, components, seedsByFamily ->
            def missing = components.findAll { component -> !seedsByFamily[component] }
            if (missing) {
                error("[nf-core/proteinfamilies] ERROR: Cannot merge families ${components.join(', ')} of sample ${meta.id}: no seed MSA for ${missing.join(', ')}.")
            }
            def members = components.collect { component -> seedsByFamily[component] }
            def merged  = mergedMeta(meta.id, members.collect { family, _seed -> family }, keep_updated_name)
            [ merged.subMap('id', 'pool'), merged, members.collect { _family, seed -> seed } ]
        }
        .combine(sequences, by: 0)
        .multiMap { key, meta, seeds, fasta ->
            components: [ meta, meta.members.join(',') ]
            seed_msa  : [ [id: key.id], seeds ]
            sequences : family_generation_algorithm == 'iterative' ? fasta : []
        }

    MERGE_SEEDS( ch_input_for_merge_seeds.components, ch_input_for_merge_seeds.seed_msa, ch_input_for_merge_seeds.sequences )

    // The iterative algorithm rebuilds a family from a cluster rather than from a seed
    // alignment, so it takes the merged membership MERGE_SEEDS writes alongside the seed,
    // under the names the members' sequences have in the recruited pool.
    if (family_generation_algorithm == 'iterative') {
        GENERATE_FAMILIES_ITERATIVELY( sequences, MERGE_SEEDS.out.clusters )
        ch_families = GENERATE_FAMILIES_ITERATIVELY.out
    } else {
        GENERATE_FAMILIES (
            sequences,
            MERGE_SEEDS.out.merged_seed_msa,
            alignment_tool,
            skip_seed_msa_trimming,
            skip_recruiting,
            recruit_min_model_coverage
        )
        ch_families = GENERATE_FAMILIES.out
    }

    // Only a pool that produced a family replaces its source families. unique: the iterative
    // algorithm can build several families from one merge
    ch_merged_pools = ch_families.fasta
        .map { meta, _fasta -> [ [id: meta.id], [ meta.merged_id, meta.members.join(',') ] ] }
        .unique()
        .groupTuple(sort: { a, b -> a[0] <=> b[0] })

    // The source families each sample's merges replace, one per line
    ch_merged_component_ids = ch_merged_pools
        .collectFile { meta, merges -> [ "${meta.id}.merged_component_ids.txt", merges.collectMany { merge -> merge[1].tokenize(',') }.sort().join('\n') + '\n' ] }
        .map { ids -> [ [id: ids.name - '.merged_component_ids.txt'], ids ] }

    emit:
    seed_msa        = ch_families.seed_msa
    full_msa        = ch_families.full_msa
    fasta           = ch_families.fasta
    hmm             = ch_families.hmm
    pooled_ids      = ch_merged_component_ids // [meta, txt], samples with a merge that produced a family only
    merged_families = ch_merged_pools         // [meta, [[merged_id, 'member,...'], ...]], idem
}

// Meta of the family merged from the given ones (their metas). It is named after the labels of its
// created families, then its updated one's (at most one), e.g. 'sample_1_7' or 'sample_1_Ank'
def mergedMeta(id, families, keep_updated_name) {
    def created  = families.findAll { family -> family.origin == 'created' }
    def updated  = families.findAll { family -> family.origin == 'updated' }
    def stem     = created[0].stem
    def readable = (created + updated).collect { family -> family.label }.join('_')
    // The name becomes the output-file prefix of every merged-family process, so it must fit the
    // filesystem's 255-byte name limit. Large pools (dozens of families) would overflow it; in
    // that case fall back to a short, stable hash of the members.
    def label    = "${stem}_${readable}".length() <= 200 ? readable : "${families.size()}fams_${readable.md5().take(10)}".toString()
    def name     = "${stem}_${label}".toString()
    if (keep_updated_name && updated) {
        label = updated[0].label
        name  = updated[0].family
    }
    return [
        id: id,
        family: name,
        label: label,
        stem: stem,
        origin: 'merged',
        merged_id: name,
        members: families.collect { family -> family.family },
        pool: updated ? 'update' : 'create' // the sequences its families were built from
    ]
}
