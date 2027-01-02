process EXTRACT_FAMILY_REPS {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7d/7d0fee0217685dc2501570e1dd12076f9466175d0a37335ca424390cffec5fa1/data' :
        'community.wave.seqera.io/library/python:3.13.1--d00663700fcc8bcf' }"

    input:
    tuple val(meta), path(faa, stageAs: "faa/*")

    output:
    tuple val(meta), path("${prefix}_reps.faa")    , emit: fasta
    tuple val(meta), path("${prefix}_meta_mqc.csv"), emit: map
    tuple val("${task.process}"), val('python'), eval("python --version 2>&1 | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    # Named here for -resume to notice a change in the imported slice_names.py
    extract_family_reps.py \\
        ${args} \\
        --fasta_folder faa \\
        --num_threads ${task.cpus} \\
        --metadata ${prefix}_meta_mqc.csv \\
        --out_fasta ${prefix}_reps.faa
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_reps.faa
    touch ${prefix}_meta_mqc.csv
    """
}
