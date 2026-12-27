process FILTER_RECRUITED {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/83/8372f6241b480332d91bc00a88ec8c72c8f7fcc9994177a5dd67a07007cd6e32/data' :
        'community.wave.seqera.io/library/biopython:1.85--6f761292fa9881b4' }"

    input:
    // Staged in a subfolder: an output of the same name would overwrite the user's file through its link
    tuple val(meta), path(domtbl), path(fa, stageAs: "input/*")
    val(length_threshold)

    output:
    tuple val(meta), path("${prefix}.faa.gz"), emit: fasta, optional: true
    tuple val("${task.process}"), val('python'), eval("python --version 2>&1 | sed 's/Python //'"), emit: versions_python, topic: versions
    tuple val("${task.process}"), val('biopython'), eval("python -c \"import importlib.metadata; print(importlib.metadata.version('biopython'))\""), emit: versions_biopython, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    # Named here for -resume to notice a change in the imported slice_names.py
    filter_recruited.py \\
        --domtbl ${domtbl} \\
        --fasta ${fa} \\
        --length_threshold ${length_threshold} \\
        --out_fasta ${prefix}.faa.gz \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.faa.gz
    """
}
