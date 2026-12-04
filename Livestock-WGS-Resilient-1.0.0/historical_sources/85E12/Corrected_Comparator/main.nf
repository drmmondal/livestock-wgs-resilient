nextflow.enable.dsl=2
params.samples = null
params.ref = null
params.sample_id = null
params.outdir = null
params.identity = null
process ALIGN {
    cpus 2
    cache 'deep'
    publishDir params.outdir, mode: 'copy', overwrite: true
    input:
    tuple val(id), path(r1, stageAs: 'R1.fq'), path(r2, stageAs: 'R2.fq'), val(n)
    path bundle
    path scripts
    val sample_id
    val identity
    output:
    tuple val(id), path("${id}.bam"), path("${id}.json")
    script:
    """
    export SP3_SAMPLE_ID='${sample_id}'
    python3 -B ${scripts}/task.py ${bundle}/ARS1_genomic.fna R1.fq R2.fq ${n} ${id}.bam
    """
}
workflow {
    if (!params.samples || !params.ref || !params.outdir || !params.identity || !(params.sample_id ==~ /[A-Za-z0-9_.-]+/)) error 'Missing or invalid parameters'
    reads = Channel.fromPath(params.samples, checkIfExists: true).splitCsv(header:true, sep:'\t').map { r ->
        if (!(r.id ==~ /[A-Za-z0-9_-]+/) || !(r.pairs ==~ /[1-9][0-9]*/)) error 'Invalid manifest row'
        tuple(r.id, file(r.r1, checkIfExists:true), file(r.r2, checkIfExists:true), r.pairs.toInteger())
    }
    ALIGN(reads, file(params.ref, checkIfExists:true), file("${projectDir}/shared", checkIfExists:true), params.sample_id, params.identity)
}
