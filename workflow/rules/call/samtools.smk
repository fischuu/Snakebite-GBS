rule call__samtools__pileup:
    """List the bases that the reads of a sample have at every position of a reference"""
    input:
        bam=BWA / "{reference}" / "{sample_id}.bam",
        csi=BWA / "{reference}" / "{sample_id}.bam.csi",
        fasta=fasta_of_reference,
        fai=lambda wildcards: f"{fasta_of_reference(wildcards)}.fai",
    output:
        temp(PILEUP / "{reference}" / "{sample_id}.mpileup"),
    log:
        PILEUP / "{reference}" / "{sample_id}.log",
    benchmark:
        PILEUP / "{reference}" / "benchmark/{sample_id}.tsv"
    container:
        docker["gbs"]
    params:
        min_base_quality=params["call"]["samtools"]["min_base_quality"],
        min_mapq=params["call"]["samtools"]["min_mapq"],
        extra=params["call"]["samtools"]["extra"],
    threads: esc("cpus", "call__samtools__pileup")
    resources:
        runtime=esc("runtime", "call__samtools__pileup"),
        mem_mb=esc("mem_mb", "call__samtools__pileup"),
        cpus_per_task=esc("cpus", "call__samtools__pileup"),
        slurm_partition=esc("partition", "call__samtools__pileup"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'call__samtools__pileup')['nvme']}",
        attempt=esc("attempt", "call__samtools__pileup"),
    shell:
        """
        exec 2> {log}
        debug "sample={wildcards.sample_id} reference={wildcards.reference} extra={params.extra}"
        samtools mpileup -Q {params.min_base_quality} -q {params.min_mapq} {params.extra} -f {input.fasta} {input.bam} > {output}
        """


rule call__samtools:
    """The pileups of all samples. They are large and temporary, so they are only made if this is asked for by name"""
    input:
        [
            PILEUP / reference / f"{sample_id}.mpileup"
            for reference in CALL_IN
            for sample_id in SAMPLES
        ],
