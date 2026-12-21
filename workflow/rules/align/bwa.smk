rule align__bwa__index:
    """Index one of the references for BWA"""
    input:
        fasta_of_reference,
    output:
        index_files("{reference}"),
    log:
        BWA_INDEX / "{reference}.log",
    benchmark:
        BWA_INDEX / "benchmark/{reference}.tsv"
    container:
        docker["gbs"]
    params:
        prefix=lambda w: BWA_INDEX / w.reference,
    threads: esc("cpus", "align__bwa__index")
    resources:
        runtime=esc("runtime", "align__bwa__index"),
        mem_mb=esc("mem_mb", "align__bwa__index"),
        cpus_per_task=esc("cpus", "align__bwa__index"),
        slurm_partition=esc("partition", "align__bwa__index"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'align__bwa__index')['nvme']}",
        attempt=esc("attempt", "align__bwa__index"),
    shell:
        """
        exec > {log} 2>&1
        debug "reference={input}"
        bwa index -a bwtsw -p {params.prefix} {input}
        """


rule align__bwa__map:
    """Map the reads of a sample to one of the references, count what mapped, and sort the alignments that are kept"""
    input:
        reads=[TRIMMED / f"{{sample_id}}_{end}.fq.gz" for end in ENDS],
        index=index_files("{reference}"),
    output:
        bam=BWA / "{reference}" / "{sample_id}.bam",
        csi=BWA / "{reference}" / "{sample_id}.bam.csi",
        flagstat=BWA / "{reference}" / "{sample_id}.flagstat.txt",
        coverage=BWA / "{reference}" / "{sample_id}.coverage.tsv",
    log:
        BWA / "{reference}" / "{sample_id}.log",
    benchmark:
        BWA / "{reference}" / "benchmark/{sample_id}.tsv"
    container:
        docker["gbs"]
    params:
        prefix=lambda w: BWA_INDEX / w.reference,
        folder=lambda w: BWA / w.reference,
        extra=params["align"]["bwa"]["extra"],
        min_mapq=params["align"]["samtools"]["min_mapq"],
        require_flags=params["align"]["samtools"]["require_flags"],
        exclude_flags=params["align"]["samtools"]["exclude_flags"],
    threads: esc("cpus", "align__bwa__map")
    resources:
        runtime=esc("runtime", "align__bwa__map"),
        mem_mb=esc("mem_mb", "align__bwa__map"),
        cpus_per_task=esc("cpus", "align__bwa__map"),
        slurm_partition=esc("partition", "align__bwa__map"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'align__bwa__map')['nvme']}",
        attempt=esc("attempt", "align__bwa__map"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec 2> "$try_log"
        debug "sample={wildcards.sample_id} reference={wildcards.reference} threads={threads} extra={params.extra}"
        job_tmp tmp "{params.folder}/tmp.XXXXXX"

        bwa mem -t {threads} -M {params.extra} {params.prefix} {input.reads} | samtools view -b -o "$tmp/all.bam" -
        # Before the filter, so that the share of mapped reads is in it
        samtools flagstat "$tmp/all.bam" > {output.flagstat}

        samtools view -b -q {params.min_mapq} -f {params.require_flags} -F {params.exclude_flags} "$tmp/all.bam" |
            samtools sort -@ {threads} -T "$tmp/sort" -o {output.bam} -
        # CSI and not BAI, which ends at 512 Mb
        samtools index -c {output.bam} {output.csi}
        samtools idxstats {output.bam} > {output.coverage}

        mv "$try_log" {log}
        """


rule align__bwa:
    """The alignments of all samples to every reference"""
    input:
        [
            BWA / reference / f"{sample_id}.bam"
            for reference in ALIGN_TO
            for sample_id in SAMPLES
        ],
