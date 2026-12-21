rule compare__subread__count:
    """Count the reads of a sample at each locus of the genome"""
    input:
        bam=BWA / "genome" / "{sample_id}.bam",
        gtf=rules.compare__stringtie__merge.output,
    output:
        counts=SUBREAD / "{sample_id}.txt",
        summary=SUBREAD / "{sample_id}.txt.summary",
    log:
        SUBREAD / "{sample_id}.log",
    benchmark:
        SUBREAD / "benchmark/{sample_id}.tsv"
    container:
        docker["subread"]
    threads: esc("cpus", "compare__subread__count")
    resources:
        runtime=esc("runtime", "compare__subread__count"),
        mem_mb=esc("mem_mb", "compare__subread__count"),
        cpus_per_task=esc("cpus", "compare__subread__count"),
        slurm_partition=esc("partition", "compare__subread__count"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'compare__subread__count')['nvme']}",
        attempt=esc("attempt", "compare__subread__count"),
    shell:
        """
        exec > {log} 2>&1
        debug "sample={wildcards.sample_id} threads={threads}"
        if [ -s {input.gtf} ]; then
            featureCounts --primary -M -T {threads} -a {input.gtf} -t transcript -g gene_id -o {output.counts} {input.bam}
        else
            echo "WARNING: there are no loci to count, so the result is empty"
            touch {output.counts} {output.summary}
        fi
        """


rule compare__subread:
    """The reads of every sample at the loci of the genome"""
    input:
        [SUBREAD / f"{sample_id}.txt" for sample_id in SAMPLES],
