rule compare__variants__map:
    """Map the surroundings of the variants to the genome, to see where in the genome a variant of the mock reference is"""
    input:
        flanks=FLANKS / "{query}.fa",
        index=index_files("genome"),
    output:
        bam=VARIANTS_ON_GENOME / "{query}.bam",
        csi=VARIANTS_ON_GENOME / "{query}.bam.csi",
        flagstat=VARIANTS_ON_GENOME / "{query}.flagstat.txt",
    log:
        VARIANTS_ON_GENOME / "{query}.log",
    benchmark:
        VARIANTS_ON_GENOME / "benchmark/{query}.tsv"
    wildcard_constraints:
        query="draft|mock",
    container:
        docker["gbs"]
    params:
        prefix=BWA_INDEX / "genome",
        folder=VARIANTS_ON_GENOME,
        min_mapq=params["align"]["samtools"]["min_mapq"],
        require_flags=params["align"]["samtools"]["require_flags"],
        exclude_flags=params["align"]["samtools"]["exclude_flags"],
    threads: esc("cpus", "compare__variants__map")
    resources:
        runtime=esc("runtime", "compare__variants__map"),
        mem_mb=esc("mem_mb", "compare__variants__map"),
        cpus_per_task=esc("cpus", "compare__variants__map"),
        slurm_partition=esc("partition", "compare__variants__map"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'compare__variants__map')['nvme']}",
        attempt=esc("attempt", "compare__variants__map"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec 2> "$try_log"
        debug "query={wildcards.query} threads={threads}"
        job_tmp tmp "{params.folder}/tmp.XXXXXX"
        bwa mem -t {threads} -M {params.prefix} {input.flanks} | samtools view -b -o "$tmp/all.bam" -
        samtools flagstat "$tmp/all.bam" > {output.flagstat}
        samtools view -b -q {params.min_mapq} -f {params.require_flags} -F {params.exclude_flags} "$tmp/all.bam" |
            samtools sort -T "$tmp/sort" -o {output.bam} -
        samtools index -c {output.bam} {output.csi}
        mv "$try_log" {log}
        """


rule compare__variants:
    """The places of the variants in the genome, for the mock reference and its draft"""
    input:
        [VARIANTS_ON_GENOME / f"{query}.bam" for query in ("draft", "mock")],
