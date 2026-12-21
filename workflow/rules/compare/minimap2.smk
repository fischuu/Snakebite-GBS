rule compare__minimap2__map:
    """Map the clusters of the mock reference to the genome, or to its predicted fragments"""
    input:
        query=fasta_of_query,
        target=fasta_of_reference,
    output:
        temp(MINIMAP2 / "{query}_vs_{reference}.sam"),
    log:
        MINIMAP2 / "{query}_vs_{reference}.log",
    benchmark:
        MINIMAP2 / "benchmark/{query}_vs_{reference}.tsv"
    container:
        docker["minimap2"]
    params:
        folder=MINIMAP2,
    threads: esc("cpus", "compare__minimap2__map")
    resources:
        runtime=esc("runtime", "compare__minimap2__map"),
        mem_mb=esc("mem_mb", "compare__minimap2__map"),
        cpus_per_task=esc("cpus", "compare__minimap2__map"),
        slurm_partition=esc("partition", "compare__minimap2__map"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'compare__minimap2__map')['nvme']}",
        attempt=esc("attempt", "compare__minimap2__map"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec 2> "$try_log"
        debug "query={wildcards.query} target={wildcards.reference} threads={threads}"
        job_tmp tmp "{params.folder}/tmp.XXXXXX"
        minimap2 -t {threads} -ax sr -I8g --eqx --split-prefix="$tmp/split" {input.target} {input.query} > {output}
        mv "$try_log" {log}
        """


rule compare__minimap2__stats:
    """Sort the alignments, and count what mapped"""
    input:
        MINIMAP2 / "{query}_vs_{reference}.sam",
    output:
        bam=MINIMAP2 / "{query}_vs_{reference}.bam",
        csi=MINIMAP2 / "{query}_vs_{reference}.bam.csi",
        flags=MINIMAP2 / "{query}_vs_{reference}.flags.txt",
        flagstat=MINIMAP2 / "{query}_vs_{reference}.flagstat.txt",
        stats=MINIMAP2 / "{query}_vs_{reference}.stats.txt",
        coverage=MINIMAP2 / "{query}_vs_{reference}.coverage.tsv",
    log:
        MINIMAP2 / "{query}_vs_{reference}.stats.log",
    benchmark:
        MINIMAP2 / "benchmark/{query}_vs_{reference}.stats.tsv"
    container:
        docker["gbs"]
    params:
        folder=MINIMAP2,
    threads: esc("cpus", "compare__minimap2__stats")
    resources:
        runtime=esc("runtime", "compare__minimap2__stats"),
        mem_mb=esc("mem_mb", "compare__minimap2__stats"),
        cpus_per_task=esc("cpus", "compare__minimap2__stats"),
        slurm_partition=esc("partition", "compare__minimap2__stats"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'compare__minimap2__stats')['nvme']}",
        attempt=esc("attempt", "compare__minimap2__stats"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec 2> "$try_log"
        debug "query={wildcards.query} target={wildcards.reference}"
        job_tmp tmp "{params.folder}/tmp.XXXXXX"
        sed '/^@/d' {input} | cut -f2 | sort -T "$tmp" | uniq -c > {output.flags}
        samtools flagstat {input} > {output.flagstat}
        samtools stats {input} > {output.stats}
        samtools view -b {input} | samtools sort -@ {threads} -T "$tmp/sort" -o {output.bam} -
        samtools index -c {output.bam} {output.csi}
        samtools idxstats {output.bam} > {output.coverage}
        mv "$try_log" {log}
        """


rule compare__minimap2:
    """The clusters of the draft and of the mock reference on the genome and its fragments"""
    input:
        [
            MINIMAP2 / f"{query}_vs_{reference}.flagstat.txt"
            for query in ("clusters", "mock")
            for reference in COMPARE_WITH
        ],
