rule compare__stringtie__assemble:
    """Join the reads of a sample that overlap in the genome to loci. The reads are DNA, so this isn't about transcripts"""
    input:
        bam=BWA / "genome" / "{sample_id}.bam",
    output:
        STRINGTIE / "{sample_id}.gtf",
    log:
        STRINGTIE / "{sample_id}.log",
    benchmark:
        STRINGTIE / "benchmark/{sample_id}.tsv"
    container:
        docker["stringtie"]
    threads: esc("cpus", "compare__stringtie__assemble")
    resources:
        runtime=esc("runtime", "compare__stringtie__assemble"),
        mem_mb=esc("mem_mb", "compare__stringtie__assemble"),
        cpus_per_task=esc("cpus", "compare__stringtie__assemble"),
        slurm_partition=esc("partition", "compare__stringtie__assemble"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'compare__stringtie__assemble')['nvme']}",
        attempt=esc("attempt", "compare__stringtie__assemble"),
    shell:
        """
        exec > {log} 2>&1
        debug "sample={wildcards.sample_id} threads={threads}"
        stringtie -m 50 -s 1 {input.bam} -p {threads} -v -o {output}
        # The lines at the start aren't GTF
        sed -i '/^#/d' {output}
        """


rule compare__stringtie__merge:
    """Merge the loci of all samples"""
    input:
        [STRINGTIE / f"{sample_id}.gtf" for sample_id in SAMPLES],
    output:
        STRINGTIE / "merge" / "loci.gtf",
    log:
        STRINGTIE / "merge" / "merge.log",
    benchmark:
        STRINGTIE / "merge" / "benchmark/merge.tsv"
    container:
        docker["stringtie"]
    params:
        folder=STRINGTIE / "merge",
        min_tpm=params["compare"]["stringtie"]["min_tpm"],
    threads: esc("cpus", "compare__stringtie__merge")
    resources:
        runtime=esc("runtime", "compare__stringtie__merge"),
        mem_mb=esc("mem_mb", "compare__stringtie__merge"),
        cpus_per_task=esc("cpus", "compare__stringtie__merge"),
        slurm_partition=esc("partition", "compare__stringtie__merge"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'compare__stringtie__merge')['nvme']}",
        attempt=esc("attempt", "compare__stringtie__merge"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec > "$try_log" 2>&1
        debug "min_tpm={params.min_tpm} files={input}"
        job_tmp tmp "{params.folder}/tmp.XXXXXX"
        # StringTie stops at a file without loci
        for gtf in {input}; do
            if [ "$(wc -l < "$gtf")" -gt 2 ]; then echo "$gtf"; fi
        done > "$tmp/files.txt"
        if [ -s "$tmp/files.txt" ]; then
            stringtie --merge -F 0 -T {params.min_tpm} -o {output} "$tmp/files.txt"
            sed -i '/^#/d' {output}
        else
            echo "WARNING: no sample has loci in the genome, so the result is empty"
            touch {output}
        fi
        mv "$try_log" {log}
        """


rule compare__stringtie:
    """The places of the genome that have reads, for each sample and for all together"""
    input:
        [STRINGTIE / f"{sample_id}.gtf" for sample_id in SAMPLES],
        rules.compare__stringtie__merge.output,
