rule compare__read_ends__run:
    """Look at the bases next to the read pairs of a sample in the genome, where the enzyme sites should be"""
    input:
        bam=BWA / "genome" / "{sample_id}.bam",
        loci=LOCI / "mock.coverage.bed",
        gtf=STRINGTIE / "{sample_id}.gtf",
        genome=GENOME_FASTA,
        fai=f"{GENOME_FASTA}.fai",
    output:
        pairs=READ_ENDS / "{sample_id}.pairs.bedpe",
        left_bed=READ_ENDS / "{sample_id}.left.bed",
        right_bed=READ_ENDS / "{sample_id}.right.bed",
        left=READ_ENDS / "{sample_id}.left.fa",
        right=READ_ENDS / "{sample_id}.right.fa",
        in_mock=READ_ENDS / "{sample_id}.in_mock.bed",
    log:
        READ_ENDS / "{sample_id}.log",
    benchmark:
        READ_ENDS / "benchmark/{sample_id}.tsv"
    container:
        docker["gbs"]
    params:
        folder=READ_ENDS,
    threads: esc("cpus", "compare__read_ends__run")
    resources:
        runtime=esc("runtime", "compare__read_ends__run"),
        mem_mb=esc("mem_mb", "compare__read_ends__run"),
        cpus_per_task=esc("cpus", "compare__read_ends__run"),
        slurm_partition=esc("partition", "compare__read_ends__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'compare__read_ends__run')['nvme']}",
        attempt=esc("attempt", "compare__read_ends__run"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec 2> "$try_log"
        debug "sample={wildcards.sample_id} threads={threads}"
        job_tmp tmp "{params.folder}/tmp.XXXXXX"

        samtools view -b -f 0x2 {input.bam} | samtools sort -n -@ {threads} -T "$tmp/sort" -o "$tmp/names.bam" -
        if [ "$(samtools view -c "$tmp/names.bam")" -eq 0 ]; then
            echo "WARNING: the sample has no proper pairs, which is normal for single-end reads. The results are empty" >&2
            touch {output.pairs} {output.left_bed} {output.right_bed}
        else
            bedtools bamtobed -bedpe -i "$tmp/names.bam" > {output.pairs}
            # The smallest and the largest coordinate of each pair. See "Known problems" in docs/10-Troubleshooting.md for the
            # first one, which is wrong if the names of the chromosomes are only numbers
            cut -f1,2,3,5,6 {output.pairs} |
                awk 'BEGIN {{ OFS = "\\t" }} {{a=0; b=0; for (i=1;i<=NF;i++) if ($i < a || i == 1) a = $i; if(a<6) a=6; else if($i > b|| i == 1)b = $i; print $1, a-6, a}}' > {output.left_bed}
            cut -f1,2,3,5,6 {output.pairs} |
                awk 'BEGIN {{ OFS = "\\t" }} {{a=0; b=0; for (i=1;i<=NF;i++) if ($i < a || i == 1) a = $i; else if($i > b|| i == 1) b = $i; print $1,b,b+6}}' > {output.right_bed}
        fi
        bedtools getfasta -fi {input.genome} -bed {output.left_bed} > {output.left}
        bedtools getfasta -fi {input.genome} -bed {output.right_bed} > {output.right}
        # Which places of the mock reference have reads of this sample
        bedtools intersect -wa -a {input.loci} -b {input.gtf} > {output.in_mock}

        mv "$try_log" {log}
        """


rule compare__read_ends:
    """The bases next to the read pairs of every sample"""
    input:
        [READ_ENDS / f"{sample_id}.in_mock.bed" for sample_id in SAMPLES],
