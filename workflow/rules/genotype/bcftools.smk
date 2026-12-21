rule genotype__bcftools__positions:
    """The positions of the existing variants as a BED file"""
    input:
        lambda wildcards: existing_file(EXISTING_VARIANTS),
    output:
        BCFTOOLS / "positions.bed",
    log:
        BCFTOOLS / "positions.log",
    benchmark:
        BCFTOOLS / "benchmark/positions.tsv"
    container:
        docker["python"]
    threads: esc("cpus", "genotype__bcftools__positions")
    resources:
        runtime=esc("runtime", "genotype__bcftools__positions"),
        mem_mb=esc("mem_mb", "genotype__bcftools__positions"),
        cpus_per_task=esc("cpus", "genotype__bcftools__positions"),
        slurm_partition=esc("partition", "genotype__bcftools__positions"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'genotype__bcftools__positions')['nvme']}",
        attempt=esc("attempt", "genotype__bcftools__positions"),
    shell:
        """
        exec 2> {log}
        debug "variants={input}"
        # With --force, gzip passes on what isn't compressed
        gzip --decompress --force --stdout {input} |
            awk -v OFS='\\t' '!/^#/ {{ longest = length($4) > length($5) ? length($4) : length($5); print $1, $2 - 1, $2 + longest - 1 }}' > {output}
        if [ ! -s {output} ]; then
            echo "ERROR: {input} has no variants" >&2
            exit 1
        fi
        """


rule genotype__bcftools__call:
    """Genotype a sample at the existing variants"""
    input:
        bam=BWA / "existing" / "{sample_id}.bam",
        csi=BWA / "existing" / "{sample_id}.bam.csi",
        fasta=EXISTING_FASTA,
        fai=f"{EXISTING_FASTA}.fai",
        positions=rules.genotype__bcftools__positions.output,
    output:
        vcf=BCFTOOLS / "{sample_id}.vcf.gz",
        csi=BCFTOOLS / "{sample_id}.vcf.gz.csi",
    log:
        BCFTOOLS / "{sample_id}.log",
    benchmark:
        BCFTOOLS / "benchmark/{sample_id}.tsv"
    container:
        docker["samtools"]
    params:
        folder=BCFTOOLS,
    threads: esc("cpus", "genotype__bcftools__call")
    resources:
        runtime=esc("runtime", "genotype__bcftools__call"),
        mem_mb=esc("mem_mb", "genotype__bcftools__call"),
        cpus_per_task=esc("cpus", "genotype__bcftools__call"),
        slurm_partition=esc("partition", "genotype__bcftools__call"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'genotype__bcftools__call')['nvme']}",
        attempt=esc("attempt", "genotype__bcftools__call"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec 2> "$try_log"
        debug "sample={wildcards.sample_id}"
        job_tmp tmp "{params.folder}/tmp.XXXXXX"
        samtools mpileup --positions {input.positions} -B -g -f {input.fasta} {input.bam} | bcftools call -c -Oz -o "$tmp/calls.vcf.gz"
        # The alignments have no read groups, so the sample would have the path of its file as its name
        echo "{wildcards.sample_id}" > "$tmp/name.txt"
        bcftools reheader --samples "$tmp/name.txt" --output {output.vcf} "$tmp/calls.vcf.gz"
        bcftools index --csi {output.vcf}
        mv "$try_log" {log}
        """


rule genotype__bcftools__merge:
    """Put the genotypes of all samples into one file"""
    input:
        vcfs=[BCFTOOLS / f"{sample_id}.vcf.gz" for sample_id in SAMPLES],
        csis=[BCFTOOLS / f"{sample_id}.vcf.gz.csi" for sample_id in SAMPLES],
    output:
        GENOTYPE / "vcf" / "genotypes.vcf",
    log:
        GENOTYPE / "vcf" / "genotypes.log",
    benchmark:
        GENOTYPE / "vcf" / "benchmark/merge.tsv"
    container:
        docker["samtools"]
    params:
        # bcftools merge refuses a single file
        command="merge" if len(SAMPLES) > 1 else "view",
    threads: esc("cpus", "genotype__bcftools__merge")
    resources:
        runtime=esc("runtime", "genotype__bcftools__merge"),
        mem_mb=esc("mem_mb", "genotype__bcftools__merge"),
        cpus_per_task=esc("cpus", "genotype__bcftools__merge"),
        slurm_partition=esc("partition", "genotype__bcftools__merge"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'genotype__bcftools__merge')['nvme']}",
        attempt=esc("attempt", "genotype__bcftools__merge"),
    shell:
        """
        exec 2> {log}
        debug "command={params.command} threads={threads}"
        # Without the line for each cluster, of which there can be a hundred thousand
        bcftools {params.command} {input.vcfs} --threads {threads} -Ov | grep -v '##contig=<ID=' > {output}
        """


rule genotype__bcftools:
    """The genotypes of all samples at the existing variants"""
    input:
        rules.genotype__bcftools__merge.output,
