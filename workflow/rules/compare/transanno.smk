rule compare__transanno__align:
    """Align the mock reference to the genome, for the coordinates of one in the other"""
    input:
        genome=GENOME_FASTA,
        mock=MOCK_FASTA,
    output:
        TRANSANNO / "mock.paf",
    log:
        TRANSANNO / "align.log",
    benchmark:
        TRANSANNO / "benchmark/align.tsv"
    container:
        docker["minimap2"]
    threads: esc("cpus", "compare__transanno__align")
    resources:
        runtime=esc("runtime", "compare__transanno__align"),
        mem_mb=esc("mem_mb", "compare__transanno__align"),
        cpus_per_task=esc("cpus", "compare__transanno__align"),
        slurm_partition=esc("partition", "compare__transanno__align"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'compare__transanno__align')['nvme']}",
        attempt=esc("attempt", "compare__transanno__align"),
    shell:
        """
        exec 2> {log}
        debug "threads={threads}"
        minimap2 -t {threads} -cx sr --cs {input.genome} {input.mock} > {output}
        """


rule compare__transanno__lift:
    """Give the variants of the mock reference their coordinates in the genome"""
    input:
        paf=rules.compare__transanno__align.output,
        vcf=VCF / "mock.filtered.vcf",
        genome=GENOME_FASTA,
        genome_fai=f"{GENOME_FASTA}.fai",
        mock=MOCK_FASTA,
        mock_fai=f"{MOCK_FASTA}.fai",
    output:
        chain=TRANSANNO / "mock.chain",
        lifted=TRANSANNO / "lifted.vcf",
        failed=TRANSANNO / "failed.vcf",
    log:
        TRANSANNO / "lift.log",
    benchmark:
        TRANSANNO / "benchmark/lift.tsv"
    container:
        docker["transanno"]
    threads: esc("cpus", "compare__transanno__lift")
    resources:
        runtime=esc("runtime", "compare__transanno__lift"),
        mem_mb=esc("mem_mb", "compare__transanno__lift"),
        cpus_per_task=esc("cpus", "compare__transanno__lift"),
        slurm_partition=esc("partition", "compare__transanno__lift"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'compare__transanno__lift')['nvme']}",
        attempt=esc("attempt", "compare__transanno__lift"),
    shell:
        """
        exec > {log} 2>&1
        debug "paf={input.paf} vcf={input.vcf}"
        transanno minimap2chain {input.paf} --output {output.chain}
        transanno liftvcf -m --chain {output.chain} --query {input.genome} --reference {input.mock} --vcf {input.vcf} \
            -o {output.lifted} --fail {output.failed}
        """


rule compare__transanno:
    """The variants of the mock reference with their coordinates in the genome. Only made if this is asked for by name"""
    input:
        rules.compare__transanno__lift.output,
