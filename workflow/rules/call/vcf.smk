rule call__vcf__write:
    """Write the genotypes as a VCF file, and in the other formats of params.yaml"""
    input:
        genotypes=GSC / "{reference}" / "genotypes.{variants}.tsv",
        samples=SAMPLE_LIST,
    output:
        vcf=VCF / "{reference}.{variants}.vcf",
        others=[
            VCF / f"{{reference}}.{{variants}}.{FORMATS[name][1]}"
            for name in OTHER_FORMATS
        ],
    log:
        VCF / "{reference}.{variants}.log",
    benchmark:
        VCF / "benchmark/{reference}.{variants}.tsv"
    container:
        docker["gbs"]
    params:
        scripts=GSC_SCRIPTS,
        prefix=lambda w: VCF / f"{w.reference}.{w.variants}",
        formats=",".join(["V"] + [FORMATS[name][0] for name in OTHER_FORMATS]),
    threads: esc("cpus", "call__vcf__write")
    resources:
        runtime=esc("runtime", "call__vcf__write"),
        mem_mb=esc("mem_mb", "call__vcf__write"),
        cpus_per_task=esc("cpus", "call__vcf__write"),
        slurm_partition=esc("partition", "call__vcf__write"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'call__vcf__write')['nvme']}",
        attempt=esc("attempt", "call__vcf__write"),
    shell:
        """
        exec > {log} 2>&1
        debug "reference={wildcards.reference} variants={wildcards.variants} formats={params.formats}"
        perl {params.scripts}/GBS-SNP-CROP-8_1.pl -in {input.genotypes} -out {params.prefix} -b {input.samples} -formats {params.formats}
        """


rule call__vcf:
    """The variants in the mock reference, its draft and the genome, with and without the filters"""
    input:
        [
            VCF / f"{reference}.{variants}.vcf"
            for reference in CALL_IN
            for variants in ("filtered", "unfiltered")
        ],
