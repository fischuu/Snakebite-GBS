rule call__flanks__extract:
    """Cut the surrounding of each variant out of the reference, such as for designing primers or finding it in another genome"""
    input:
        vcf=VCF / "{reference}.filtered.vcf",
        fasta=fasta_of_reference,
        fai=lambda wildcards: f"{fasta_of_reference(wildcards)}.fai",
    output:
        regions=FLANKS / "{reference}.regions.txt",
        fasta=FLANKS / "{reference}.fa",
    log:
        FLANKS / "{reference}.log",
    benchmark:
        FLANKS / "benchmark/{reference}.tsv"
    container:
        docker["gbs"]
    params:
        length=params["call"]["flanks"]["length"],
    threads: esc("cpus", "call__flanks__extract")
    resources:
        runtime=esc("runtime", "call__flanks__extract"),
        mem_mb=esc("mem_mb", "call__flanks__extract"),
        cpus_per_task=esc("cpus", "call__flanks__extract"),
        slurm_partition=esc("partition", "call__flanks__extract"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'call__flanks__extract')['nvme']}",
        attempt=esc("attempt", "call__flanks__extract"),
    shell:
        """
        exec 2> {log}
        debug "reference={wildcards.reference} length={params.length}"
        sed '/^#/ d' {input.vcf} | cut -f1,2 |
            awk -v s={params.length} -v OFS= '{{if ($2-s < 1) print $1,":", 1,"-",$2+s; else print $1,":", $2-s,"-",$2+s}}' > {output.regions}
        if [ -s {output.regions} ]; then
            samtools faidx {input.fasta} -n 300 -r {output.regions} > {output.fasta}
        else
            echo "WARNING: there are no variants, so the result is empty" >&2
            touch {output.fasta}
        fi
        """


rule call__flanks:
    """The surroundings of the variants in each reference"""
    input:
        [FLANKS / f"{reference}.fa" for reference in CALL_IN],
