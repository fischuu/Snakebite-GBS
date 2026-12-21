rule preprocess__fastx__mask:
    """Replace the bases of low quality in the raw reads of a sample by N"""
    input:
        lambda wildcards: libraries_of_sample(READS, wildcards),
    output:
        FASTX / "{sample_id}_{end}.fq.gz",
    log:
        FASTX / "{sample_id}_{end}.log",
    benchmark:
        FASTX / "benchmark/{sample_id}_{end}.tsv"
    container:
        docker["gbs"]
    params:
        min_quality=params["preprocess"]["fastx"]["min_quality"],
    threads: esc("cpus", "preprocess__fastx__mask")
    resources:
        runtime=esc("runtime", "preprocess__fastx__mask"),
        mem_mb=esc("mem_mb", "preprocess__fastx__mask"),
        cpus_per_task=esc("cpus", "preprocess__fastx__mask"),
        slurm_partition=esc("partition", "preprocess__fastx__mask"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'preprocess__fastx__mask')['nvme']}",
        attempt=esc("attempt", "preprocess__fastx__mask"),
    shell:
        """
        exec > {log} 2>&1
        debug "sample={wildcards.sample_id} end={wildcards.end} min_quality={params.min_quality}"
        zcat {input} | fastq_masker -q {params.min_quality} -r N -z -o {output}
        """


rule preprocess__fastx:
    """The raw reads of all samples with masked bases. No other step uses them, so they are only made if this is asked for by name"""
    input:
        [FASTX / f"{sample_id}_{end}.fq.gz" for sample_id in SAMPLES for end in ENDS],
