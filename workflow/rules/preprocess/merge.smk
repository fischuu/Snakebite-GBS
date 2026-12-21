rule preprocess__merge__run:
    """Join the trimmed reads of all libraries of a sample"""
    input:
        lambda wildcards: libraries_of_sample(TRIMMOMATIC, wildcards),
    output:
        TRIMMED / "{sample_id}_{end}.fq.gz",
    log:
        TRIMMED / "{sample_id}_{end}.log",
    benchmark:
        TRIMMED / "benchmark/{sample_id}_{end}.tsv"
    container:
        docker["python"]
    threads: esc("cpus", "preprocess__merge__run")
    resources:
        runtime=esc("runtime", "preprocess__merge__run"),
        mem_mb=esc("mem_mb", "preprocess__merge__run"),
        cpus_per_task=esc("cpus", "preprocess__merge__run"),
        slurm_partition=esc("partition", "preprocess__merge__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'preprocess__merge__run')['nvme']}",
        attempt=esc("attempt", "preprocess__merge__run"),
    shell:
        """
        exec 2> {log}
        debug "sample={wildcards.sample_id} end={wildcards.end} files={input}"
        cat {input} > {output}
        """


rule preprocess__merge:
    """The trimmed reads of all samples, which everything else starts from"""
    input:
        [TRIMMED / f"{sample_id}_{end}.fq.gz" for sample_id in SAMPLES for end in ENDS],
