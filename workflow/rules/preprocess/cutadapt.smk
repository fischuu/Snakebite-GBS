rule preprocess__cutadapt__run:
    """Remove the recognition sites of the enzymes, and everything in front of them, from the reads of one library"""
    input:
        [READS / f"{LIBRARY}_{end}.fq.gz" for end in ENDS],
    output:
        temp([CUTADAPT / f"{LIBRARY}_{end}.fq.gz" for end in ENDS]),
    log:
        CUTADAPT / f"{LIBRARY}.log",
    benchmark:
        CUTADAPT / f"benchmark/{LIBRARY}.tsv"
    container:
        docker["cutadapt"]
    params:
        sites=f"-g {ENZYME_1} -G {ENZYME_2}" if PAIRED else f"-g {ENZYME_1}",
        files=lambda wildcards, output: " ".join(
            f"{option} {path}" for option, path in zip(("-o", "-p"), output)
        ),
        extra=params["preprocess"]["cutadapt"]["extra"],
    threads: esc("cpus", "preprocess__cutadapt__run")
    resources:
        runtime=esc("runtime", "preprocess__cutadapt__run"),
        mem_mb=esc("mem_mb", "preprocess__cutadapt__run"),
        cpus_per_task=esc("cpus", "preprocess__cutadapt__run"),
        slurm_partition=esc("partition", "preprocess__cutadapt__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'preprocess__cutadapt__run')['nvme']}",
        attempt=esc("attempt", "preprocess__cutadapt__run"),
    shell:
        """
        exec > {log} 2>&1
        debug "library={wildcards.sample_id}.{wildcards.library_id} threads={threads} sites={params.sites} extra={params.extra}"
        cutadapt --cores {threads} {params.sites} {params.extra} {params.files} {input}
        """


rule preprocess__cutadapt:
    """The reads of all libraries without the recognition sites. They are temporary, and only made if this is asked for by name"""
    input:
        [
            CUTADAPT / f"{sample_id}.{library_id}_{end}.fq.gz"
            for sample_id, library_id in SAMPLE_LIBRARY
            for end in ENDS
        ],
