rule reads__merge__run:
    """Join the raw reads of all libraries of a sample, with their md5, as archives want them for a publication"""
    input:
        lambda wildcards: libraries_of_sample(READS, wildcards),
    output:
        reads=RAW_MERGED / "{sample_id}_{end}.fq.gz",
        md5=RAW_MERGED / "{sample_id}_{end}.fq.gz.md5",
        files=RAW_MERGED / "{sample_id}_{end}.files.txt",
    log:
        RAW_MERGED / "{sample_id}_{end}.log",
    benchmark:
        RAW_MERGED / "benchmark/{sample_id}_{end}.tsv"
    container:
        docker["python"]
    threads: esc("cpus", "reads__merge__run")
    resources:
        runtime=esc("runtime", "reads__merge__run"),
        mem_mb=esc("mem_mb", "reads__merge__run"),
        cpus_per_task=esc("cpus", "reads__merge__run"),
        slurm_partition=esc("partition", "reads__merge__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'reads__merge__run')['nvme']}",
        attempt=esc("attempt", "reads__merge__run"),
    shell:
        """
        exec 2> {log}
        debug "sample={wildcards.sample_id} end={wildcards.end} files={input}"
        cat {input} > {output.reads}
        readlink --canonicalize {input} > {output.files}
        # Only the name and not the path, so that md5sum --check works in any folder
        (cd "$(dirname {output.reads})" && md5sum "$(basename {output.reads})") > {output.md5}
        """


rule reads__merge:
    """The raw reads with one file for each sample. Nothing else needs them, so they are only made if this is asked for by name"""
    input:
        [
            RAW_MERGED / f"{sample_id}_{end}.fq.gz.md5"
            for sample_id in SAMPLES
            for end in ENDS
        ],
