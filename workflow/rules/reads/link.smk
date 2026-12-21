# Making links takes no time, so it runs where Snakemake runs and not as a job of the cluster. Links get no checksums
localrules:
    reads__link__run,


rule reads__link__run:
    """Symlink one library's raw reads under the name <sample_id>.<library_id>_1.fq.gz, and _2"""
    input:
        raw_reads,
    output:
        [READS / f"{{sample_id}}.{{library_id}}_{end}.fq.gz" for end in ENDS],
    log:
        READS / "{sample_id}.{library_id}.log",
    benchmark:
        READS / "benchmark/{sample_id}.{library_id}.tsv"
    container:
        docker["python"]
    threads: esc("cpus", "reads__link__run")
    resources:
        runtime=esc("runtime", "reads__link__run"),
        mem_mb=esc("mem_mb", "reads__link__run"),
        cpus_per_task=esc("cpus", "reads__link__run"),
        slurm_partition=esc("partition", "reads__link__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'reads__link__run')['nvme']}",
        attempt=esc("attempt", "reads__link__run"),
    shell:
        """
        exec > {log} 2>&1
        debug "sample={wildcards.sample_id} library={wildcards.library_id} reads={input}"
        outputs=({output})
        for file in {input:q}; do
            if [ "$(head -c 2 "$file" | od -An -tx1 | tr -d ' \\n')" != "1f8b" ]; then
                echo "ERROR: $file isn't gzipped, but all tools of the pipeline expect this. Compress it with gzip"
                exit 1
            fi
            ln --symbolic "$(readlink --canonicalize "$file")" "${{outputs[0]}}"
            outputs=("${{outputs[@]:1}}")
        done
        """


rule reads__link:
    """Symlink every sample/library's raw reads listed in samples.tsv"""
    input:
        [
            READS / f"{sample_id}.{library_id}_{end}.fq.gz"
            for sample_id, library_id in SAMPLE_LIBRARY
            for end in ENDS
        ],
