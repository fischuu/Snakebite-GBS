rule reference__digest__run:
    """Cut the genome with both enzymes, and select the fragments that the library should have"""
    input:
        GENOME_FASTA,
    output:
        all=REFERENCE_FASTA["digest"],
        selected=REFERENCE_FASTA["digest_selected"],
        table=DIGEST / "fragments.tsv",
    log:
        DIGEST / "digest.log",
    benchmark:
        DIGEST / "benchmark/digest.tsv"
    container:
        docker["python"]
    params:
        script_folder=SCRIPT_FOLDER,
        sites=f"{ENZYME_1} {ENZYME_2}",
        shortest=config["min_fragment_length"],
        longest=config["max_fragment_length"],
    threads: esc("cpus", "reference__digest__run")
    resources:
        runtime=esc("runtime", "reference__digest__run"),
        mem_mb=esc("mem_mb", "reference__digest__run"),
        cpus_per_task=esc("cpus", "reference__digest__run"),
        slurm_partition=esc("partition", "reference__digest__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'reference__digest__run')['nvme']}",
        attempt=esc("attempt", "reference__digest__run"),
    shell:
        """
        exec > {log} 2>&1
        debug "genome={input} sites={params.sites} lengths={params.shortest}-{params.longest}"
        python3 {params.script_folder}/digest_genome.py --genome {input} --sites {params.sites} \
            --min-length {params.shortest} --max-length {params.longest} \
            --output {output.all} --selected {output.selected} --table {output.table}
        """


rule reference__digest:
    """All fragments of the genome, and the ones of the size selection"""
    input:
        rules.reference__digest__run.output,
