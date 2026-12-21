rule compare__similarity__table:
    """Put the numbers into one table that say how well the mock reference fits to the genome, its fragments and the reads"""
    input:
        rules.compare__minimap2.input,
        [
            BWA / reference / f"{sample_id}.flagstat.txt"
            for reference in ("clusters", "mock")
            for sample_id in SAMPLES
        ],
    output:
        SIMILARITY / "similarity.tsv",
    log:
        SIMILARITY / "similarity.log",
    benchmark:
        SIMILARITY / "benchmark/similarity.tsv"
    container:
        docker["python"]
    params:
        script_folder=SCRIPT_FOLDER,
        comparisons=MINIMAP2,
        alignments=BWA,
        samples=" ".join(SAMPLES),
    threads: esc("cpus", "compare__similarity__table")
    resources:
        runtime=esc("runtime", "compare__similarity__table"),
        mem_mb=esc("mem_mb", "compare__similarity__table"),
        cpus_per_task=esc("cpus", "compare__similarity__table"),
        slurm_partition=esc("partition", "compare__similarity__table"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'compare__similarity__table')['nvme']}",
        attempt=esc("attempt", "compare__similarity__table"),
    shell:
        """
        exec > {log} 2>&1
        debug "samples={params.samples}"
        python3 {params.script_folder}/mock_similarity.py --comparisons {params.comparisons} --alignments {params.alignments} \
            --samples {params.samples} --output {output}
        """


rule compare__similarity:
    """The table on how well the mock reference fits"""
    input:
        rules.compare__similarity__table.output,
