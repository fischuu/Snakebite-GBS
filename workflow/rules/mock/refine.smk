rule mock__refine__run:
    """Keep the clusters of the draft that have enough reads in enough samples"""
    input:
        clusters=DRAFT_CLUSTERS,
        coverage=coverage_of_clusters,
    output:
        fasta=MOCK_FASTA,
        table=MOCK_REFINE / "clusters.tsv",
    log:
        MOCK_REFINE / "refine.log",
    benchmark:
        MOCK_REFINE / "benchmark/refine.tsv"
    container:
        docker["python"]
    params:
        script_folder=SCRIPT_FOLDER,
        min_reads=params["mock"]["refine"]["min_reads"],
        min_samples=params["mock"]["refine"]["min_samples"],
    threads: esc("cpus", "mock__refine__run")
    resources:
        runtime=esc("runtime", "mock__refine__run"),
        mem_mb=esc("mem_mb", "mock__refine__run"),
        cpus_per_task=esc("cpus", "mock__refine__run"),
        slurm_partition=esc("partition", "mock__refine__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'mock__refine__run')['nvme']}",
        attempt=esc("attempt", "mock__refine__run"),
    shell:
        """
        exec > {log} 2>&1
        debug "min_reads={params.min_reads} min_samples={params.min_samples}"
        python3 {params.script_folder}/refine_mock.py --clusters {input.clusters} --coverage {input.coverage} \
            --min-reads {params.min_reads} --min-samples {params.min_samples} --output {output.fasta} --table {output.table}
        """


rule mock__refine:
    """The mock reference with its index, and the coverage of every cluster of the draft"""
    input:
        rules.mock__refine__run.output,
        f"{MOCK_FASTA}.fai",
