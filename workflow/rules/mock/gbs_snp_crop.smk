rule mock__gbs_snp_crop__samples:
    """List the samples as GBS-SNP-CROP wants them: a barcode that nothing reads, the name, and if the mock reference uses it"""
    output:
        SAMPLE_LIST,
    log:
        MOCK_DRAFT / "samples.log",
    benchmark:
        MOCK_DRAFT / "benchmark/samples.tsv"
    container:
        docker["python"]
    params:
        rows=" ".join(
            f"{sample}:{'YES' if sample in MOCK_SAMPLES else 'NO'}"
            for sample in SAMPLES
        ),
    threads: esc("cpus", "mock__gbs_snp_crop__samples")
    resources:
        runtime=esc("runtime", "mock__gbs_snp_crop__samples"),
        mem_mb=esc("mem_mb", "mock__gbs_snp_crop__samples"),
        cpus_per_task=esc("cpus", "mock__gbs_snp_crop__samples"),
        slurm_partition=esc("partition", "mock__gbs_snp_crop__samples"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'mock__gbs_snp_crop__samples')['nvme']}",
        attempt=esc("attempt", "mock__gbs_snp_crop__samples"),
    shell:
        """
        exec 2> {log}
        debug "samples={params.rows}"
        for row in {params.rows}; do
            printf 'NNNNNN+NNNNNN\\t%s\\t%s\\n' "${{row%:*}}" "${{row##*:}}"
        done > {output}
        """


rule mock__gbs_snp_crop__cluster:
    """Merge the read pairs of the chosen samples (PEAR), cluster them (vsearch), and take each cluster as a piece of the mock reference"""
    input:
        reads=[
            TRIMMED / f"{sample_id}_{end}.fq.gz"
            for sample_id in MOCK_SAMPLES
            for end in ENDS
        ],
        # The list has all samples, and only the ones above count here. So a new sample with NO doesn't cluster everything again
        samples=ancient(SAMPLE_LIST),
    output:
        genome=DRAFT_GENOME,
        clusters=DRAFT_CLUSTERS,
        to_mask=MOCK_DRAFT / "positions_to_mask.txt",
        pear=MOCK_DRAFT / "pear.txt",
    log:
        MOCK_DRAFT / "cluster.log",
    benchmark:
        MOCK_DRAFT / "benchmark/cluster.tsv"
    container:
        docker["gbs"]
    params:
        scripts=GSC_SCRIPTS,
        folder=MOCK_DRAFT,
        mode="PE" if PAIRED else "SE",
        read_length=params["mock"]["gbs_snp_crop"]["read_length"],
        min_merged_length=params["mock"]["gbs_snp_crop"]["min_merged_length"],
        pvalue=params["mock"]["gbs_snp_crop"]["pvalue"],
        clustering=params["mock"]["gbs_snp_crop"]["clustering"],
        identity=params["mock"]["gbs_snp_crop"]["identity"],
        min_cluster_length=params["mock"]["gbs_snp_crop"]["min_cluster_length"],
    threads: esc("cpus", "mock__gbs_snp_crop__cluster")
    resources:
        runtime=esc("runtime", "mock__gbs_snp_crop__cluster"),
        mem_mb=esc("mem_mb", "mock__gbs_snp_crop__cluster"),
        cpus_per_task=esc("cpus", "mock__gbs_snp_crop__cluster"),
        slurm_partition=esc("partition", "mock__gbs_snp_crop__cluster"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'mock__gbs_snp_crop__cluster')['nvme']}",
        attempt=esc("attempt", "mock__gbs_snp_crop__cluster"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec > "$try_log" 2>&1
        debug "mode={params.mode} threads={threads} identity={params.identity} read_length={params.read_length}"
        project=$PWD
        job_tmp tmp "$project/{params.folder}/tmp.XXXXXX"

        # The script works in its current folder, and wants these names for the reads
        for file in {input.reads}; do
            name=$(basename "$file" .fq.gz)
            ln --symbolic "$project/$file" "$tmp/${{name%_*}}.R${{name##*_}}.fq.gz"
        done

        # It also doesn't look if PEAR and vsearch have failed, so these two write that down
        mkdir "$tmp/tools"
        for tool in pear vsearch; do
            printf '#!/bin/bash\\n%s "$@" || {{ echo "%s $*" >> "%s/failed"; exit 1; }}\\n' "$tool" "$tool" "$tmp" > "$tmp/tools/$tool"
            chmod +x "$tmp/tools/$tool"
        done

        cd "$tmp"
        perl {params.scripts}/GBS-SNP-CROP-4.pl -pr "$tmp/tools/pear" -vs "$tmp/tools/vsearch" -d {params.mode} \
            -b "$project/{input.samples}" -t {threads} -cl {params.clustering} -rl {params.read_length} \
            -pl {params.min_merged_length} -p {params.pvalue} -id {params.identity} -min {params.min_cluster_length} -MR GSC.MR
        cd "$project"

        if [ -e "$tmp/failed" ]; then
            echo "ERROR: these commands failed, see above:"
            cat "$tmp/failed"
            exit 1
        fi
        if [ ! -s "$tmp/GSC.MR.Clusters.fa" ]; then
            echo "ERROR: there is no cluster of at least {params.min_cluster_length} bp. Are there reads in the samples with YES in use_for_mock?"
            exit 1
        fi
        # Only read pairs have a log of PEAR
        if [ -e "$tmp/Pear.log" ]; then mv "$tmp/Pear.log" {output.pear}; else touch {output.pear}; fi
        mv "$tmp/PosToMask.txt" {output.to_mask}
        mv "$tmp/GSC.MR.Genome.fa" {output.genome}
        mv "$tmp/GSC.MR.Clusters.fa" {output.clusters}

        mv "$try_log" {log}
        """


rule mock__gbs_snp_crop:
    """The draft of the mock reference: its clusters, and all of them in one sequence"""
    input:
        rules.mock__gbs_snp_crop__cluster.output,
