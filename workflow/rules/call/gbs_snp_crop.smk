rule call__gbs_snp_crop__count:
    """Count the four bases at every position of a sample, and list the positions where it has more than one"""
    input:
        PILEUP / "{reference}" / "{sample_id}.mpileup",
    output:
        counts=temp(GSC / "{reference}" / "{sample_id}.count.txt"),
        positions=temp(GSC / "{reference}" / "{sample_id}.ref.txt"),
    log:
        GSC / "{reference}" / "{sample_id}.count.log",
    benchmark:
        GSC / "{reference}" / "benchmark/{sample_id}.count.tsv"
    container:
        docker["gbs"]
    params:
        scripts=GSC_SCRIPTS,
        folder=lambda w: GSC / w.reference,
        type=CALL_TYPE,
    threads: esc("cpus", "call__gbs_snp_crop__count")
    resources:
        runtime=esc("runtime", "call__gbs_snp_crop__count"),
        mem_mb=esc("mem_mb", "call__gbs_snp_crop__count"),
        cpus_per_task=esc("cpus", "call__gbs_snp_crop__count"),
        slurm_partition=esc("partition", "call__gbs_snp_crop__count"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'call__gbs_snp_crop__count')['nvme']}",
        attempt=esc("attempt", "call__gbs_snp_crop__count"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec > "$try_log" 2>&1
        debug "sample={wildcards.sample_id} reference={wildcards.reference} type={params.type}"
        project=$PWD
        job_tmp tmp "$project/{params.folder}/tmp.XXXXXX"

        # The script reads and writes in its current folder
        ln --symbolic "$project/{input}" "$tmp/{wildcards.sample_id}.mpileup"
        cd "$tmp"
        perl {params.scripts}/GBS-SNP-CROP-6_1.pl -b {wildcards.sample_id}.mpileup -p {params.type}
        cd "$project"
        mv "$tmp/{wildcards.sample_id}.count.txt" {output.counts}
        mv "$tmp/{wildcards.sample_id}.ref.txt" {output.positions}

        mv "$try_log" {log}
        """


rule call__gbs_snp_crop__positions:
    """Join the positions of all samples to one list of candidates"""
    input:
        counts_of_samples("ref"),
    output:
        GSC / "{reference}" / "positions.txt",
    log:
        GSC / "{reference}" / "positions.log",
    benchmark:
        GSC / "{reference}" / "benchmark/positions.tsv"
    container:
        docker["python"]
    params:
        folder=lambda w: GSC / w.reference,
    threads: esc("cpus", "call__gbs_snp_crop__positions")
    resources:
        runtime=esc("runtime", "call__gbs_snp_crop__positions"),
        mem_mb=esc("mem_mb", "call__gbs_snp_crop__positions"),
        cpus_per_task=esc("cpus", "call__gbs_snp_crop__positions"),
        slurm_partition=esc("partition", "call__gbs_snp_crop__positions"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'call__gbs_snp_crop__positions')['nvme']}",
        attempt=esc("attempt", "call__gbs_snp_crop__positions"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec 2> "$try_log"
        debug "reference={wildcards.reference}"
        job_tmp tmp "{params.folder}/tmp.XXXXXX"
        export LC_ALL=C

        # These two commands are the ones of the old pipeline. They compare only the position and not the sequence, so they lose
        # some candidates where a reference has many sequences. See "Known problems" in docs/10-Troubleshooting.md
        sort -T "$tmp" -u -m -k2n {input} -o "$tmp/positions.txt"
        sort -T "$tmp" -k2n "$tmp/positions.txt" | uniq > {output}
        if [ ! -s {output} ]; then
            echo "WARNING: no sample has a position with more than one base, so there won't be any variants" >&2
        fi

        mv "$try_log" {log}
        """


checkpoint call__gbs_snp_crop__split:
    """Cut the list of candidates into parts that are worked on at the same time"""
    input:
        GSC / "{reference}" / "positions.txt",
    output:
        directory(GSC / "{reference}" / "parts"),
    log:
        GSC / "{reference}" / "split.log",
    benchmark:
        GSC / "{reference}" / "benchmark/split.tsv"
    container:
        docker["python"]
    params:
        lines=params["call"]["gbs_snp_crop"]["lines_per_part"],
    threads: esc("cpus", "call__gbs_snp_crop__split")
    resources:
        runtime=esc("runtime", "call__gbs_snp_crop__split"),
        mem_mb=esc("mem_mb", "call__gbs_snp_crop__split"),
        cpus_per_task=esc("cpus", "call__gbs_snp_crop__split"),
        slurm_partition=esc("partition", "call__gbs_snp_crop__split"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'call__gbs_snp_crop__split')['nvme']}",
        attempt=esc("attempt", "call__gbs_snp_crop__split"),
    shell:
        """
        exec 2> {log}
        debug "reference={wildcards.reference} lines={params.lines}"
        mkdir --parents {output}
        split --lines {params.lines} --numeric-suffixes {input} {output}/positions.
        """


rule call__gbs_snp_crop__matrix:
    """Put the counts of all samples at one part of the candidates side by side"""
    input:
        parts=GSC / "{reference}" / "parts",
        counts=counts_of_samples("count"),
    output:
        temp(GSC / "{reference}" / "matrix.{part}.tsv"),
    log:
        GSC / "{reference}" / "matrix.{part}.log",
    benchmark:
        GSC / "{reference}" / "benchmark/matrix.{part}.tsv"
    container:
        docker["gbs"]
    params:
        scripts=GSC_SCRIPTS,
        type=CALL_TYPE,
    threads: esc("cpus", "call__gbs_snp_crop__matrix")
    resources:
        runtime=esc("runtime", "call__gbs_snp_crop__matrix"),
        mem_mb=esc("mem_mb", "call__gbs_snp_crop__matrix"),
        cpus_per_task=esc("cpus", "call__gbs_snp_crop__matrix"),
        slurm_partition=esc("partition", "call__gbs_snp_crop__matrix"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'call__gbs_snp_crop__matrix')['nvme']}",
        attempt=esc("attempt", "call__gbs_snp_crop__matrix"),
    shell:
        """
        exec > {log} 2>&1
        debug "reference={wildcards.reference} part={wildcards.part} type={params.type}"
        perl {params.scripts}/GBS-SNP-CROP-6_2.pl -in {input.parts}/positions.{wildcards.part} \
            -count <(printf '%s\\n' {input.counts}) -out {output} -p {params.type}
        """


rule call__gbs_snp_crop__concat:
    """Join the parts of the matrix"""
    input:
        parts_of_matrix,
    output:
        GSC / "{reference}" / "matrix.tsv",
    log:
        GSC / "{reference}" / "concat.log",
    benchmark:
        GSC / "{reference}" / "benchmark/concat.tsv"
    container:
        docker["python"]
    threads: esc("cpus", "call__gbs_snp_crop__concat")
    resources:
        runtime=esc("runtime", "call__gbs_snp_crop__concat"),
        mem_mb=esc("mem_mb", "call__gbs_snp_crop__concat"),
        cpus_per_task=esc("cpus", "call__gbs_snp_crop__concat"),
        slurm_partition=esc("partition", "call__gbs_snp_crop__concat"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'call__gbs_snp_crop__concat')['nvme']}",
        attempt=esc("attempt", "call__gbs_snp_crop__concat"),
    shell:
        """
        exec 2> {log}
        debug "parts={input}"
        # There is no part if there is no candidate, and cat without a file would wait for ever
        cat /dev/null {input} > {output}
        """


rule call__gbs_snp_crop__filter:
    """Choose the variants, and call the genotype of each sample"""
    input:
        GSC / "{reference}" / "matrix.tsv",
    output:
        GSC / "{reference}" / "genotypes.{variants}.tsv",
    log:
        GSC / "{reference}" / "genotypes.{variants}.log",
    benchmark:
        GSC / "{reference}" / "benchmark/genotypes.{variants}.tsv"
    container:
        docker["gbs"]
    params:
        scripts=GSC_SCRIPTS,
        folder=lambda w: GSC / w.reference,
        type=CALL_TYPE,
        options=filter_options,
    threads: esc("cpus", "call__gbs_snp_crop__filter")
    resources:
        runtime=esc("runtime", "call__gbs_snp_crop__filter"),
        mem_mb=esc("mem_mb", "call__gbs_snp_crop__filter"),
        cpus_per_task=esc("cpus", "call__gbs_snp_crop__filter"),
        slurm_partition=esc("partition", "call__gbs_snp_crop__filter"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'call__gbs_snp_crop__filter')['nvme']}",
        attempt=esc("attempt", "call__gbs_snp_crop__filter"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec > "$try_log" 2>&1
        debug "reference={wildcards.reference} variants={wildcards.variants} options={params.options}"
        project=$PWD
        job_tmp tmp "$project/{params.folder}/tmp.XXXXXX"

        # If two alleles have the same number of reads, the script takes the one that Perl's hash has first, and Perl mixes its
        # hashes anew in each run. With a fixed seed, the same data always give the same genotypes
        export PERL_HASH_SEED=0 PERL_PERTURB_KEYS=0
        cd "$tmp"
        perl {params.scripts}/GBS-SNP-CROP-7.pl -in "$project/{input}" -out genotypes.txt -p {params.type} {params.options}
        cd "$project"
        mv "$tmp/variants/genotypes.txt" {output}
        if [ ! -s {output} ]; then
            echo "WARNING: no variant is left. With few samples or reads, lower the limits of call: gbs_snp_crop in config/params.yaml"
        fi

        mv "$try_log" {log}
        """


rule call__gbs_snp_crop:
    """The counts of all samples at the candidate positions, and the genotypes of the variants"""
    input:
        [GSC / reference / "matrix.tsv" for reference in CALL_IN],
        [
            GSC / reference / f"genotypes.{variants}.tsv"
            for reference in CALL_IN
            for variants in ("filtered", "unfiltered")
        ],
