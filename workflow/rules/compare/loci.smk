rule compare__loci__run:
    """Find the places of the genome that the clusters cover, and look at the bases next to them, where the enzyme sites should be"""
    input:
        bam=MINIMAP2 / "{query}_vs_genome.bam",
        genome=GENOME_FASTA,
        fai=f"{GENOME_FASTA}.fai",
    output:
        coverage=LOCI / "{query}.coverage.bed",
        merged=LOCI / "{query}.loci.bed",
        left_bed=LOCI / "{query}.left.bed",
        right_bed=LOCI / "{query}.right.bed",
        left=LOCI / "{query}.left.fa",
        right=LOCI / "{query}.right.fa",
        both=LOCI / "{query}.both.fa",
        left_counts=LOCI / "{query}.left.counts.txt",
        right_counts=LOCI / "{query}.right.counts.txt",
        both_counts=LOCI / "{query}.both.counts.txt",
    log:
        LOCI / "{query}.log",
    benchmark:
        LOCI / "benchmark/{query}.tsv"
    container:
        docker["gbs"]
    threads: esc("cpus", "compare__loci__run")
    resources:
        runtime=esc("runtime", "compare__loci__run"),
        mem_mb=esc("mem_mb", "compare__loci__run"),
        cpus_per_task=esc("cpus", "compare__loci__run"),
        slurm_partition=esc("partition", "compare__loci__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'compare__loci__run')['nvme']}",
        attempt=esc("attempt", "compare__loci__run"),
    shell:
        """
        exec 2> {log}
        debug "query={wildcards.query}"
        bedtools genomecov -ibam {input.bam} -bg > {output.coverage}
        bedtools merge -i {output.coverage} > {output.merged}
        awk '{{print $1 "\\t" (($2 - 6)<0?0:($2 - 6)) "\\t" ($2==0?6:$2)}}' {output.merged} > {output.left_bed}
        awk '{{print $1 "\\t" $3 "\\t" $3 + 6}}' {output.merged} > {output.right_bed}
        bedtools getfasta -fi {input.genome} -bed {output.left_bed} > {output.left}
        bedtools getfasta -fi {input.genome} -bed {output.right_bed} > {output.right}
        sed '/^>/d' {output.left} | awk '{{ print toupper($0) }}' | sort | uniq -c > {output.left_counts}
        sed '/^>/d' {output.right} | awk '{{ print toupper($0) }}' | sort | uniq -c > {output.right_counts}
        paste -d '+' {output.left} {output.right} > {output.both}
        sed '/^>/d' {output.both} | awk '{{ print toupper($0) }}' | sort | uniq -c > {output.both_counts}
        """


rule compare__loci:
    """The places of the clusters in the genome, for the draft and the mock reference"""
    input:
        [LOCI / f"{query}.both.counts.txt" for query in ("clusters", "mock")],
