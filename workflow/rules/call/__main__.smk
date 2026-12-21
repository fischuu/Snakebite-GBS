include: "__functions__.smk"
include: "samtools.smk"
include: "gbs_snp_crop.smk"
include: "vcf.smk"
include: "flanks.smk"


rule call:
    """Find the variants in the mock reference, its draft, and the genome if there is one, and call the genotypes"""
    input:
        rules.call__gbs_snp_crop.input,
        rules.call__vcf.input,
        rules.call__flanks.input,
        PIPELINE_REPORT / "call.pdf",
