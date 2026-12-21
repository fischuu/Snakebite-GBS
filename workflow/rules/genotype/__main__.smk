include: "__functions__.smk"
include: "reference.smk"
include: "bcftools.smk"


rule genotype:
    """Genotype the samples at the variants of an earlier project, in its mock reference"""
    input:
        rules.genotype__reference.input,
        [BWA / "existing" / f"{sample_id}.bam" for sample_id in SAMPLES],
        rules.genotype__bcftools.input,
        PIPELINE_REPORT / "genotype.pdf",
