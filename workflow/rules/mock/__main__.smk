include: "__functions__.smk"
include: "gbs_snp_crop.smk"
include: "refine.smk"


rule mock:
    """Build the mock reference from the reads: cluster them, map all samples to the clusters, and keep the ones with enough reads"""
    input:
        rules.mock__gbs_snp_crop.input,
        rules.mock__refine.input,
        PIPELINE_REPORT / "mock.pdf",
