include: "__functions__.smk"
include: "minimap2.smk"
include: "loci.smk"
include: "stringtie.smk"
include: "read_ends.smk"
include: "subread.smk"
include: "variants.smk"
include: "similarity.smk"
include: "transanno.smk"


rule compare:
    """Compare the mock reference with the genome and with the fragments that the enzymes should give"""
    input:
        rules.compare__minimap2.input,
        rules.compare__loci.input,
        rules.compare__stringtie.input,
        rules.compare__read_ends.input,
        rules.compare__subread.input,
        rules.compare__variants.input,
        rules.compare__similarity.input,
        PIPELINE_REPORT / "compare.pdf",
