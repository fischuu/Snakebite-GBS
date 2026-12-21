include: "__functions__.smk"
include: "cutadapt.smk"
include: "trimmomatic.smk"
include: "merge.smk"
include: "fastqc.smk"
include: "multiqc.smk"
include: "fastx.smk"


rule preprocess:
    """Remove recognition sites, adapters and poor bases, and join the libraries of each sample"""
    input:
        rules.preprocess__merge.input,
        rules.preprocess__fastqc.input,
        rules.preprocess__multiqc.input,
        PIPELINE_REPORT / "preprocess.pdf",
