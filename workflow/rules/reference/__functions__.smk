def genome_file(wildcards):
    """The genome of features.yaml. Only called if a target needs it, so that a project without a genome gets a clear message"""
    if not GENOME:
        stop("This target needs a reference genome. Set genome in config/features.yaml")
    return GENOME
