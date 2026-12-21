def coverage_of_clusters(wildcards):
    """How many reads of each sample map to each cluster of the draft"""
    return [BWA / "clusters" / f"{sample_id}.coverage.tsv" for sample_id in SAMPLES]


if int(params["mock"]["refine"]["min_samples"]) > len(SAMPLES):
    stop(
        f"mock: refine: min_samples in params.yaml is {params['mock']['refine']['min_samples']}, but there are only"
        f" {len(SAMPLES)} samples, so no cluster could stay in the mock reference. Lower it."
    )
