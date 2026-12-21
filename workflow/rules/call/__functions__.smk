def counts_of_samples(ending):
    """The counted bases of all samples in one reference, in the order that the columns of the matrix and the VCF have"""
    return [GSC / "{reference}" / f"{sample_id}.{ending}.txt" for sample_id in SAMPLES]


def parts_of_matrix(wildcards):
    """The parts of the matrix, whose number is only known once the candidate positions are"""
    folder = checkpoints.call__gbs_snp_crop__split.get(**wildcards).output[0]
    parts = sorted(glob_wildcards(os.path.join(folder, r"positions.{part,\d+}")).part)
    return [GSC / wildcards.reference / f"matrix.{part}.tsv" for part in parts]


def filter_options(wildcards):
    """The limits of GBS-SNP-CROP-7.pl. The unfiltered variants keep the ones for the genotypes, and drop the ones for the variants"""
    settings = params["call"]["gbs_snp_crop"]
    options = {
        "mnHoDepth0": settings["min_depth_homozygote"],
        "mnHoDepth1": settings["min_depth_homozygote_one_alt"],
        "mnHetDepth": settings["min_depth_heterozygote"],
        "altStrength": settings["min_alt_strength"],
        "mnAlleleRatio": settings["min_allele_ratio"],
        "mnCall": settings["min_call_rate"],
        "mnAvgDepth": settings["min_mean_depth"],
        "mxAvgDepth": settings["max_mean_depth"],
    }
    if wildcards.variants == "unfiltered":
        options.update(
            altStrength=0, mnAlleleRatio=0, mnCall=0, mnAvgDepth=0, mxAvgDepth=1000000
        )
    return " ".join(f"-{option} {value}" for option, value in options.items())
