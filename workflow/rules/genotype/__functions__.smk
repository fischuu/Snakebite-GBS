def existing_file(path):
    """The path of the existing mock reference or its variants, which are only there if features.yaml has both"""
    if not path:
        stop(
            "The module genotype needs mock_reference and existing_variants in config/features.yaml"
        )
    return path
