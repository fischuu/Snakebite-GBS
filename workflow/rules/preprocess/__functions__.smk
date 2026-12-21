def adapter_settings(setting):
    """The adapters of params.yaml: the path of a FASTA file, or the text of one that is made from the sequences"""
    entries = listed(setting)
    if not entries:
        stop(
            "preprocess: trimmomatic: adapters in params.yaml is empty. It needs a sequence or a FASTA file"
        )
    if all(re.fullmatch("[ACGTNacgtn]+", entry) for entry in entries):
        return "", "\\n".join(
            f">Adapter{i}\\n{entry}" for i, entry in enumerate(entries, 1)
        )
    if len(entries) > 1 or not os.path.exists(entries[0]):
        stop(
            f'preprocess: trimmomatic: adapters in params.yaml is "{setting}", which is neither a sequence of A, C, G,'
            " T and N, nor a file that exists"
        )
    return entries[0], ""


ADAPTER_FILE, ADAPTER_TEXT = adapter_settings(
    params["preprocess"]["trimmomatic"]["adapters"]
)
