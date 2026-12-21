#!/usr/bin/env python3
"""Check that wrong settings stop the pipeline before the first job, with a message that says what to change.

Usage: check_messages.py <pipeline folder> [snakemake]

Each case is a dry run in a temporary project with the repository's configuration and one mistake. The first cases are
settings that are right, and have to pass. It needs Snakemake and PyYAML, but no containers and no data.
"""
import pathlib
import shutil
import subprocess
import sys
import tempfile

import yaml

HEADER = "sample_id\tlibrary_id\tforward_filename\treverse_filename\tuse_for_mock\n"
SHEET = HEADER + "".join(f"{name}\tL001\treads/{name}_1.fq.gz\treads/{name}_2.fq.gz\tYES\n" for name in ("trout", "char", "salmon"))
SINGLE = SHEET
for sample in ("trout", "char", "salmon"):
    SINGLE = SINGLE.replace(f"reads/{sample}_2.fq.gz", "")
EARLIER = {"mock_reference": "old.fa", "existing_variants": "old.vcf"}


def put(settings, path, value):
    *parents, last = path.split("/")
    for key in parents:
        settings = settings.setdefault(key, {}) if settings.get(key) is not None else settings.__setitem__(key, {}) or settings[key]
    settings[last] = value


# Name, changes (file: {path: value}, or the text of a file), target, and what the message has to contain (None if it passes)
CASES = [
    ("the defaults", {}, "all", None),
    ("a genome", {"features.yaml": {"genome": "genome.fa.gz"}}, "all", None),
    ("an earlier project", {"features.yaml": EARLIER}, "all", None),
    ("single-end reads", {"config/samples.tsv": SINGLE, "features.yaml": {"genome": "genome.fa.gz"}}, "all", None),
    ("two lanes of a sample", {"config/samples.tsv": SHEET + "trout\tL002\treads/x_1.fq.gz\treads/x_2.fq.gz\tYES\n"}, "all", None),
    ("a sample that isn't for the mock reference", {"config/samples.tsv": SHEET.replace("salmon_2.fq.gz\tYES", "salmon_2.fq.gz\tNO")}, "all", None),
    ("other formats and indels", {"params.yaml": {"call/vcf/other_formats": "R, Plink", "call/gbs_snp_crop/type": "indel"}}, "all", None),
    ("adapters as a file", {"params.yaml": {"preprocess/trimmomatic/adapters": "genome.fa.gz"}}, "all", None),
    ("an enzyme with the mark for its cut", {"config.yaml": {"enzyme_1": "G'AATTC"}}, "all", None),
    ("spaces instead of tabs", {"config/samples.tsv": SHEET.replace("\t", " ")}, "all", "separated by tabs"),
    ("a sheet of the time before 0.24", {"config/samples.tsv": SHEET.replace("use_for_mock", "useForMock")}, "all", "lacks the column(s) use_for_mock"),
    ("a space in a name", {"config/samples.tsv": SHEET.replace("trout\tL001", "my trout\tL001")}, "all", "Names in sample_id with other characters"),
    ("no library", {"config/samples.tsv": SHEET.replace("trout\tL001", "trout\t")}, "all", "Rows without sample_id or library_id"),
    ("a library twice", {"config/samples.tsv": SHEET + "trout\tL001\treads/x_1.fq.gz\treads/x_2.fq.gz\tYES\n"}, "all", "Duplicate (sample_id, library_id)"),
    ("a file twice", {"config/samples.tsv": SHEET + "trout\tL002\treads/char_1.fq.gz\treads/x_2.fq.gz\tYES\n"}, "all", "same forward/reverse file"),
    ("paired and single-end reads", {"config/samples.tsv": SHEET.replace("reads/char_2.fq.gz", "")}, "all", "run them as two projects"),
    ("nothing for the mock reference", {"config/samples.tsv": SHEET.replace("YES", "NO")}, "all", "no sample has YES"),
    ("a yes in small letters", {"config/samples.tsv": SHEET.replace("YES", "yes")}, "all", "use_for_mock has to be YES or NO, and not yes"),
    ("a dot in a name", {"config/samples.tsv": SHEET.replace("trout\t", "a.1\t")}, "all", "Names in sample_id with other characters"),
    ("a project from before a setting", {"config/params.yaml": "---\ncall:\n  gbs_snp_crop:\n    type: snp\n"}, "all", None),
    ("the name of an enzyme", {"config.yaml": {"enzyme_2": "SphI"}}, "all", 'enzyme_2 in config.yaml is "SphI"'),
    ("more samples asked for than there are", {"params.yaml": {"mock/refine/min_samples": 4}}, "all", "there are only 3 samples"),
    ("an unknown type of variants", {"params.yaml": {"call/gbs_snp_crop/type": "both"}}, "all", 'It has to be "snp" or "indel"'),
    ("an unknown format", {"params.yaml": {"call/vcf/other_formats": "BED"}}, "all", "It can have R, Tassel, Plink, HetFreq"),
    ("no file for the adapters", {"params.yaml": {"preprocess/trimmomatic/adapters": "nowhere.fa"}}, "all", "nor a file that exists"),
    ("no genome there", {"features.yaml": {"genome": "nowhere.fa"}}, "all", "genome in features.yaml: nowhere.fa doesn't exist"),
    ("an earlier project without its variants", {"features.yaml": {"mock_reference": "old.fa"}}, "all", "Set both, or none"),
    ("reference without a genome", {}, "reference", "Set genome in config/features.yaml"),
    ("compare without a genome", {}, "compare", "Set genome in config/features.yaml"),
    ("genotype without an earlier project", {}, "genotype", "needs mock_reference and existing_variants"),
]


def main():
    pipeline = pathlib.Path(sys.argv[1]).resolve()
    snakemake = sys.argv[2] if len(sys.argv) > 2 else "snakemake"
    failed = 0
    for name, changes, target, expected in CASES:
        with tempfile.TemporaryDirectory() as folder:
            project = pathlib.Path(folder)
            shutil.copytree(pipeline / "config", project / "config")
            (project / "reads").mkdir()
            for sample in ("trout", "char", "salmon", "x"):
                for read in "12":
                    (project / f"reads/{sample}_{read}.fq.gz").touch()
            for file in ("genome.fa.gz", "old.fa", "old.vcf"):
                (project / file).touch()
            (project / "config/samples.tsv").write_text(SHEET)
            for file, change in changes.items():
                if isinstance(change, str):
                    (project / file).write_text(change)
                    continue
                settings = yaml.safe_load((project / "config" / file).read_text())
                for path, value in change.items():
                    put(settings, path, value)
                (project / "config" / file).write_text(yaml.safe_dump(settings))
            run = subprocess.run(
                [snakemake, "-s", str(pipeline / "workflow/Snakefile"), "--configfile", "config/config.yaml", "--config",
                 f"pipeline_folder={pipeline}/", "--cores", "8", "-n", "--quiet", "rules", "--", target],
                cwd=project, capture_output=True, text=True)
            output = run.stdout + run.stderr
            good = run.returncode == 0 if expected is None else run.returncode != 0 and expected in output
            print(f"{'ok    ' if good else 'FAILED'} {name}")
            if not good:
                failed += 1
                print("       " + "\n       ".join(output.strip().splitlines()[-12:]))
    print("All messages are right" if not failed else f"{failed} cases failed")
    sys.exit(1 if failed else 0)


main()
