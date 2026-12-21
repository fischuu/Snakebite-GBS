#!/usr/bin/env bash
# Make a project for run.sh: simulated reads (tests/data/make_data.py) and the settings that fit them.
# Usage: make_project.sh <new folder> [single] [noref]. Set PYTHON if python3 has no PyYAML
#   single  the same library with single-end reads
#   noref   without a genome, and without the mock reference and the variants of an earlier project
set -euo pipefail
pipeline="$(cd "$(dirname "$0")/../.." && pwd -P)"
python="${PYTHON:-python3}"
folder="$1"; shift
"$python" "$pipeline/tests/data/make_data.py" "$folder"
project=$(cd "$folder" && pwd -P)

for file in "$pipeline"/config/* "$pipeline/config/.docker.yml"; do
    case "$file" in */samples.tsv | */README.md) ;; *) cp -r "$file" "$project/config/" ;; esac
done
"$python" - "$project" "$@" <<'PYTHON'
import pathlib, sys, yaml

config, options = pathlib.Path(sys.argv[1]) / "config", sys.argv[2:]
if set(options) - {"single", "noref"}:
    sys.exit("Usage: make_project.sh <new folder> [single] [noref]")


def change(name, edit):
    path = config / name
    values = yaml.safe_load(path.read_text())
    edit(values)
    path.write_text("---\n" + yaml.safe_dump(values, sort_keys=False))


def main_settings(values):
    # As small as this computer, with the second set a bit larger so that a retry is a difference
    for name, resources in values["resource_sets"].items():
        resources["cpus"] = {"small": 1, "part": 1}.get(name, 4)
        resources["mem_mb"] = {"small": 2000, "part": 3000}.get(name, 7000)


def features(values):
    if "noref" not in options:
        values.update(genome="resources/genome.fa.gz", mock_reference="resources/old_mock_reference.fa", existing_variants="resources/old_variants.vcf")


def parameters(values):
    values["call"]["vcf"]["other_formats"] = "R,Tassel,Plink,HetFreq"
    # So that the candidates are in several parts
    values["call"]["gbs_snp_crop"]["lines_per_part"] = 1000


change("config.yaml", main_settings)
change("features.yaml", features)
change("params.yaml", parameters)
if "single" in options:
    sheet = config / "samples.tsv"
    rows = [line.split("\t") for line in sheet.read_text().splitlines()]
    column = rows[0].index("reverse_filename")
    for row in rows[1:]:
        row[column] = ""
    sheet.write_text("\n".join("\t".join(row) for row in rows) + "\n")
PYTHON
echo "The project is ready in $project"
