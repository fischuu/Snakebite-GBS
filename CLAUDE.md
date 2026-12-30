# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Snakebite-GBS calls the genotypes of GBS and ddRAD libraries, with or without a reference genome. It builds a mock reference from the reads,
following GBS-SNP-CROP, and compares it with the genome if there is one. It is a Snakemake pipeline on the shared Snakebite
architecture, and runs on HPC (SLURM) with every tool in a container (`config/.docker.yml`). Up to version 0.23 it had a layout of its own.

**The pipeline follows the Snakebite standard** for layout, syntax and philosophy. Its written rules are in
`../Snakebite-standard/skill/references/`. When something isn't described there, look at how the other pipelines do it. These parts are
shared by all of them: `workflow/rules/helpers/`, `workflow/rules/report/__functions__.smk`, `workflow/scripts/result_checksums.py`,
`workflow/scripts/R/render_report.R`, `report_helpers.R`, and the lower half of `workflow/Snakefile`. Don't fix a mistake in them only
here: `sync.py` in `Snakebite-standard` carries a fix to all pipelines.

## Part of Snakepit

This repository is one part of Snakepit: the Snakebite pipelines, Snakekeeper, Snakenest and the website snakep.it. A change here can need
changes in the others. The guidelines for all parts are in the repository `Snakebite-standard`, which belongs next to this one:

| In `../Snakebite-standard/` | Is |
|---|---|
| `CHANGE_MAP.md` | What else changes when something changes. Read it before you change something that others could notice |
| `skill/references/` | The written rules of the pipelines: layout, rules, configuration, checks |
| `python3 check.py --fast` | Looks whether all parts still fit together. Run it after such a change |
| `python3 sync.py` | Carries the code that all pipelines share. Don't copy it by hand |

If it isn't there, clone it next to this repository. If you have no access to it, say in the description of your change which shared files you touched.

## Running the pipeline

```bash
bash run_Snakebite-GBS.sh <module_or_rule> [snakemake args...]

# dry run (always do this first when editing rules)
bash run_Snakebite-GBS.sh <module_or_rule> -np
```

Modules, in the order of the pipeline: `reads` → `reference` → `preprocess` → `mock` → `align` → `call` → `compare` → `genotype`. A single tool runs as `<module>__<tool>`.

## Conventions

- `workflow/rules/folders.smk` has every output path. A rule never spells out `results/...` itself.
- Rule names are `<module>__<tool>__<action>`. `<module>__<tool>` only collects the outputs of its tool, and `<module>` those
  of its tools and the report.
- Every rule takes threads and resources from `esc("...", "<its own name>")`, and has a line in `config/escalation.yaml`.
  No `retries:` on a rule: the loop at the end of the Snakefile sets them, one attempt per resource set.
- Logs are next to the results, benchmarks in `benchmark/` there. `debug "..."` lines show the settings of a rule with
  `PIPELINE_DEBUG=1`.
- Don't name a Python variable `report` in a Snakemake file, as Snakemake takes it for its keyword.
- The version is the first entry of `CHANGELOG`. Every change adds an entry there, newest first.
- `demo/` is the demo of the pipeline: a fixed public dataset that goes through all of it. `demo/files.tsv` has the files with their
  addresses and checksums, `demo/samples.tsv` the sample sheet, `demo/settings.tsv` the settings that differ from `config/`, and
  `demo/README.md` what the data are and how to cite them. `workflow/scripts/setup_demo.py` makes a project from it on a login node. It
  is no rule, as compute nodes may have no network. The script and `tests/functions/test_demo.py` are shared by all pipelines. If a setting or a column
  of the sample sheet gets another name, change the demo too: the test sets up a project with it.
- `docs/pipeline.yaml` says what the pipeline and each module are for, and http://snakep.it is made from it. Change it when a module is
  added, a result moves or the tests get further. Its text is public.

## Design decisions

- **0.24 changed the form and not the analysis.** Commands, parameters and versions of the tools are those of 0.23.2. Mistakes in the method
  that were found are listed under "Known problems" in `docs/10-Troubleshooting.md`. Correct one only as a step of its own with its own entry in the
  CHANGELOG, as results change, and take it off that list. Comments in the code point to the list too.
- **`{reference}` is what reads are mapped to**, and `REFERENCE_FASTA` in `folders.smk` has the file for each value. `draft` is the mock reference
  before its refinement as one long sequence, and `clusters` the same as single clusters. Both are needed: the variants of the draft are called
  in the first one, as they always were, and the refinement needs the reads of each cluster. `ALIGN_TO` and `CALL_IN` in the Snakefile say what
  is used.
- **The order of the samples is the one of the sample sheet, everywhere.** The matrix of GBS-SNP-CROP has no names for its columns, so another
  order in one rule would give each sample the genotypes of another one.
- **GBS-SNP-CROP works in its current folder** and has fixed names for its files, so its rules make a temporary folder, link their
  input there, and move the results out. `mock__gbs_snp_crop__cluster` has to start in an empty folder: the script appends to the clusters that are there.
- **The scripts in `workflow/scripts/gbs_snp_crop/` aren't ours.** They are changed from the original, and stay as they are, apart from corrections
  with an entry in the CHANGELOG.
- **`PERL_HASH_SEED`** is fixed in `call__gbs_snp_crop__filter`. If two alleles have equally many reads, the script takes the first one of a Perl
  hash, and Perl mixes its hashes anew in each run.
- **A checkpoint for the parts of the matrix**, as their number depends on the candidates.
- **The list of samples is `ancient()` for the clustering**, so a new sample with `NO` in `use_for_mock` doesn't start the most expensive step again.
- **Optional files** are paths in `config/features.yaml`. Without `genome`, the modules `reference` and `compare` aren't part of `all`, and without
  `mock_reference` and `existing_variants`, neither is `genotype`. If one is asked for by name anyway, a message says which setting is missing.
- **Snakemake records a failed job as finished**, so the next start can overlook what changed before it failed. The
  profiles set `max-checksum-file-size: 0`, as in all pipelines, which solves this for a changed input file only. See "A job
  has failed, and the next start doesn't run it again" in `docs/10-Troubleshooting.md`.

## Reports

`workflow/rules/report/<module>.smk` renders `workflow/scripts/R/<module>.Rmd` with the functions of `report_helpers.R`. They use
`pdflatex` and may not need the network. If a rule's output changes, change the parser in its report too.

## Tests

**Every function has a test.** After changing or adding one, run `python3 tests/functions/run.py --prove` (needs pandas) and
`Rscript tests/functions/run.R --prove`, and see `tests/functions/README.md` for how to write a test.
The other tests are in `tests/README.md`. After a change in `mock`, `call`, `compare` or `genotype`, run the simulated project and
`tests/real_tools/check_results.py`, as a dry run doesn't show if the numbers are right.
