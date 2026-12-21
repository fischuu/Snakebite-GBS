"""The functions of this pipeline's own rules, and of its Snakefile"""
import contextlib
import io
import tempfile
import types
import unittest
from pathlib import Path

import pandas as pd
import yaml
from pipeline import rules, wildcards

SAMPLE_LIBRARY = [["trout", "L2"], ["trout", "L1"], ["char", "L1"]]
PARAMS = {
    "call": {"gbs_snp_crop": {"min_depth_homozygote": 3, "min_depth_homozygote_one_alt": 10, "min_depth_heterozygote": 4, "min_alt_strength": 0.8,
                              "min_allele_ratio": 0.25, "min_call_rate": 0.75, "min_mean_depth": 5, "max_mean_depth": 200}}}
COLUMNS = ["sample_id", "library_id", "forward_filename", "reverse_filename", "use_for_mock"]


def stop(message):
    raise ValueError(message)


def sheet(*rows):
    return pd.DataFrame([list(row) for row in rows], columns=COLUMNS)


PAIRED = sheet(("trout", "L2", "t2_1", "t2_2", "YES"), ("trout", "L1", "t1_1", "t1_2", "YES"), ("char", "L1", "c_1", "c_2", "NO"))


class Settings(unittest.TestCase):
    """A project's params.yaml is older than the pipeline's as soon as the pipeline is updated"""
    def setUp(self):
        self.f = rules("Snakefile", pd=pd, yaml=yaml)
        self.default = {"assemble": {"drep": {"comp": 50, "con": 10}, "megahit": {"kmin": 21}}, "hmmer": {"domt": {"fe": 54.4}}, "new": 1}

    def test_missing_settings_come_from_the_pipeline(self):
        own = {"assemble": {"drep": {"con": 5}}, "hmmer": {"domt": {"fe": 60}}}
        merged, taken, unknown = self.f.with_defaults(own, self.default)
        self.assertEqual(merged, {"assemble": {"drep": {"con": 5, "comp": 50}, "megahit": {"kmin": 21}}, "hmmer": {"domt": {"fe": 60}}, "new": 1})
        self.assertEqual(taken, ["assemble: drep: comp", "assemble: megahit", "new"])
        self.assertEqual(unknown, [])

    def test_the_own_settings_keep_their_order(self):
        """The settings of a tool are a parameter of its rule, and Snakemake runs a rule again if a parameter changes"""
        merged, _, _ = self.f.with_defaults({"assemble": {"megahit": {"kmin": 27}, "drep": {"con": 5, "comp": 60}}}, self.default)
        self.assertEqual(list(merged["assemble"]), ["megahit", "drep"])
        self.assertEqual(list(merged["assemble"]["drep"]), ["con", "comp"])

    def test_settings_that_the_pipeline_does_not_know(self):
        own = {"assemble": {"drep": {"comp": 50, "con": 10, "contamination": 5}, "megahit": {"kmin": 21}}, "hmmer": {"domt": {"fe": 1, "mine": 2}}, "new": 1}
        merged, taken, unknown = self.f.with_defaults(own, self.default, open_=["hmmer: domt"])
        self.assertEqual((taken, unknown), ([], ["assemble: drep: contamination"]))
        self.assertEqual(merged, own)
        self.assertEqual(self.f.with_defaults(own, self.default)[2], ["assemble: drep: contamination", "hmmer: domt: mine"])

    def test_an_empty_file(self):
        self.assertEqual(self.f.with_defaults(None, {"a": 1}), ({"a": 1}, ["a"], []))

    def test_reading_the_files_and_saying_what_was_taken(self):
        with tempfile.TemporaryDirectory() as folder:
            (Path(folder) / "workflow").mkdir()
            (Path(folder) / "config").mkdir()
            (Path(folder) / "config/params.yaml").write_text("drep:\n  comp: 50  # percent\n  con: 10\n")
            (Path(folder) / "own.yaml").write_text("drep:\n  comp: 70\n  cnt: 5\n")
            self.assertEqual(self.f.read_yaml(Path(folder) / "own.yaml"), {"drep": {"comp": 70, "cnt": 5}})
            for remote, lines in [(False, 2), (True, 0)]:
                self.f.workflow = types.SimpleNamespace(basedir=str(Path(folder) / "workflow"), remote_exec=remote)
                out = io.StringIO()
                with contextlib.redirect_stdout(out):
                    settings = self.f.read_settings(str(Path(folder) / "own.yaml"), "params.yaml")
                self.assertEqual(settings, {"drep": {"comp": 70, "cnt": 5, "con": 10}})
                self.assertEqual(len(out.getvalue().splitlines()), lines)
                if lines:
                    self.assertRegex(out.getvalue(), r"\[INFO\] .*own.yaml doesn't have these settings.*: drep: con\n")
                    self.assertRegex(out.getvalue(), r"\[WARN\] .*doesn't know.*: drep: cnt\n")


class SampleSheet(unittest.TestCase):
    def setUp(self):
        self.f = rules("Snakefile", pd=pd, yaml=yaml)

    def wrong(self, message, *rows):
        with self.assertRaisesRegex(ValueError, message):
            self.f.check_sheet(sheet(*rows), "samples.tsv")

    def test_correct_sheets(self):
        self.f.check_sheet(PAIRED, "samples.tsv")
        self.f.validate_samples(PAIRED, "samples.tsv")
        single = sheet(("trout", "L1", "t", None, "YES"), ("char", "L1", "c", None, "NO"))
        self.f.check_sheet(single, "samples.tsv")
        self.f.validate_samples(single, "samples.tsv")

    def test_sheets_that_lack_something(self):
        with self.assertRaisesRegex(ValueError, "lacks the column.*use_for_mock.*separated by tabs"):
            self.f.check_sheet(PAIRED.drop(columns="use_for_mock"), "samples.tsv")
        self.wrong("has no samples")
        self.wrong("needs a forward_filename", ("a", "L1", None, None, "YES"))
        self.wrong("no sample has YES", ("a", "L1", "a", "b", "NO"))

    def test_sheets_with_something_wrong(self):
        self.wrong("rows with and without a reverse_filename", ("a", "L1", "a", "b", "YES"), ("c", "L1", "c", None, "YES"))
        self.wrong("YES or NO, and not yes", ("a", "L1", "a", "b", "yes"), ("c", "L1", "c", "d", "YES"))

    def test_names_that_can_not_be_used(self):
        for name in ("my trout", "a.1", "a/1", "_a"):
            for row, column in (((name, "L1"), "sample_id"), (("a", name), "library_id")):
                with self.assertRaisesRegex(ValueError, f"(?s)Names in {column} with other characters.*'{name}'"):
                    self.f.validate_samples(sheet((*row, "a", "b", "YES")), "samples.tsv")
        with self.assertRaisesRegex(ValueError, "(?s)Rows without sample_id or library_id.*a"):
            self.f.validate_samples(sheet(("a", None, "a", "b", "YES")), "samples.tsv")

    def test_the_same_reads_twice(self):
        for rows, message in (((("a", "L1", "a", "b", "YES"), ("a", "L1", "c", "d", "YES")), r"(?s)Duplicate \(sample_id, library_id\).*a"),
                              ((("a", "L1", "a", "b", "YES"), ("b", "L1", "c", "./a", "YES")), "same forward/reverse file")):
            with self.assertRaisesRegex(ValueError, message):
                self.f.validate_samples(sheet(*rows), "samples.tsv")

    def test_lists_with_commas(self):
        self.assertEqual(self.f.listed(" a, b,,c "), ["a", "b", "c"])
        self.assertEqual(self.f.listed(None), [])

    def test_stop(self):
        with self.assertRaisesRegex(ValueError, "change this"):
            self.f.stop("change this")

    def test_enzymes(self):
        self.assertEqual(rules("Snakefile", config={"enzyme_1": " gaattc "}).enzyme_site("enzyme_1"), "GAATTC")
        for wrong in ("EcoRI", "", None):
            with self.assertRaisesRegex(ValueError, "enzyme_1"):
                rules("Snakefile", config={"enzyme_1": wrong}).enzyme_site("enzyme_1")


class Reads(unittest.TestCase):
    def test_files_of_a_library(self):
        library = wildcards(sample_id="trout", library_id="L1")
        f = rules("reads/__functions__.smk", samples=PAIRED, ENDS=[1, 2])
        self.assertEqual(f.raw_reads(library), ["t1_1", "t1_2"])
        self.assertEqual(f._reads_sample_row(library)["library_id"], "L1")
        self.assertEqual(rules("reads/__functions__.smk", samples=PAIRED, ENDS=[1]).raw_reads(library), ["t1_1"])
        with self.assertRaisesRegex(ValueError, "found 0"):
            f.raw_reads(wildcards(sample_id="char", library_id="L2"))

    def test_all_libraries_of_a_sample_in_the_order_of_the_sheet(self):
        f = rules("reads/__functions__.smk", SAMPLE_LIBRARY=SAMPLE_LIBRARY)
        self.assertEqual(f.libraries_of_sample(Path("reads"), wildcards(sample_id="trout", end="2")), [Path("reads/trout.L2_2.fq.gz"), Path("reads/trout.L1_2.fq.gz")])


class Adapters(unittest.TestCase):
    def settings(self, setting):
        return rules("preprocess/__functions__.smk", listed=rules("Snakefile").listed, stop=stop).adapter_settings(setting)

    def test_sequences(self):
        self.assertEqual(self.settings("AGATC, ctgtN"), ("", r">Adapter1\nAGATC\n>Adapter2\nctgtN"))

    def test_a_file(self):
        with tempfile.NamedTemporaryFile(suffix=".fa") as file:
            self.assertEqual(self.settings(file.name), (file.name, ""))

    def test_neither(self):
        for setting, message in (("", "is empty"), ("nowhere.fa", "neither a sequence"), ("AGATC, nowhere.fa", "neither a sequence")):
            with self.assertRaisesRegex(ValueError, message):
                self.settings(setting)


class References(unittest.TestCase):
    FASTA = {"mock": Path("mock.fa"), "clusters": Path("clusters.fa"), "genome": Path("genome.fa")}

    def test_files_of_a_reference(self):
        f = rules("align/__functions__.smk", REFERENCE_FASTA=self.FASTA, BWA_INDEX=Path("index"))
        self.assertEqual(f.fasta_of_reference(wildcards(reference="genome")), Path("genome.fa"))
        # These are the five files that bwa index writes
        self.assertEqual({path.name for path in f.index_files("mock")}, {"mock.amb", "mock.ann", "mock.bwt", "mock.pac", "mock.sa"})

    def test_what_is_compared(self):
        self.assertEqual(rules("compare/__functions__.smk", REFERENCE_FASTA=self.FASTA).fasta_of_query(wildcards(query="clusters")), Path("clusters.fa"))

    def test_optional_files(self):
        self.assertEqual(rules("reference/__functions__.smk", GENOME="g.fa.gz").genome_file(None), "g.fa.gz")
        with self.assertRaisesRegex(ValueError, "Set genome in config/features.yaml"):
            rules("reference/__functions__.smk", GENOME="", stop=stop).genome_file(None)
        f = rules("genotype/__functions__.smk", stop=stop)
        self.assertEqual(f.existing_file("old.vcf"), "old.vcf")
        with self.assertRaisesRegex(ValueError, "existing_variants"):
            f.existing_file("")

    def test_coverage_of_the_draft(self):
        f = rules("mock/__functions__.smk", BWA=Path("bwa"), SAMPLES=["trout", "char"])
        self.assertEqual(f.coverage_of_clusters(None), [Path("bwa/clusters/trout.coverage.tsv"), Path("bwa/clusters/char.coverage.tsv")])


class Calling(unittest.TestCase):
    def test_the_samples_stay_in_the_order_of_the_sheet(self):
        # The columns of the matrix have no names, so another order would give each sample the genotypes of another one
        f = rules("call/__functions__.smk", GSC=Path("gsc"), SAMPLES=["trout", "char"])
        self.assertEqual(f.counts_of_samples("count"), [Path("gsc/{reference}/trout.count.txt"), Path("gsc/{reference}/char.count.txt")])

    def test_parts_of_the_matrix(self):
        with tempfile.TemporaryDirectory() as folder:
            checkpoints = wildcards(call__gbs_snp_crop__split=wildcards(get=lambda reference: wildcards(output=[f"{folder}/{reference}"])))
            # As Snakemake's function of this name does it, for this pattern only
            found = lambda pattern: wildcards(part=[p.name.split(".")[1] for p in Path(pattern).parent.iterdir()])
            (Path(folder) / "mock").mkdir()
            for part in ("10", "00", "01"):
                (Path(folder) / "mock" / f"positions.{part}").touch()
            f = rules("call/__functions__.smk", GSC=Path("gsc"), checkpoints=checkpoints, glob_wildcards=found)
            mock = types_of_wildcards(reference="mock")
            self.assertEqual(f.parts_of_matrix(mock), [Path(f"gsc/mock/matrix.{part}.tsv") for part in ("00", "01", "10")])

    def test_limits_of_the_filters(self):
        f = rules("call/__functions__.smk", params=PARAMS)
        options = f.filter_options(wildcards(variants="filtered")).split()
        self.assertEqual(dict(zip(options[::2], options[1::2])), {"-mnHoDepth0": "3", "-mnHoDepth1": "10", "-mnHetDepth": "4", "-altStrength": "0.8", "-mnAlleleRatio": "0.25",
                                                                  "-mnCall": "0.75", "-mnAvgDepth": "5", "-mxAvgDepth": "200"})
        options = f.filter_options(wildcards(variants="unfiltered")).split()
        # The genotypes are called as before, and no variant is refused
        self.assertEqual(dict(zip(options[::2], options[1::2])), {"-mnHoDepth0": "3", "-mnHoDepth1": "10", "-mnHetDepth": "4", "-altStrength": "0", "-mnAlleleRatio": "0",
                                                                  "-mnCall": "0", "-mnAvgDepth": "0", "-mxAvgDepth": "1000000"})


class types_of_wildcards(dict):
    """Snakemake's wildcards, which can be read as attributes and given on with **"""
    __getattr__ = dict.__getitem__


if __name__ == "__main__":
    unittest.main()
