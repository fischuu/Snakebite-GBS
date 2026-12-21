"""The Python scripts of this pipeline"""
import tempfile
import unittest
from pathlib import Path

from pipeline import call, script

ECORI, SPHI = "GAATTC", "GCATGC"


class Scripts(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)

    def file(self, name, text):
        path = self.folder / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path

    def rows(self, name):
        lines = [line.split("\t") for line in (self.folder / name).read_text().splitlines()]
        return [dict(zip(lines[0], line)) for line in lines[1:]]


class DigestGenome(Scripts):
    def run_it(self, genome, shortest=20, longest=30):
        return call("digest_genome.py", "--genome", self.file("genome.fa", genome), "--sites", ECORI, SPHI, "--min-length", shortest, "--max-length", longest,
                    "--output", self.folder / "all.fa", "--selected", self.folder / "selected.fa", "--table", self.folder / "table.tsv")

    def test_fasta_with_lines_of_any_length(self):
        s = script("digest_genome.py")
        self.assertEqual(list(s.read_fasta([">chr1 some text\n", "ACG\r\n", "T\n", ">chr2\n", "GG\n", ">empty\n"])), [("chr1", "ACGT"), ("chr2", "GG"), ("empty", "")])
        self.assertEqual(list(s.read_fasta([])), [])

    def test_both_pieces_keep_the_site(self):
        s = script("digest_genome.py")
        self.assertEqual(s.cut(f"AAA{ECORI}CCC", ECORI), [f"AAA{ECORI}", f"{ECORI}CCC"])
        self.assertEqual(s.cut("AAACCC", ECORI), ["AAACCC"])
        self.assertEqual(s.digest(f"AA{SPHI}CC{ECORI}TT", [ECORI, SPHI]), [f"AA{SPHI}", f"{SPHI}CC{ECORI}", f"{ECORI}TT"])

    def test_kinds(self):
        s = script("digest_genome.py")
        kinds = [s.kind_of(left + "AA" + right, [ECORI, SPHI]) for left in (ECORI, SPHI, "") for right in (ECORI, SPHI, "")]
        self.assertEqual(kinds, ["AA", "AB", "end", "BA", "BB", "end", "end", "end", "end"])

    def test_a_small_genome(self):
        # Fragments: 4+6 bp at the beginning, 6+10+6 from both enzymes, 6+30+6 is too long, 6+9+6 from one enzyme twice, and the end
        genome = "TTTT" + ECORI + "A" * 10 + SPHI + "C" * 30 + ECORI + "T" * 9 + ECORI + "TTT"
        code, out, _ = self.run_it(f">chr1\n{genome[:25]}\n{genome[25:]}\n")
        self.assertEqual(code, 0)
        self.assertEqual([(r["name"], r["sequence"], r["length"], r["kind"], r["selected"]) for r in self.rows("table.tsv")], [
            ("Location1", "chr1", "10", "end", "no"), ("Location2", "chr1", "22", "AB", "yes"), ("Location3", "chr1", "42", "BA", "no"),
            ("Location4", "chr1", "21", "AA", "no"), ("Location5", "chr1", "9", "end", "no")])
        self.assertEqual((self.folder / "selected.fa").read_text(), f">Location2\n{ECORI}AAAAAAAAAA{SPHI}\n")
        self.assertEqual((self.folder / "all.fa").read_text().count(">"), 5)
        self.assertIn("5 fragments of 1 sequences", out)

    def test_nothing_to_select_stops_it(self):
        code, _, err = self.run_it(">chr1\nACGTACGT\n")
        self.assertEqual(code, 1)
        self.assertIn("no fragment has the right size", err)
        self.assertIn("has no sequence", self.run_it("")[2])


class RefineMock(Scripts):
    def test_coverage(self):
        self.assertEqual(script("refine_mock.py").read_coverage(["c1\t100\t7\t1\n", "c2\t90\t0\t0\n", "*\t0\t0\t55\n", "\n"]), {"c1": 7, "c2": 0})

    def test_reads_and_samples(self):
        self.assertEqual(script("refine_mock.py").summarise([{"c1": 7, "c2": 0}, {"c1": 1, "c2": 5}]), {"c1": (8, 2), "c2": (5, 1)})

    def test_limits(self):
        s = script("refine_mock.py")
        self.assertEqual([s.stays(*numbers, 25, 3) for numbers in ((26, 3), (25, 3), (26, 2))], [True, False, False])

    def run_it(self, *coverages):
        files = [self.file(f"s{i}.tsv", text) for i, text in enumerate(coverages)]
        return call("refine_mock.py", "--clusters", self.file("clusters.fa", ">c1\nACGTAC\n>c2\nGGGG\n>c3\nTT\n"), "--coverage", *files, "--min-reads", 5, "--min-samples", 2,
                    "--output", self.folder / "mock.fa", "--table", self.folder / "table.tsv")

    def test_a_small_draft(self):
        code, _, _ = self.run_it("c1\t6\t4\t0\nc2\t4\t9\t0\nc3\t2\t3\t0\n", "c1\t6\t2\t0\nc2\t4\t0\t0\nc3\t2\t2\t0\n")
        self.assertEqual(code, 0)
        # c1 has 6 reads in two samples, c2 9 in one, and c3 exactly 5
        self.assertEqual([(r["cluster"], r["length"], r["reads"], r["samples"], r["kept"]) for r in self.rows("table.tsv")],
                         [("c1", "6", "6", "2", "yes"), ("c2", "4", "9", "1", "no"), ("c3", "2", "5", "2", "no")])
        self.assertEqual("".join((self.folder / "mock.fa").read_text().split()), ">c1ACGTAC")

    def test_no_cluster_left_stops_it(self):
        code, _, err = self.run_it("c1\t6\t0\t0\nc2\t4\t0\t0\nc3\t2\t0\t0\n", "c1\t6\t0\t0\nc2\t4\t0\t0\nc3\t2\t0\t0\n")
        self.assertEqual(code, 1)
        self.assertIn("ERROR", err)


# samtools 1.9, which is in the pipeline's image, and a newer one with three more lines
FLAGSTAT = """\
20 + 0 in total (QC-passed reads + QC-failed reads)
4 + 0 secondary
2 + 0 supplementary
0 + 0 duplicates
15 + 0 mapped (75.00% : N/A)
"""
NEW_FLAGSTAT = """\
20 + 0 in total (QC-passed reads + QC-failed reads)
14 + 0 primary
4 + 0 secondary
2 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
15 + 0 mapped (75.00% : N/A)
9 + 0 primary mapped (64.29% : N/A)
"""
STATS = "# comment\nSN\treads mapped:\t9\nSN\treads unmapped:\t5\nSN\tbases mapped:\t900\t# ignores clipping\nSN\tbases mapped (cigar):\t850\t# more accurate\nSN\tmismatches:\t12\nFFQ\t1\t2\n"


class MockSimilarity(Scripts):
    def setUp(self):
        super().setUp()
        self.s = script("mock_similarity.py")

    def test_flagstat_of_old_and_new_versions(self):
        for text in (FLAGSTAT, NEW_FLAGSTAT):
            self.assertEqual(self.s.mapping_percent(text), 75.0)
            self.assertEqual(self.s.rates(text), (0.75, 0.2))
        empty = "0 + 0 in total (QC-passed reads + QC-failed reads)\n0 + 0 mapped (N/A : N/A)\n"
        self.assertEqual((self.s.mapping_percent(empty), self.s.mapping_percent(""), self.s.rates(empty)), (None, None, (None, None)))

    def test_stats(self):
        self.assertEqual(self.s.read_stats(STATS), {"reads mapped": 9, "reads unmapped": 5, "bases mapped": 900, "bases mapped (cigar)": 850, "mismatches": 12})

    def test_mean(self):
        self.assertEqual((self.s.mean(iter([1, 2, 6])), self.s.mean([1, None]), self.s.mean([])), (3, None, None))

    def test_flags_without_supplementary_alignments(self):
        # 0 and 16 are the two strands, and 256 and 272 the same for secondary alignments
        self.assertEqual(self.s.secondary_alignments("  100 0\n   90 16\n    7 256\n    5 272\n"), 12)
        self.assertIsNone(self.s.secondary_alignments("  100 0\n"))

    @unittest.expectedFailure
    def test_flags_with_supplementary_alignments(self):
        """The third and the fourth line aren't the secondary alignments if there are others, as in the pipeline before 0.24"""
        self.assertEqual(self.s.secondary_alignments("  100 0\n   90 16\n    3 2048\n    2 2064\n    7 256\n    5 272\n"), 12)

    def test_the_table(self):
        for query in ("clusters", "mock"):
            for target in ("genome", "digest", "digest_selected"):
                self.file(f"compare/{query}_vs_{target}.flagstat.txt", FLAGSTAT)
            self.file(f"compare/{query}_vs_genome.stats.txt", STATS)
            self.file(f"compare/{query}_vs_genome.flags.txt", "  100 0\n   90 16\n    7 256\n    5 272\n")
            for sample, mapped in (("a", 15), ("b", 5)):
                self.file(f"bwa/{query}/{sample}.flagstat.txt", FLAGSTAT.replace("15 + 0", f"{mapped} + 0"))
        code, _, _ = call("mock_similarity.py", "--comparisons", self.folder / "compare", "--alignments", self.folder / "bwa", "--samples", "a", "b", "--output", self.folder / "o.tsv")
        self.assertEqual(code, 0)
        values = {row["variable"]: row["value"] for row in self.rows("o.tsv")}
        self.assertEqual(len(values), 22)
        expected = {"mtrs.reads_mapped": "9", "mtrs.secondary_alignments": "12", "fmtrs.bases_mapped_cigar": "850", "fmtrs.mapping_rate": "75",
                    "sampleMock.alignment_rate": "0.5", "sampleFinalMock.secondary_rate": "0.2", "fsi.mapping_rate": "75"}
        self.assertEqual({name: values[name] for name in expected}, expected)


if __name__ == "__main__":
    unittest.main()
