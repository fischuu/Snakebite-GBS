#!/usr/bin/env python3
"""Put the numbers into one table that say how well the mock reference fits to the genome, to its predicted fragments and to the reads.

    python3 mock_similarity.py --comparisons results/compare/minimap2 --alignments results/align/bwa --samples a b c --output similarity.tsv

--comparisons has the results of the rule compare__minimap2__stats, --alignments the flagstat files of the samples. The rows have the
names that they have always had: mtrs is the draft on the genome, fmtrs the mock reference on the genome, mfi and msi the draft on
all and on the selected fragments, ffi and fsi the mock reference on these.

Only the Python standard library is used.
"""
import argparse
from pathlib import Path


def read_stats(text):
    """The summary numbers of samtools stats, by their names"""
    rows = (line.split("\t") for line in text.splitlines() if line.startswith("SN\t"))
    return {row[1].rstrip(":"): float(row[2]) for row in rows}


def secondary_alignments(text):
    """The secondary alignments, from the counted flags

    This takes the third and the fourth line, as the pipeline has always done. These are only the secondary alignments if there
    are no supplementary ones, as 2048 and 2064 are sorted before 256 and 272. See "Known problems" in docs/10-Troubleshooting.md.
    """
    counts = [int(line.split()[0]) for line in text.splitlines() if line.strip()]
    return counts[2] + counts[3] if len(counts) > 3 else None


def mapping_percent(text):
    """The percentage in the line "mapped" of samtools flagstat, or None if nothing was there to map"""
    for line in text.splitlines():
        if " mapped (" in line:
            value = line.split("(")[1].split("%")[0]
            return float(value) if value[:1].isdigit() else None
    return None


def rates(text):
    """The share of mapped and of secondary alignments among all, from samtools flagstat

    The lines are found by their text, as newer versions of samtools have more of them than version 1.9.
    """
    def number(label):
        return next((int(line.split()[0]) for line in text.splitlines() if label in line), 0)

    total, secondary, mapped = number(" in total "), number(" secondary"), number(" mapped (")
    return (mapped / total, secondary / total) if total else (None, None)


def mean(values):
    """The mean, or None if a value is missing"""
    values = list(values)
    return None if not values or None in values else sum(values) / len(values)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--comparisons", required=True, type=Path)
    parser.add_argument("--alignments", required=True, type=Path)
    parser.add_argument("--samples", required=True, nargs="+")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    table = []
    for prefix, query in (("mtrs", "clusters"), ("fmtrs", "mock")):
        files = {end: (args.comparisons / f"{query}_vs_genome.{end}.txt").read_text() for end in ("stats", "flags", "flagstat")}
        stats = read_stats(files["stats"])
        table += [
            (f"{prefix}.reads_mapped", stats.get("reads mapped")),
            (f"{prefix}.secondary_alignments", secondary_alignments(files["flags"])),
            (f"{prefix}.reads_unmapped", stats.get("reads unmapped")),
            (f"{prefix}.based_mapped", stats.get("bases mapped")),
            (f"{prefix}.bases_mapped_cigar", stats.get("bases mapped (cigar)")),
            (f"{prefix}.mismatches", stats.get("mismatches")),
            (f"{prefix}.mapping_rate", mapping_percent(files["flagstat"])),
        ]
    for prefix, reference in (("sampleMock", "clusters"), ("sampleFinalMock", "mock")):
        of_samples = [rates((args.alignments / reference / f"{sample}.flagstat.txt").read_text()) for sample in args.samples]
        table += [
            (f"{prefix}.alignment_rate", mean(mapped for mapped, _ in of_samples)),
            (f"{prefix}.secondary_rate", mean(secondary for _, secondary in of_samples)),
        ]
    for name, query, target in (("mfi", "clusters", "digest"), ("msi", "clusters", "digest_selected"),
                                ("ffi", "mock", "digest"), ("fsi", "mock", "digest_selected")):
        text = (args.comparisons / f"{query}_vs_{target}.flagstat.txt").read_text()
        table.append((f"{name}.mapping_rate", mapping_percent(text)))

    with open(args.output, "w") as output:
        output.write("variable\tvalue\n")
        for name, value in table:
            output.write(f"{name}\t{'NA' if value is None else format(value, '.15g')}\n")
    print(f"{len(table)} numbers in {args.output}")


if __name__ == "__main__":
    main()
