#!/usr/bin/env python3
"""Keep the clusters of the draft mock reference that have enough reads in enough samples.

    python3 refine_mock.py --clusters clusters.fa --coverage a.coverage.tsv b.coverage.tsv --min-reads 25 --min-samples 3 \
        --output mock_reference.fa --table clusters.tsv

A cluster stays if more than --min-reads reads of all samples together map to it, and at least --min-samples samples have a read on it.
The coverage files are from samtools idxstats: name, length, mapped reads, unmapped reads.

Only the Python standard library is used.
"""
import argparse
import sys


def read_coverage(lines):
    """The number of mapped reads of each cluster. The line * is for reads without a place, so it isn't one"""
    rows = (line.rstrip("\n").split("\t") for line in lines if line.strip())
    return {row[0]: int(row[2]) for row in rows if row[0] != "*"}


def summarise(coverages):
    """For each cluster: the reads of all samples together, and the number of samples with a read"""
    totals = {}
    for coverage in coverages:
        for name, reads in coverage.items():
            total, samples = totals.get(name, (0, 0))
            totals[name] = (total + reads, samples + (reads > 0))
    return totals


def stays(reads, samples, min_reads, min_samples):
    """If a cluster has enough reads. More than min_reads and not exactly as many, as it has always been"""
    return reads > min_reads and samples >= min_samples


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--clusters", required=True)
    parser.add_argument("--coverage", required=True, nargs="+")
    parser.add_argument("--min-reads", required=True, type=float)
    parser.add_argument("--min-samples", required=True, type=float)
    parser.add_argument("--output", required=True)
    parser.add_argument("--table", required=True, help="length, reads and samples of every cluster, and if it stays")
    args = parser.parse_args()

    def coverages():
        for path in args.coverage:
            with open(path) as lines:
                yield read_coverage(lines)

    totals = summarise(coverages())
    seen = kept = 0
    with open(args.clusters) as clusters, open(args.output, "w") as output, open(args.table, "w") as table:
        table.write("cluster\tlength\treads\tsamples\tkept\n")
        # GBS-SNP-CROP writes each cluster as one line for its name and one for its sequence
        for header in clusters:
            name, sequence = header[1:].strip(), next(clusters).strip()
            reads, samples = totals.get(name, (0, 0))
            keep = stays(reads, samples, args.min_reads, args.min_samples)
            seen, kept = seen + 1, kept + keep
            if keep:
                output.write(f">{name}\n{sequence}\n")
            table.write(f"{name}\t{len(sequence)}\t{reads}\t{samples}\t{'yes' if keep else 'no'}\n")
    print(f"{kept} of {seen} clusters have more than {args.min_reads:g} reads in {args.min_samples:g} samples or more")
    if not kept:
        sys.exit("ERROR: no cluster is left for the mock reference. Lower min_reads and min_samples of mock: refine in config/params.yaml")


if __name__ == "__main__":
    main()
