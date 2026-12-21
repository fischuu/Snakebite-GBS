#!/usr/bin/env python3
"""Cut a genome with two restriction enzymes, as in the wet lab of a ddRAD library, and select the fragments by size.

    python3 digest_genome.py --genome genome.fa --sites GAATTC GCATGC --min-length 300 --max-length 550 \
        --output digest.fa --selected digest_selected.fa --table fragments.tsv

--output gets every fragment, as Location1, Location2 and so on in the order of the genome. --selected gets the ones that have the
site of one enzyme at one end and the site of the other at the other end, and a length within the limits. These are the ones
that a library should have. Both ends of a fragment keep the whole recognition site.

The rules for cutting are the ones of the R package SimRAD (Lepais and Weir, https://CRAN.R-project.org/package=SimRAD), which the
pipeline used before. Sites are only found in capital letters, as there: see "Known problems" in docs/10-Troubleshooting.md.

Only the Python standard library is used.
"""
import argparse
import sys
from collections import Counter

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def read_fasta(lines):
    """The sequences of a FASTA file, one after the other, as (name, sequence)"""
    name, parts = None, []
    for line in lines:
        line = line.rstrip("\r\n")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(parts)
            name, parts = (line[1:].split() or [""])[0], []
        elif name is not None:
            parts.append(line)
    if name is not None:
        yield name, "".join(parts)


def cut(sequence, site):
    """Cut a sequence at each place of a site. Both pieces keep the site, as the enzyme leaves a part of it on each side"""
    pieces = sequence.split(site)
    if len(pieces) > 1 and pieces[-1] == "":
        pieces.pop()  # As R's strsplit(), so a site at the very end of a sequence doesn't give a piece
    last = len(pieces) - 1
    return [(site if i > 0 else "") + piece + (site if i < last else "") for i, piece in enumerate(pieces)]


def digest(sequence, sites):
    """All fragments of a sequence, cut with the first enzyme and then with the second"""
    fragments = [sequence]
    for site in sites:
        fragments = [piece for fragment in fragments for piece in cut(fragment, site)]
    return fragments


def kind_of(fragment, sites):
    """Which enzyme cut the two ends: AB, BA, AA, BB, or "end" for a fragment at the end of a sequence"""
    starts = [letter for letter, site in zip("AB", sites) if fragment.startswith(site)]
    ends = [letter for letter, site in zip("AB", sites) if fragment.endswith(site)]
    return starts[0] + ends[0] if starts and ends else "end"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--sites", required=True, nargs=2)
    parser.add_argument("--min-length", required=True, type=int)
    parser.add_argument("--max-length", required=True, type=int)
    parser.add_argument("--output", required=True)
    parser.add_argument("--selected", required=True)
    parser.add_argument("--table", required=True, help="length, kind and choice of every fragment")
    args = parser.parse_args()

    kinds, number, sequences = Counter(), 0, 0
    # The selected fragments come in the order of SimRAD: first all that start with the first enzyme, then the others
    selected = {"AB": [], "BA": []}
    with open(args.genome) as genome, open(args.output, "w") as output, open(args.table, "w") as table:
        table.write("name\tsequence\tlength\tkind\tselected\n")
        for name, sequence in read_fasta(genome):
            sequences += 1
            for fragment in digest(sequence, args.sites):
                number += 1
                kind = kind_of(fragment, args.sites)
                kinds[kind] += 1
                chosen = kind in selected and args.min_length <= len(fragment) <= args.max_length
                if chosen:
                    selected[kind].append(f">Location{number}\n{fragment}\n")
                output.write(f">Location{number}\n{fragment}\n")
                table.write(f"Location{number}\t{name}\t{len(fragment)}\t{kind}\t{'yes' if chosen else 'no'}\n")
    if not sequences:
        sys.exit(f"ERROR: {args.genome} has no sequence")
    chosen = selected["AB"] + selected["BA"]
    with open(args.selected, "w") as output:
        output.writelines(chosen)

    print(f"{number} fragments of {sequences} sequences")
    for kind, text in (("AB", "between the first and the second enzyme"), ("BA", "between the second and the first enzyme"),
                       ("AA", "with the first enzyme at both ends"), ("BB", "with the second enzyme at both ends"), ("end", "at an end of a sequence")):
        print(f"  {kinds[kind]} {text}")
    print(f"{len(chosen)} fragments with both enzymes and {args.min_length} to {args.max_length} bp")
    if not chosen:
        sys.exit("ERROR: no fragment has the right size, so the reads can't be compared with the prediction. Are the enzymes "
                 "and the fragment lengths in config/config.yaml right? A genome in small letters has no sites either")


if __name__ == "__main__":
    main()
