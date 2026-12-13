#!/usr/bin/env python3
"""
filter_peptides.py -- filter MS/MS peptides before running PEXMap.

Applies the following peptide filters:
  1. keeps unique peptides of at least 8 residues (shorter peptides cannot form an octamer);
  2. removes homopolymer repeat peptides, i.e. peptides in which every residue occurs in a stretch of
     5-9 identical consecutive residues (e.g. poly-A, poly-Q).

Input : one peptide per line (uppercase one-letter code); extra tab-separated columns are ignored.
Output: the filtered peptides, one per line, plus a short summary on screen.

Usage:
  python scripts/filter_peptides.py --input my_peptides.txt --output filtered_peptides.txt
"""
import argparse
import re


def is_homopolymer_repeat(pep):
    """True if every residue type in the peptide has a run of 5-9 identical consecutive residues."""
    for aa in set(pep):
        runs = re.findall("(?:%s)+" % re.escape(aa), pep)
        if not any(len(r) // 5 == 1 for r in runs):
            return False
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True, help="peptide file, one peptide per line")
    ap.add_argument("--output", required=True, help="filtered peptide file")
    ap.add_argument("--min_length", type=int, default=8, help="minimum peptide length (default 8)")
    ap.add_argument("--removed_output", help="optional file listing the removed homopolymer repeat peptides")
    args = ap.parse_args()

    peptides = set()
    n_lines = 0
    with open(args.input) as f:
        for line in f:
            pep = line.split("\t")[0].strip()
            if pep:
                n_lines += 1
                peptides.add(pep)

    long_enough = [p for p in peptides if len(p) >= args.min_length]
    kept, removed = [], []
    for p in long_enough:
        (removed if is_homopolymer_repeat(p) else kept).append(p)

    with open(args.output, "w") as out:
        for p in sorted(kept):
            out.write(p + "\n")
    if args.removed_output:
        with open(args.removed_output, "w") as out:
            for p in sorted(removed):
                out.write(p + "\n")

    print("Input peptides:", n_lines)
    print("Unique peptides:", len(peptides))
    print("Unique peptides with >= %d residues: %d" % (args.min_length, len(long_enough)))
    print("Homopolymer repeat peptides removed:", len(removed))
    print("Peptides written:", len(kept))


if __name__ == "__main__":
    main()
