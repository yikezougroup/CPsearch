"""Build a packet from one peptide catalogue and versioned assay exports."""

import argparse
from itertools import chain

from ..data_preparation import read_export
from ..data_processing import process
from . import export


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("cyclicpepedia", "pubchem", "chembl"):
        parser.add_argument("--" + flag, nargs=2, metavar=("FILE", "VERSION"),
                            required=flag == "cyclicpepedia")
    parser.add_argument("--out", required=True, help="New output directory")
    args = parser.parse_args()
    sources = [read_export(pair[0], name, pair[1]) for name, pair in (
        ("CyclicPepedia", args.cyclicpepedia), ("PubChem", args.pubchem), ("ChEMBL", args.chembl)
    ) if pair]
    result = process(chain.from_iterable(sources))
    export(result, args.out)
    print(f"{result.counts['peptides']} peptides, {result.counts['observations']} observations, "
          f"{result.counts['excluded']} excluded rows")
    if not result.peptides:
        parser.error("No valid peptide records. Check issues.jsonl.")


if __name__ == "__main__":
    main()
