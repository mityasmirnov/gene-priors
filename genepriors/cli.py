import argparse
import sys

from .build import build, write


def main(argv=None):
    p = argparse.ArgumentParser(prog="genepriors", description="Build the gene-prior table from public sources.")
    sub = p.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="join the sources you downloaded on HGNC ids")
    b.add_argument("--hgnc", required=True, help="HGNC complete set (tsv)")
    b.add_argument("--constraint", help="gnomAD v4 flagship Supplementary Dataset 3 (tsv)")
    b.add_argument("--clinvar", help="ClinVar GRCh38 VCF (plain or .gz)")
    b.add_argument("--dosage", help="Collins 2022 dosage sensitivity scores (tsv or tsv.gz)")
    b.add_argument("--out", required=True, help="output folder (gene_priors.tsv.gz, COLUMNS.tsv, MANIFEST.json)")
    a = p.parse_args(argv)
    table, dictionary, manifest = build(a.hgnc, a.constraint, a.clinvar, a.dosage)
    write(a.out, table, dictionary, manifest)
    print(f"{len(table)} genes, {len(dictionary)} columns with a dictionary entry -> {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
