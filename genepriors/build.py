"""Assemble the gene table, the column dictionary and the manifest."""
import hashlib
import json
import platform
import time
from importlib import resources
from pathlib import Path

import pandas as pd

from . import __version__
from .backbone import load_hgnc, symbol_to_hgnc
from .sources import load_clinvar, load_constraint, load_dosage


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def build(hgnc, constraint=None, clinvar=None, dosage=None):
    """Returns (table, dictionary, manifest). Every source is optional; the backbone is the HGNC complete set."""
    h = load_hgnc(hgnc)
    table = h[["hgnc_id", "ensembl_gene_id", "entrez_id", "symbol"]].copy()
    stats, inputs = {}, {"hgnc": hgnc, "constraint": constraint, "clinvar": clinvar, "dosage": dosage}
    for name, path, fn in (("constraint", constraint, lambda p: load_constraint(p, h)), ("clinvar", clinvar, lambda p: load_clinvar(p, h)),
                           ("dosage", dosage, lambda p: load_dosage(p, symbol_to_hgnc(h)))):
        if path:
            part, st = fn(path)
            table = table.merge(part, on="hgnc_id", how="left", validate="one_to_one")
            stats[name] = st
    for c in table.columns:
        if c.endswith("_n"):
            table[c] = table[c].astype("Int64")  # counts stay integers; a gene without a ClinVar record stays missing
    assert table.hgnc_id.is_unique
    with resources.files("genepriors").joinpath("columns.tsv").open() as f:
        master = pd.read_csv(f, sep="\t")
    dictionary = master[master.column.isin(table.columns)].copy()
    dictionary["non_missing_genes"] = [int(table[c].notna().sum()) for c in dictionary.column]
    manifest = {"genepriors_version": __version__, "built": time.strftime("%Y-%m-%dT%H:%M:%S"), "python": platform.python_version(), "pandas": pd.__version__, "genes": int(len(table)),
                "inputs": {k: {"file": Path(v).name, "sha256": _sha256(v), "bytes": Path(v).stat().st_size} for k, v in inputs.items() if v}, "source_stats": stats}
    return table, dictionary, manifest


def write(out, table, dictionary, manifest):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "gene_priors.tsv.gz", sep="\t", index=False)
    dictionary.to_csv(out / "COLUMNS.tsv", sep="\t", index=False)
    (out / "MANIFEST.json").write_text(json.dumps(manifest, indent=1))
    return out
