"""Loaders for the public sources of v0.1. Each returns (table keyed by hgnc_id, stats). Missing stays missing (NaN): a gene without a value has no information, it is never filled with 0."""
import gzip

import numpy as np
import pandas as pd

CONSTRAINT_COLUMNS = {"LOEUF": "con_loeuf_v4", "LOEUF_MIS": "con_loeuf_mis", "Discovery_Potential": "con_dispo"}
PLP = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
BLB = {"Benign", "Likely_benign", "Benign/Likely_benign"}
LOF = {"SO:0001587", "SO:0001589", "SO:0001575", "SO:0001574", "SO:0002012"}  # nonsense, frameshift, splice donor, splice acceptor, start lost
MIS = {"SO:0001583"}  # missense


def _open(path):
    return gzip.open(str(path), "rt") if str(path).endswith(".gz") else open(path)


def load_constraint(path, hgnc):
    """gnomAD v4 flagship Supplementary Dataset 3 (tab-separated): LOEUF, LOEUF_MIS and Discovery_Potential, joined on the Ensembl gene id."""
    d = pd.read_csv(path, sep="\t", dtype=str, na_values=["NA", ""])
    need = ["ensg", *CONSTRAINT_COLUMNS]
    if [c for c in need if c not in d.columns]:
        raise ValueError(f"constraint table lacks columns {[c for c in need if c not in d.columns]}")
    d["ensembl_gene_id"] = d.ensg.str.replace(r"\..*$", "", regex=True)
    for c in CONSTRAINT_COLUMNS:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d.drop_duplicates("ensembl_gene_id")
    key = hgnc[hgnc.ensembl_gene_id != ""][["hgnc_id", "ensembl_gene_id"]].drop_duplicates("ensembl_gene_id")
    m = key.merge(d[["ensembl_gene_id", *CONSTRAINT_COLUMNS]], on="ensembl_gene_id")
    return m.drop(columns="ensembl_gene_id").rename(columns=CONSTRAINT_COLUMNS), {"rows": int(len(d)), "joined_to_hgnc": int(len(m))}


def consequence_class(mc):
    """Molecular consequence (ClinVar MC field) -> 'lof' | 'missense' | 'other'; a variant with a LoF consequence in any transcript counts as LoF."""
    so = {x.split("|")[0] for x in mc.split(",") if x and x != "."}
    return "lof" if so & LOF else "missense" if so & MIS else "other"


def clinvar_counts(rows):
    """rows: (GENEINFO, CLNSIG, MC) per variant. Counts of pathogenic / likely pathogenic variants by consequence class and benign / likely benign missense variants, per Entrez gene id."""
    c = {}
    for gi, sig, mc in rows:
        grp = "plp" if sig in PLP else "blb" if sig in BLB else None
        if grp is None or gi == ".":
            continue
        k = consequence_class(mc)
        if grp == "blb" and k != "missense":
            continue
        for g in gi.split("|"):
            d = c.setdefault(g.split(":")[-1], {})
            d[(grp, k)] = d.get((grp, k), 0) + 1
    cols = ["clinvar_plp_missense_n", "clinvar_plp_lof_n", "clinvar_plp_other_n", "clinvar_blb_missense_n"]
    df = pd.DataFrame({e: {f"clinvar_{a}_{b}_n": n for (a, b), n in d.items()} for e, d in c.items()}).T if c else pd.DataFrame(columns=cols)
    for col in cols:
        if col not in df:
            df[col] = 0
    df = df[cols].fillna(0).astype(int)
    plp = df.clinvar_plp_missense_n + df.clinvar_plp_lof_n + df.clinvar_plp_other_n
    mis = df.clinvar_plp_missense_n + df.clinvar_blb_missense_n
    df["clinvar_plp_missense_frac"] = (df.clinvar_plp_missense_n / plp.where(plp > 0)).where(plp >= 3)  # needs >= 3 P / LP variants
    df["clinvar_missense_plp_vs_blb"] = (df.clinvar_plp_missense_n / mis.where(mis > 0)).where(mis >= 3)  # needs >= 3 classified missense variants
    df.index.name = "entrez_id"
    return df.reset_index()


def load_clinvar(path, hgnc):
    """ClinVar GRCh38 VCF (plain or .gz): GENEINFO, CLNSIG and MC fields, joined on the Entrez gene id."""
    def rows():
        with _open(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 8:
                    continue
                info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
                yield info.get("GENEINFO", "."), info.get("CLNSIG", "."), info.get("MC", ".")
    cv = clinvar_counts(rows())
    key = hgnc[hgnc.entrez_id != ""][["hgnc_id", "entrez_id"]].drop_duplicates("entrez_id")
    m = key.merge(cv, on="entrez_id").drop(columns="entrez_id")
    return m, {"genes_with_counts": int(len(cv)), "joined_to_hgnc": int(len(m))}


def load_dosage(path, symmap):
    """Collins et al. 2022 dosage sensitivity scores (tab-separated: gene, pHaplo, pTriplo; the header may start with '#'). Joined on the approved symbol or a unique previous symbol."""
    d = pd.read_csv(path, sep="\t", dtype=str)
    d.columns = [c.lstrip("#") for c in d.columns]
    if [c for c in ("gene", "pHaplo", "pTriplo") if c not in d.columns]:
        raise ValueError("dosage table needs the columns gene, pHaplo, pTriplo")
    d["hgnc_id"] = d.gene.str.upper().map(symmap)
    unmapped = int(d.hgnc_id.isna().sum())
    d = d.dropna(subset=["hgnc_id"]).copy()
    d["hgnc_id"] = d.hgnc_id.astype("int64")
    dup = int(d.duplicated("hgnc_id").sum())
    d = d.drop_duplicates("hgnc_id")
    out = d.assign(dos_phaplo=pd.to_numeric(d.pHaplo, errors="coerce"), dos_ptriplo=pd.to_numeric(d.pTriplo, errors="coerce"))[["hgnc_id", "dos_phaplo", "dos_ptriplo"]]
    return out, {"rows": int(len(d) + unmapped + dup), "unmapped_symbols": unmapped, "duplicate_after_mapping": dup, "joined_to_hgnc": int(len(out))}
