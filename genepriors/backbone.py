"""Gene backbone from the HGNC complete set: one row per approved gene, ids first (HGNC, Ensembl, Entrez), symbols only as a labelled fallback."""
import pandas as pd


def load_hgnc(path):
    """Approved genes of the HGNC complete set with integer hgnc_id, version-free ensembl_gene_id and entrez_id (empty string when absent)."""
    want = {"hgnc_id", "symbol", "status", "prev_symbol", "entrez_id", "ensembl_gene_id"}
    h = pd.read_csv(path, sep="\t", dtype=str, usecols=lambda c: c in want).fillna("")
    missing = want - set(h.columns)
    if missing:
        raise ValueError(f"HGNC table lacks columns {sorted(missing)}")
    h = h[h.status == "Approved"].copy()
    h["hgnc_id"] = pd.to_numeric(h.hgnc_id.str.extract(r"(\d+)")[0]).astype("int64")
    h["entrez_id"] = h.entrez_id.str.replace(r"\.0$", "", regex=True)
    h["ensembl_gene_id"] = h.ensembl_gene_id.str.replace(r"\..*$", "", regex=True)
    return h.drop_duplicates("hgnc_id").reset_index(drop=True)[["hgnc_id", "ensembl_gene_id", "entrez_id", "symbol", "prev_symbol"]]


def symbol_to_hgnc(h):
    """Upper-case symbol -> hgnc_id: approved symbols first; a previous symbol counts only when it points to exactly one gene and is not an approved symbol itself."""
    out = dict(zip(h.symbol.str.upper(), h.hgnc_id))
    prev = {}
    for hid, ps in zip(h.hgnc_id, h.prev_symbol):
        for p in str(ps).replace('"', "").split("|"):
            p = p.strip().upper()
            if p:
                prev.setdefault(p, set()).add(hid)
    for p, ids in prev.items():
        if p not in out and len(ids) == 1:
            out[p] = next(iter(ids))
    return out
