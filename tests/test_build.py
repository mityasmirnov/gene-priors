import math
from pathlib import Path

import pandas as pd
import pytest

from genepriors.build import build, write
from genepriors.sources import clinvar_counts, consequence_class

TOY = Path(__file__).resolve().parents[1] / "examples" / "toy"


@pytest.fixture(scope="module")
def built():
    return build(TOY / "hgnc_toy.tsv", TOY / "flagship_supp3_toy.tsv", TOY / "clinvar_toy.vcf", TOY / "collins_toy.tsv")


def row(t, sym):
    return t[t.symbol == sym].iloc[0]


def test_backbone_is_approved_genes_only_and_unique(built):
    t, _, _ = built
    assert sorted(t.symbol) == ["GENEA", "GENEB", "GENEC", "GENED", "GENEF"] and t.hgnc_id.is_unique


def test_constraint_joins_on_versionless_ensembl_id_and_ignores_other_columns(built):
    t, _, _ = built
    assert row(t, "GENEA").con_loeuf_v4 == 0.2 and row(t, "GENEC").con_dispo == 0.3
    assert math.isnan(row(t, "GENEB").con_loeuf_v4)  # NA stays missing
    assert not any(c.startswith(("PEPPER", "OMELET")) for c in t.columns)


def test_clinvar_counts_and_fractions(built):
    t, _, _ = built
    a = row(t, "GENEA")
    assert (a.clinvar_plp_missense_n, a.clinvar_plp_lof_n, a.clinvar_plp_other_n, a.clinvar_blb_missense_n) == (2, 1, 0, 1)
    assert a.clinvar_plp_missense_frac == pytest.approx(2 / 3) and a.clinvar_missense_plp_vs_blb == pytest.approx(2 / 3)
    b = row(t, "GENEB")
    assert b.clinvar_plp_other_n == 1 and math.isnan(b.clinvar_plp_missense_frac) and math.isnan(b.clinvar_missense_plp_vs_blb)  # below the minimum counts
    assert row(t, "GENEC").clinvar_plp_lof_n == 1 and row(t, "GENED").clinvar_plp_lof_n == 1  # one variant, two genes
    assert pd.isna(row(t, "GENEF").clinvar_plp_lof_n)  # no ClinVar record: missing, not 0


def test_dosage_uses_unique_previous_symbols_only(built):
    t, _, m = built
    assert row(t, "GENEA").dos_phaplo == 0.9
    assert row(t, "GENEF").dos_phaplo == 0.3  # via previous symbol OLDF
    assert m["source_stats"]["dosage"]["unmapped_symbols"] == 2  # OLDA is ambiguous (two genes), UNKNOWN is unknown


def test_dictionary_covers_every_source_column_with_a_leakage_tag(built):
    t, d, _ = built
    src = [c for c in t.columns if c not in ("hgnc_id", "ensembl_gene_id", "entrez_id", "symbol")]
    assert sorted(d.column) == sorted(src) and d.leakage_tag.notna().all()
    tags = d.set_index("column").leakage_tag
    assert tags["con_loeuf_v4"] == tags["con_loeuf_mis"] == "label-free" and tags["con_dispo"].startswith("label-derived")  # DisPo uses the literature prior
    assert d.set_index("column").loc["clinvar_plp_lof_n", "leakage_tag"].startswith("label-derived")


def test_manifest_records_checksums_and_write_roundtrip(built, tmp_path):
    t, d, m = built
    assert set(m["inputs"]) == {"hgnc", "constraint", "clinvar", "dosage"} and all(len(v["sha256"]) == 64 for v in m["inputs"].values())
    write(tmp_path, t, d, m)
    back = pd.read_csv(tmp_path / "gene_priors.tsv.gz", sep="\t")
    assert len(back) == len(t) and (tmp_path / "COLUMNS.tsv").exists() and (tmp_path / "MANIFEST.json").exists()


def test_golden_output_matches_the_readme_example(built, tmp_path):
    t, d, m = built
    write(tmp_path, t, d, m)
    got = pd.read_csv(tmp_path / "gene_priors.tsv.gz", sep="\t", dtype=str)
    exp = pd.read_csv(TOY / "expected_gene_priors.tsv", sep="\t", dtype=str)
    pd.testing.assert_frame_equal(got.fillna(""), exp.fillna(""))


def test_consequence_class_and_empty_input():
    assert consequence_class("SO:0001583|missense_variant,SO:0001587|nonsense") == "lof" and consequence_class(".") == "other"
    assert len(clinvar_counts([])) == 0
