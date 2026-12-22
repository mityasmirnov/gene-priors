# gene-priors

One gene table from public sources: every column carries its source, licence and a leakage tag, so a model can tell which columns are safe to use next to disease labels.

![gene-priors schema](docs/figures/gene_priors.png)

*You download the public sources; `genepriors build` joins them on HGNC ids and writes one row per approved gene, a column dictionary and a manifest with checksums. Schema: [SVG](docs/figures/gene_priors.svg).*

## What it does

- Builds a table with one row per approved HGNC gene from four public sources: the HGNC complete set (backbone), the gnomAD v4 flagship constraint scores (LOEUF, LOEUF-MIS, Discovery Potential), ClinVar variant counts by consequence, and the Collins et al. 2022 dosage-sensitivity scores.
- Joins on identifiers. The backbone carries the HGNC, Ensembl and Entrez ids; a source that only has gene symbols (Collins) is joined on the approved symbol or on a previous symbol that points to exactly one gene.
- Keeps missing values missing. A gene without a value has no information: it is never filled with 0 and never read as evidence against the gene.
- Writes a column dictionary (`COLUMNS.tsv`): source, version, licence, leakage tag, allowed use and the meaning of "missing" for every column.
- Writes a manifest (`MANIFEST.json`) with the file name, size and SHA-256 of every input, and the join statistics of every source.
- Downloads nothing and redistributes no source data: you point the tool at the files you downloaded.

## Installation

Python 3.10 or newer and pandas 2.0 or newer (tested with Python 3.13 and pandas 2.3.3 and 3.0.1).

```bash
git clone https://github.com/mityasmirnov/gene-priors.git
cd gene-priors
python -m venv .venv && . .venv/bin/activate
pip install ".[test]"      # plain `pip install .` skips pytest
pytest                     # 8 tests, under a second
```

## Usage

Download the inputs (links in [Data sources](#data-sources)), then:

```bash
genepriors build \
  --hgnc hgnc_complete_set.txt \
  --constraint supp_dataset_3.tsv \
  --clinvar clinvar.vcf.gz \
  --dosage Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz \
  --out gene_priors_out
```

Only `--hgnc` is required; every other source is optional and its columns are left out when you do not give it. The same from Python:

```python
from genepriors.build import build, write

table, dictionary, manifest = build("hgnc_complete_set.txt", constraint="supp_dataset_3.tsv",
                                    clinvar="clinvar.vcf.gz", dosage="Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz")
write("gene_priors_out", table, dictionary, manifest)
```

### Run on the full public files

With the four real downloads (HGNC complete set, flagship Supplementary Dataset 3, the ClinVar GRCh38 VCF of 2026-12-15 and Collins version 0.2) the build takes about 30 seconds and 160 MB of memory on one core. The manifest of that run reports 45,633 approved genes; constraint values for 18,250 of them; ClinVar counts for 16,937 genes (20,096 Entrez ids occur in the classified ClinVar records, the rest are loci without an HGNC entry); dosage scores for 17,823 genes (778 of the 18,641 Collins symbols could not be mapped to one approved gene).

### Example on toy data

`examples/toy` holds tiny made-up inputs: five approved genes, one withdrawn gene, a previous symbol shared by two genes, a variant that sits in two genes, and genes that are not in HGNC.

```bash
genepriors build --hgnc examples/toy/hgnc_toy.tsv --constraint examples/toy/flagship_supp3_toy.tsv \
                 --clinvar examples/toy/clinvar_toy.vcf --dosage examples/toy/collins_toy.tsv --out toy_out
# 5 genes, 11 columns with a dictionary entry -> toy_out
```

Expected result, selected columns of `toy_out/gene_priors.tsv.gz` (the whole table is `examples/toy/expected_gene_priors.tsv`; the tests compare against it):

| symbol | con_loeuf_v4 | clinvar_plp_missense_n | clinvar_plp_lof_n | clinvar_plp_missense_frac | dos_phaplo |
|---|---|---|---|---|---|
| GENEA | 0.2 | 2 | 1 | 0.67 | 0.9 |
| GENEB |   | 0 | 0 |   |   |
| GENEC | 1.1 | 0 | 1 |   |   |
| GENED |   | 0 | 1 |   |   |
| GENEF |   |   |   |   | 0.3 |

How to read it:

- GENEA: two pathogenic / likely pathogenic missense variants and one nonsense variant, so the missense fraction is 2 of 3 = 0.67.
- GENEB: the constraint value is `NA` in the input and stays empty; its ClinVar fraction is empty because there are fewer than 3 pathogenic / likely pathogenic variants.
- GENEC and GENED: one frameshift variant is listed for both genes and counts for both.
- GENEF: no ClinVar record, so the counts are empty (not 0); its dosage score arrives through the previous symbol `OLDF`, which belongs to this gene alone. The previous symbol `OLDA` belongs to two genes and is not used.
- The withdrawn gene and the genes that are not in HGNC are dropped.

## Inputs and outputs

| option | input | columns used |
|---|---|---|
| `--hgnc` | HGNC complete set, tab-separated | `hgnc_id`, `symbol`, `status`, `prev_symbol`, `entrez_id`, `ensembl_gene_id`; only `status` = Approved is kept |
| `--constraint` | gnomAD v4 flagship paper, Supplementary Dataset 3, tab-separated | `ensg`, `LOEUF`, `LOEUF_MIS`, `Discovery_Potential`; the other columns of that file, including the literature scores PEPPER and OMELET, are not read |
| `--clinvar` | ClinVar GRCh38 VCF, plain or `.gz` | INFO fields `GENEINFO`, `CLNSIG`, `MC` |
| `--dosage` | Collins et al. 2022 dosage sensitivity scores, tab-separated (`.gz` allowed) | `gene`, `pHaplo`, `pTriplo` |

Output folder (`--out`):

| file | content |
|---|---|
| `gene_priors.tsv.gz` | one row per approved HGNC gene: `hgnc_id` (integer), `ensembl_gene_id` (without version), `entrez_id`, `symbol`, then the data columns below |
| `COLUMNS.tsv` | the column dictionary for the columns present: `column`, `source`, `source_version`, `licence`, `leakage_tag`, `allowed_consumers`, `missing_means`, `non_missing_genes` |
| `MANIFEST.json` | package version, build time, Python and pandas versions, number of genes, input files with SHA-256, join statistics per source |

### Columns

| column | meaning | leakage tag |
|---|---|---|
| `con_loeuf_v4` | LOEUF: upper bound of the observed / expected ratio of loss-of-function variants, as in the flagship paper; lower means more constrained | label-free |
| `con_loeuf_mis` | LOEUF-MIS: the same estimator with the most damaging missense variants added to the loss-of-function counts (top 1 % of ESM1v, PopEVE and AlphaMissense scores, see the paper) | label-free |
| `con_dispo` | Discovery Potential (DisPo): standardised gap between the literature prior of the paper's PEPPER agents and the gnomAD likelihood; the name keeps the `con_` prefix for compatibility | label-derived |
| `clinvar_plp_missense_n`, `clinvar_plp_lof_n`, `clinvar_plp_other_n` | number of pathogenic / likely pathogenic ClinVar variants by consequence: missense; loss of function (nonsense, frameshift, canonical splice, start lost); everything else | label-derived |
| `clinvar_blb_missense_n` | number of benign / likely benign missense variants | label-derived |
| `clinvar_plp_missense_frac` | pathogenic / likely pathogenic missense variants as a fraction of all pathogenic / likely pathogenic variants; needs at least 3 of them | label-derived |
| `clinvar_missense_plp_vs_blb` | pathogenic / likely pathogenic missense variants as a fraction of all classified missense variants; needs at least 3 | label-derived |
| `dos_phaplo`, `dos_ptriplo` | probability of haploinsufficiency and of triplosensitivity (Collins et al. 2022) | label-derived |

ClinVar counting rules: only the six plain classifications are counted (Pathogenic, Likely_pathogenic, Pathogenic/Likely_pathogenic, Benign, Likely_benign, Benign/Likely_benign); compound values such as `Pathogenic|risk_factor`, uncertain significance and conflicting classifications are not. A variant with a loss-of-function consequence in any transcript counts as loss of function. A variant listed for several genes counts for each of them. Benign variants are counted for the missense class only. ClinVar loci without an HGNC entry (for example the `LOC…` genes) are dropped; the manifest records how many.

### Leakage tags

| tag | meaning | how to use it |
|---|---|---|
| label-free | no disease-gene labels enter the value | any use |
| label-derived | built from, or trained on, disease-gene knowledge: ClinVar, curated gene sets, the literature | as an ablation arm; never as a headline feature next to the labels they overlap with |
| label-source | the curated disease sources themselves | as labels, never as features (no such column in v0.1) |

## Data sources

You download these files yourself; this repository redistributes none of them (the toy files are made up).

| source | version / date | licence | what we redistribute | link | citation |
|---|---|---|---|---|---|
| HGNC complete set | as downloaded; the manifest records name, size and SHA-256 | CC0 (HGNC releases all data under CC0) | none | [file](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt), [downloads](https://www.genenames.org/download/) | Seal et al. 2023, doi:10.1093/nar/gkac888 |
| gnomAD v4 flagship paper, Supplementary Dataset 3 (`supp_dataset_3.tsv`) | as downloaded | paper repository MIT (Copyright 2026 ATGU); gnomAD data CC0 | none | [repository](https://github.com/atgu/gnomAD_v4_flagship_paper) | "Integrating 730,947 exome sequences with clinical literature improves gene discovery", medRxiv 2026, doi:10.64898/2026.03.23.26349081 |
| ClinVar GRCh38 VCF | as downloaded (weekly releases) | public domain (NCBI places no restrictions on use; some submitters may claim rights) | none | [folder](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/) | Landrum et al. 2020, doi:10.1093/nar/gkz972 |
| Collins et al. 2022 dosage sensitivity scores | Zenodo record 6347673, version 0.2 | CC BY 4.0 | none | [record](https://zenodo.org/records/6347673) | Collins et al. 2022, doi:10.1016/j.cell.2022.06.036 |

The licence of the table you build follows the licences of the sources you used: the Collins scores require attribution, and the gnomAD flagship repository carries its own licence file. Check them before you redistribute a built table.

## Benchmarks

None in v0.1: the table is an input resource, not a model. The tests check the join logic on the toy example. Benchmarks of the columns as features (for example, how well each leakage tag recovers disease genes) will be added together with the first tagged release.

## Citation

Cite this software with [`CITATION.cff`](CITATION.cff) (GitHub shows a "Cite this repository" button), and cite every source you use (see References).

## References

1. Seal RL, Braschi B, Gray K, et al. Genenames.org: the HGNC resources in 2023. *Nucleic Acids Res* 2023;51(D1):D1003-D1009. doi:[10.1093/nar/gkac888](https://doi.org/10.1093/nar/gkac888)
2. Integrating 730,947 exome sequences with clinical literature improves gene discovery (gnomAD v4 flagship paper; author list in the preprint). *medRxiv* 2026. doi:[10.64898/2026.03.23.26349081](https://doi.org/10.64898/2026.03.23.26349081)
3. Landrum MJ, Chitipiralla S, Brown GR, et al. ClinVar: improvements to accessing data. *Nucleic Acids Res* 2020;48(D1):D835-D844. doi:[10.1093/nar/gkz972](https://doi.org/10.1093/nar/gkz972)
4. Collins RL, Glessner JT, Porcu E, et al. A cross-disorder dosage sensitivity map of the human genome. *Cell* 2022;185(16):3041-3055.e25. doi:[10.1016/j.cell.2022.06.036](https://doi.org/10.1016/j.cell.2022.06.036)

## Licence

MIT, see [LICENSE](LICENSE). The data keep their own licences (Data sources).

## Contributing and contact

Issues and pull requests are welcome on GitHub. A new source is one loader in `genepriors/sources.py` plus one row per column in `genepriors/columns.tsv` (source, licence, leakage tag, meaning of missing); the tests fail when a column has no dictionary row.

Dmitrii Smirnov
