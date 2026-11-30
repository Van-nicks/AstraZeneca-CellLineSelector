# Data sources and setup

The repository contains code and small configuration resources, not the source datasets. The
preprocessing and full application require sizeable external data files. They are excluded from
Git, and this repository does not provide an automated downloader: the inputs come from multiple
providers and releases, and exact file versions, access conditions, and redistribution terms must
be checked at the source.

## Required preprocessing inputs

`preprocessing/preprocess.py` defines the filenames and paths below. Keep the filenames unchanged.

| Input group | Files expected | Source portal |
| --- | --- | --- |
| Human Protein Atlas cell-line expression and metadata | `data/raw/gene_expression/1_4_hpa_rna_celline.tsv`; `data/raw/nomenclature/11_hpa_rna_celline_description.tsv` | [Human Protein Atlas downloads](https://www.proteinatlas.org/about/download) |
| DepMap expression, fusion, mutation, profile, sample/model metadata, dependency, copy number, and signatures | `data/raw/gene_expression/2_DepMap_OmicsExpressionAllGenesTPMLogp1Profile.csv`; `data/raw/gene_properties/5_OmicsFusionFilteredSupplementary.csv`; `data/raw/gene_properties/6_OmicsSomaticMutationsProfile.csv`; `data/raw/nomenclature/8_DepMap_OmicsProfiles.csv`; `data/raw/nomenclature/9_DepMap_sample_info.csv`; `data/raw/non_gene_expression/14_OmicsGlobalSignatures.csv`; `data/augmented/gene_properties/15_CRISPRGeneEffect.csv`; `data/augmented/gene_properties/16_OmicsCNGeneWGS.csv`; `data/augmented/nomenclature/17_Model.csv` | [DepMap data portal](https://depmap.org/portal/data_page/) and its linked release downloads |
| GEO expression and sample metadata | `data/raw/gene_expression/3_GEOexpression.txt`; `data/raw/nomenclature/10_GEOInfo.txt` | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/) |
| CCLE protein, metabolomics, and miRNA | `data/raw/gene_expression/4_Harmonized_MS_CCLE_Gygi_subsetted.csv`; `data/raw/non_gene_expression/12_CCLE_metabolomics_20190502.csv`; `data/raw/non_gene_expression/13_CCLE_miRNA_20181103.gct` | [CCLE datasets](https://sites.broadinstitute.org/ccle/datasets) |
| Cell-line nomenclature | `data/raw/nomenclature/7_cellosaurus.csv` | [Cellosaurus](https://www.cellosaurus.org/) |

The filenames identify the expected local inputs, but do not by themselves establish the exact
upstream release or license for every file. In particular, the GEO accessions and the precise
versions of the HPA, CCLE, and DepMap files used in the original build are not recorded in a
complete, verified manifest in this repository. Select the corresponding release from the provider
and record its version, download date, source URL, and license locally before using or redistributing
it. DepMap asks users to cite the data release used; its portal links release-specific information.

## Optional knowledge-graph inputs

The graph build uses these additional files:

- `data/augmented/rag/reactome/raw/Ensembl2Reactome.txt`
- `data/augmented/rag/reactome/raw/ReactomePathways.txt`
- `data/augmented/rag/reactome/raw/ReactomePathwaysRelation.txt`
- `data/augmented/rag/string_v12/raw/9606.protein.info.v12.0.txt.gz`
- `data/augmented/rag/string_v12/raw/9606.protein.links.v12.0.txt.gz`
- `data/augmented/rag/biogrid/raw/BIOGRID-ORGANISM-5.0.259.tab3.zip`

Get these from the official [Reactome download page](https://reactome.org/download-data),
[STRING downloads](https://string-db.org/cgi/download), and
[BioGRID downloads](https://thebiogrid.org/download.php). The code expects the stated STRING
version and BioGRID release; confirm the matching provider release and terms rather than silently
substituting current files. Reactome data is published under CC0; review the current license and
citation instructions for each other provider and release.

Additional files under `data/augmented/validation/` are used for separate external comparisons.
They are not needed by `preprocessing/preprocess.py`; consult the original study and provider
before obtaining or redistributing each one.

## Local installation and verification

1. Obtain every required input from its provider, accepting any applicable terms.
2. Place the files at the exact paths in the table above. Do not commit them.
3. Record provenance and checksums in a local, untracked manifest. For example:

   ```bash
   find data/raw data/augmented -type f -exec shasum -a 256 {} + > data-local-sha256.txt
   ```

4. Run preprocessing:

   ```bash
   python preprocessing/preprocess.py
   ```

   It writes derived tables under `data/processed/`. The first run can require substantial
   memory.
5. To start the full Docker stack, follow the README quick start. Some RAG features are optional
   and degrade when their optional graph or documentation-index inputs are absent.

There is currently no synthetic/sample dataset that exercises the complete pipeline. A fresh
clone can inspect and test code that does not require the external data, but full end-to-end
reproduction requires obtaining the listed inputs.
