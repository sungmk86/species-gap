# Data Sources and Licences

This project does not produce primary data. Every figure, score, and table in this
repository and in the MINDGap web application is derived from public databases and
public regulatory documents. This file lists each source, the exact version used, and
the licence or terms stated by the provider.

Licence names below are the ones the providers themselves publish, with a link to the
page they are taken from. Where a provider publishes no licence identifier, that is
said plainly instead of a guess. Check the linked page for the current terms before
reusing anything downstream.

Downloaded files are not committed to this repository. Each dated folder under
`data/raw/` carries a `manifest.tsv` recording the file size, MD5, source URL, and
download time, so any download can be reproduced and audited.

## How to cite this work

If you use the data or the application, please cite the sources below in addition to
this repository. Several of them (ChEMBL, HPO, Open Targets, GTEx, the Human Protein
Atlas) ask explicitly to be cited.

## Primary sources

| Source | Version used | Licence / terms as stated by the provider |
| --- | --- | --- |
| [Open Targets Platform](https://platform.opentargets.org/) | 26.12 (downloaded 2026-12-17); 26.09 kept for comparison | Platform data: CC0 1.0. Source-level licences of upstream datasets still apply. Code: Apache 2.0. See the [licence page](https://platform-docs.opentargets.org/licence) and [terms of use](https://platform-docs.opentargets.org/licence/terms-of-use). |
| [ChEMBL](https://www.ebi.ac.uk/chembl/) | ChEMBL 37, plus the ChEMBL web API (2026-12-15) | "The ChEMBL data is made available on a Creative Commons Attribution-Share Alike 3.0 Unported License" ([ChEMBL documentation](https://chembl.gitbook.io/chembl-interface-documentation/about)). The share-alike condition applies to ChEMBL-derived content, which reaches this project both directly and through Open Targets. |
| [Ensembl](https://www.ensembl.org/) | Release 116 (genes, Compara orthologs, BioMart, REST) | No licence identifier is published for the data. See the [Ensembl legal pages](https://www.ensembl.org/info/about/legal/index.html). Ensembl code is Apache 2.0. |
| [UniProt](https://www.uniprot.org/) | 2026_04 (Swiss-Prot human and mouse) | CC BY 4.0 ([UniProt licence](https://www.uniprot.org/help/license)). |
| [PubMed / NCBI E-utilities and PubTator3](https://pubmed.ncbi.nlm.nih.gov/) | Searched 2026-12-12 | Records are from NLM. Abstract text remains under the copyright of the respective publishers. See the [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) and [E-utilities usage guidelines](https://www.ncbi.nlm.nih.gov/books/NBK25497/). |
| [ClinicalTrials.gov](https://clinicaltrials.gov/) | Study protocols downloaded 2026-12-13 | Data are available at no charge; some content may be subject to third-party copyright. See the [terms and conditions](https://clinicaltrials.gov/about-site/terms-conditions). |
| [AACT (Aggregate Analysis of ClinicalTrials.gov)](https://aact.ctti-clinicaltrials.org/) | Snapshot 2026-11-01 | A public database from CTTI. No licence identifier is published; the underlying ClinicalTrials.gov terms above apply. |
| [NLM Medical Subject Headings (MeSH)](https://www.nlm.nih.gov/mesh/) | MeSH 2026 (`desc2026`, `supp2026`) | Produced by the U.S. National Library of Medicine. See the [MeSH terms and conditions](https://www.nlm.nih.gov/databases/download/terms_and_conditions.html). |

## Ontologies

| Source | Version used | Licence / terms as stated by the provider |
| --- | --- | --- |
| [MONDO Disease Ontology](https://mondo.monarchinitiative.org/) | Downloaded 2026-12-07 | CC BY 4.0 ([MONDO licence](https://mondo.monarchinitiative.org/pages/license/)). |
| [Human Phenotype Ontology (HPO)](https://hpo.jax.org/) | Via Open Targets disease identifiers | Custom licence: free to use with attribution and version reporting; the vocabulary must not be altered; products using HPO must say so. See the [HPO licence](https://human-phenotype-ontology.github.io/license.html). Annotations derived from OMIM carry further conditions. |
| [Experimental Factor Ontology (EFO)](https://www.ebi.ac.uk/efo/) | Via Open Targets disease identifiers | Apache 2.0 ([EFO](https://www.ebi.ac.uk/efo/)). |
| [Uberon](https://obophenotype.github.io/uberon/), [Cell Ontology](https://obophenotype.github.io/cell-ontology/) | Downloaded 2026-12-07 | CC BY 3.0 (Uberon) and CC BY 4.0 (Cell Ontology); see each project's page. |
| [WHO ICD-11](https://icd.who.int/) | Simple Tabulation, MMS, English (downloaded 2026-12-05) | "ICD-11 is licensed under the Creative Commons Attribution-NoDerivs 3.0 IGO license (CC BY-ND 3.0 IGO)" ([WHO ICD API licence](https://icd.who.int/docs/icd-api/license)). |
| [HGNC HCOP](https://www.genenames.org/tools/hcop/) | Human-mouse, fifteen-column (2026-12-11) | Downloaded for comparison only; not used in the published scores. See the [HGNC about page](https://www.genenames.org/about/). |

## Structure and sequence

| Source | Version used | Licence / terms as stated by the provider |
| --- | --- | --- |
| [BioLiP](https://zhanggroup.org/BioLiP/) | Downloaded 2026-12-08 | No licence identifier is published for the data; the curation code is BSD. Used for binding-pocket residues (M2). |
| [RCSB Protein Data Bank](https://www.rcsb.org/) | Via BioLiP structure identifiers | PDB data are released into the public domain under CC0 1.0 ([PDB policies](https://www.rcsb.org/pages/policies)). |
| [AlphaFold Protein Structure Database](https://alphafold.ebi.ac.uk/) | Human proteome v6 (downloaded 2026-12-08) | CC BY 4.0 ([AlphaFold DB](https://alphafold.ebi.ac.uk/)). |
| Grantham amino-acid distance matrix | Grantham R. (1974) *Science* 185:862-864 | A published matrix, reproduced from the paper. |

## Supporting data

| Source | Version used | Licence / terms as stated by the provider |
| --- | --- | --- |
| [UniChem](https://www.ebi.ac.uk/unichem/) | `src1src3` mapping (2026-12-08) | EMBL-EBI terms of use ([licensing](https://www.ebi.ac.uk/licencing)). |
| [miRBase](https://www.mirbase.org/) | Mature sequences (2026-12-02) | See the [miRBase site](https://www.mirbase.org/) for current terms. |
| [OpenAlex](https://openalex.org/) | Journal records by ISSN (2026-12-12) | CC0 1.0 ([OpenAlex](https://openalex.org/)). Used only for the provisional journal-impact column. |
| [GTEx](https://gtexportal.org/) | Analysis v10 median gene TPM | See the [GTEx terms](https://gtexportal.org/home/license). |
| [Human Protein Atlas](https://www.proteinatlas.org/) | `proteinatlas.tsv` (2026-12-07) | CC BY-SA 3.0 ([HPA about page](https://www.proteinatlas.org/about/licence)). |
| Ineichen et al. (2024), *PLOS Biology* | Supplementary tables S1-S4 (`pbio.3002667`) | CC BY 4.0 (PLOS open access). |

## Regulatory documents

| Source | What was used | Licence / terms as stated by the provider |
| --- | --- | --- |
| [Drugs@FDA and accessdata.fda.gov](https://www.accessdata.fda.gov/scripts/cder/daf/) | Approval review documents (2026-12-14) | Works of the U.S. federal government; see the [FDA website policies](https://www.fda.gov/about-fda/about-website/website-policies). |
| [openFDA](https://open.fda.gov/) | Bulk download (2026-12-14) | See the [openFDA terms of service](https://open.fda.gov/terms/). |
| [EMA EPAR](https://www.ema.europa.eu/en/medicines) | European public assessment reports (2026-12-14) | Reproduction is authorised with acknowledgement of the source; see the [EMA legal notice](https://www.ema.europa.eu/en/about-us/about-website/legal-notice). |

## What the published application contains

The files served by the web application (`web/data/*.rds`) are derived tables, not
copies of the sources. They carry:

- drug, target, and disease names and identifiers, clinical stages, trial outcomes,
  stop reasons, and approval sources, derived from Open Targets 26.12 (which itself
  draws on ChEMBL and ClinicalTrials.gov);
- human-mouse sequence and binding-pocket comparison scores computed here from
  Ensembl, UniProt, BioLiP, the PDB, and AlphaFold DB;
- trial completion dates from AACT, disease identifiers supplemented from NLM MeSH,
  and ICD-10 / ICD-11 chapter mappings;
- mouse-experiment verdicts made by reading PubMed abstracts, ClinicalTrials.gov
  protocols, and regulatory review documents. The verdicts are this project's own
  judgements; the evidence sentences quoted alongside them come from those documents.

Because Open Targets drug data derive from ChEMBL, the ChEMBL share-alike condition
above applies to the drug-level content of these tables.

## Corrections

If an attribution or licence statement here is wrong or out of date, please open an
issue in this repository.
