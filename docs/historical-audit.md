# Historical project audit

Audit date: **2026-12-15**. This report describes a local reprocessing of existing
knowledgebase/VEP files with the code in this repository. It is not a new VEP
run, a reanalysis of an individual genome, or clinical validation. No patient
file or sample genotype was used in these audit runs.

## Source inventory

The original working folder contained a small packaged workflow, exploratory
scripts, CIViC exports, two VEP outputs, ANNOVAR output tables, reference files
and other VCFs. Its documented core sequence was: CIViC evidence TSV → protein
description list → external VEP → custom ANNOVAR table.

The historical evidence TSV contains **4,511 evidence rows** and **1,795 distinct
molecular-profile descriptions**. Of these, **537** descriptions meet the new
simple-substitution rule. A broader pattern also admits two unchanged-amino-acid
descriptions, which are excluded here. The other 1,258 profiles are reported as
unsupported rather than silently converted.

| Input | Header or content | SHA-256 |
| --- | --- | --- |
| `ClinicalEvidenceSummaries.tsv` | 4,511 evidence rows; source release identifier unverified | `0484a49ddadb3c7f061ee18412e533497735383fe9cbbb236550123b8d9bf627` |
| `vepout.vcf_` | VEP v114.0; GRCh38.p14; header execution time 2025-07-04 | `30b4efae3f2c613360a5caea57874702b9f9c64d6ac1becc2bb658b308052271` |
| `vepoutput.vcf_` | VEP v114.0; GRCh37.p13; header execution time 2025-07-22 | `d7ec9d9ca252c2e5b13846a7957538210e49d6e3a99c3861ee6641d7a00055de` |

## Reprocessing results

The two outputs are different historical runs, not a controlled comparison of
genome builds. Counts must not be interpreted as build-specific performance.

| Metric | GRCh38 historical output | GRCh37 historical output |
| --- | ---: | ---: |
| Input VCF records | 1,520 | 470 |
| Supported source profiles in evidence TSV | 537 | 537 |
| Retained source profiles | 428 | 448 |
| Retained distinct genomic SNVs | 427 | 448 |
| Distinct retained evidence IDs | 993 | 1,014 |
| Deduplicated transcript/evidence rows | 5,106 | 2,503 |
| Rejected VCF records | 499 | 22 |
| No exact supported source profile | 457 | 1 |
| No matching protein/transcript consequence | 15 | 7 |
| Not a biallelic SNV | 27 | 14 |
| Supported profiles absent or entirely rejected | 109 | 89 |

Different source descriptions can refer to the same genomic SNV, so profile
counts and genomic-allele counts need not agree. Repeated records in the
GRCh38 file are deduplicated at the exported transcript/evidence-row level.
No source profile with multiple distinct observed genomic mappings was retained.
None of these counts establishes mapping accuracy, sensitivity or actionability.

Aggregate machine-readable summaries are in [`audit/`](audit/). Raw historical
inputs and derived allele/evidence tables remain local and are not bundled.
An exact historical rerun requires those original inputs; fresh CIViC releases
and VEP versions can produce different counts.

## Issues in the original implementation

| Observation | Consequence | Change in this refactor |
| --- | --- | --- |
| Disease stored in a dictionary keyed only by gene | Later evidence overwrote earlier disease associations and could label a different variant in the same gene | Join through the exact source protein description, retain each evidence item |
| Hard-coded `fields[13]` used as protein position | In the supplied CSQ header this is `CDS_position`; `Protein_position` is the next field | Parse CSQ names from the header |
| Only the first CSQ entry selected | Relevant alternative transcripts could be missed | Retain all transcripts that match gene, position and amino-acid change |
| Both GRCh37 and GRCh38 outputs exist alongside hg38 ANNOVAR commands | Commands were not explicitly bound to their input assembly | Require assembly agreement and name exports hg19/hg38 accordingly |
| `end = start` applied to all records | Not a general conversion for indels or other complex alleles | Support biallelic SNVs only and report exclusions |
| Desktop paths and broad exception handling | Difficult reruns and possible silent empty joins | Explicit CLI inputs, input validation and nonzero error exits |

These changes do not retroactively validate or endorse the old annotated sample
tables. The refactor does not rerun or replace those historical results.

## Validation boundaries

Eighteen automated tests passed locally on Windows with Python 3.13. The CI
configuration additionally targets Python 3.10/3.13 on Linux and Windows; those
remote results should be read from GitHub Actions after publication.

The synthetic fixtures and expected outputs can be reproduced without external
software. External VEP mapping and ANNOVAR execution were not rerun during this
audit. Gene/protein reverse-mapping ambiguity remains a documented limitation.
