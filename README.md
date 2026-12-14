# CIViC Variant Database Builder

[![Tests](https://github.com/reza-farrokhi/civic-variant-db-builder/actions/workflows/tests.yml/badge.svg)](https://github.com/reza-farrokhi/civic-variant-db-builder/actions/workflows/tests.yml)

A Python workflow for integrating **CIViC molecular-profile evidence** with
**Ensembl VEP** mappings and exporting an **ANNOVAR-compatible SNV membership
database**, with a separate table retaining transcript-level evidence.

**Author:** [Reza Farrokhi](https://github.com/reza-farrokhi)
· Python 3.10+ · No third-party Python runtime dependencies
· [توضیح فارسی](docs/README.fa.md)

This repository presents a documented refactor of an earlier personal
bioinformatics project. The original prototype was used in 2025; the CLI,
conservative filtering, tests and audit were added in December 2026.

## The problem

Clinical knowledgebase exports and genomic annotation tools describe variants
in different ways. The original project connected CIViC protein descriptions
to VEP genomic mappings, then prepared a custom database for downstream variant
annotation. This version makes that conversion auditable and preserves the
association between each molecular profile and its evidence items.

It covers a **knowledgebase preparation step in a variant annotation workflow**.
It does not process FASTQ/BAM files, call variants, or implement an end-to-end NGS
analysis. Gene/protein descriptions alone do not establish an authoritative
genomic allele: generated mappings remain research candidates for review.

## Quick start

Clone the repository and run from its root. The included example is entirely
synthetic and needs no network, VEP installation, or ANNOVAR installation.

```bash
git clone https://github.com/reza-farrokhi/civic-variant-db-builder.git
cd civic-variant-db-builder
python -m civic_variant_db prepare --evidence examples/synthetic_evidence.tsv --outdir output/prepared
python -m civic_variant_db build --evidence examples/synthetic_evidence.tsv --vep examples/synthetic_vep.vcf --assembly GRCh38 --outdir output/build
python -m unittest discover -s tests -v
```

The build produces **3 genomic SNVs, 4 distinct evidence items and 6
transcript/evidence rows**. Expected files are included in
[`examples/expected/`](examples/expected/). Output directories must be new or
empty, so existing results cannot be overwritten accidentally.

Optional installation exposes the same interface as `civic-variant-db`:

```bash
python -m pip install .
civic-variant-db --help
```

## Workflow

1. **Prepare:** read a CIViC evidence TSV and extract distinct simple protein
   substitutions such as `JAK2 V617F` into `JAK2:p.V617F`. Unsupported profiles
   are reported, including complex profiles, fusions, copy-number events,
   frameshifts, incomplete descriptions and unchanged amino acids.
2. **Map externally:** supply the descriptions to VEP using a chosen genome
   assembly. This Python package does not run VEP or resolve coordinates itself.
3. **Build:** validate the VEP header and declared assembly; join records through
   the original HGVS description to the exact source profile; retain matching
   protein/transcript consequences and all associated evidence rows.
4. **Review:** inspect rejection reports, mapping assumptions and the structured
   evidence table before using the exported database.

The builder rejects non-biallelic SNVs, descriptions with multiple distinct
coordinates in the supplied VEP file, and consequences whose gene, protein
position or amino-acid change does not match the source description. All
matching transcripts are retained. The chromosome naming style is preserved.
These checks do not prove that the VEP file contains every possible mapping.

## Files produced

| File | Meaning |
| --- | --- |
| `vep_input.hgvs.txt` | Supported gene/protein descriptions for external VEP |
| `rejected_profiles.tsv` | Unsupported source descriptions |
| `prepare_summary.json` | Preparation counts and input SHA-256 |
| `hg38_civic_snv.txt` or `hg19_civic_snv.txt` | Headerless six-column generic database: chromosome, start, end, REF, ALT, membership value |
| `variant_evidence.tsv` | Genomic allele, source profile, transcript, consequence, disease, evidence ID, status, flag and source links |
| `rejected_records.tsv` | VCF records excluded by the build checks |
| `unmapped_profiles.tsv` | Supported profiles absent from VEP or entirely rejected |
| `build_summary.json` | Counts, exclusion reasons, assembly, VEP version and input SHA-256 hashes |

The sixth database column is always **1 = membership**. It is not a clinical,
pathogenicity or evidence-strength score. Join an ANNOVAR match back to
`variant_evidence.tsv` using chromosome/start/end/REF/ALT to inspect its evidence.
VEP `IMPACT` is kept separately from CIViC `evidence_level`.

All input evidence statuses, directions and flags are preserved. A retained
record can contain negative, submitted or flagged evidence; membership does not
mean that the variant is pathogenic or therapeutically actionable.

## External tools and real data

See [`docs/external-tools.md`](docs/external-tools.md) for command templates,
assembly requirements, input acquisition and limitations. GRCh37 produces an
`hg19` file and GRCh38 an `hg38` file. No coordinate conversion is performed.

Original patient/sample VCFs, historical VEP files containing annotations from
other databases, reference genomes and the ANNOVAR distribution are excluded.
The public example contains invented records only. Input files are read locally;
the Python commands contain no upload or download functionality.

## Validation and historical audit

The test suite covers variant-specific evidence joins, multiple evidence items,
transcript matching, reordered CSQ fields, assembly checks, missing annotations,
ambiguous mappings, duplicate records, gzip input and CLI execution.

A local reprocessing of the historical **4,511-row evidence snapshot** retained
**427 genomic SNVs** from the supplied GRCh38 VEP output under the new filters.
This is a count of retained mappings, not a measure of accuracy. The separate
GRCh37 output was audited independently.

Details, hashes and limitations: [`docs/historical-audit.md`](docs/historical-audit.md).
Portfolio wording: [`docs/portfolio.md`](docs/portfolio.md).
The original historical inputs are not bundled, so their exact rerun requires
access to those same files. The synthetic example is reproducible from this repo.

## Attribution and code reuse

The repository code has no open-source license grant at present. Public
availability alone does not grant permission to reuse or redistribute it.
CIViC data has its own CC0 dedication; external tools and annotation sources
retain their respective terms. See [`NOTICE.md`](NOTICE.md).

This is an independently developed research prototype, not an official CIViC,
Ensembl or ANNOVAR product, and is not clinically validated.
