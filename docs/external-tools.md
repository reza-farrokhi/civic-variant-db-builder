# External tools and input contract

## CIViC evidence

Obtain `ClinicalEvidenceSummaries.tsv` from an identified CIViC release. Keep the
release identifier and download date with your local inputs. This repository's
historical copy has an unverified release identifier; its SHA-256 is recorded in
the audit. A file modification timestamp does not establish a source release.

`molecular_profile`, `disease` and unique, nonempty `evidence_id` columns are
required. Extra source columns relevant to evidence are copied when present.
All input statuses and flags are retained without filtering. Review them before
interpreting any evidence item. The tool does not establish actionability.

- [CIViC data releases documentation](https://docs.civicdb.org/en/latest/using/data_releases.html)
- [CIViC release downloads](https://civicdb.org/releases)

## VEP mapping

The following is a command template, not an execution performed by this package.
Install and configure an appropriate VEP release, species cache and reference
resources first. Use a matching assembly throughout.

```bash
vep --input_file output/prepared/vep_input.hgvs.txt --format hgvs --species homo_sapiens --assembly GRCh38 --cache --symbol --vcf --output_file data/vep.GRCh38.vcf
python -m civic_variant_db build --evidence data/ClinicalEvidenceSummaries.tsv --vep data/vep.GRCh38.vcf --assembly GRCh38 --outdir output/build
```

The VCF must declare `GRCh37` or `GRCh38` in `##VEP` or `##reference`. It must
include `#CHROM` and a `CSQ` INFO header listing `Allele`, `SYMBOL`, `Feature_type`,
`Feature`, `Protein_position`, `Amino_acids`, `Consequence` and `IMPACT`. The
order is read from the header. Keep the original gene/protein description in the
VCF ID column; replacement IDs such as rsIDs cannot provide this exact join.
Standard VCF genotype/sample columns are ignored.

Only simple protein substitutions are prepared. The builder requires biallelic
genomic SNVs and at least one transcript matching gene, position and amino-acid
change. Indels, MNVs, multiallelic records and structural variants are excluded;
the package does not implement their coordinate normalization.

VEP documents that gene/protein-only descriptions can be ambiguous and uses a
compatible transcript for reverse mapping. The builder can reject alternative
coordinates present in the supplied file; it cannot detect alternatives that
VEP did not emit. Verify candidates against a release-specific genomic CIViC
source or curated transcript/genomic HGVS before relying on coordinates.

- [VEP input/output and gene-based description limitations](https://www.ensembl.org/info/docs/tools/vep/vep_formats.html)

## ANNOVAR membership annotation

Obtain ANNOVAR independently. The six-column file follows its generic mutation
database layout. The final numeric column is a constant membership value.
The disease/evidence table is a sidecar, rather than a clinical score embedded
in the generic database.

For an existing, normalized **hg38** `sample.avinput`, an illustrative command is:

```bash
perl annotate_variation.pl -filter -dbtype generic -genericdbfile hg38_civic_snv.txt -buildver hg38 -out output/sample data/sample.avinput output/build/
```

Use the `hg19` filename and build setting for a GRCh37-derived database. Ensure
the query and database use the same chromosome naming style and assembly. No
liftover is performed. Inspect `variant_evidence.tsv` for the matched allele's
profiles, transcripts, evidence direction, status and source references.

This template has not been executed against ANNOVAR as part of this refactor.
The local checks validate export structure and joins; they do not establish
compatibility with every ANNOVAR version or clinical correctness.

- [ANNOVAR input coordinates](https://annovar.openbioinformatics.org/en/latest/user-guide/input/)
- [Generic mutation databases](https://annovar.openbioinformatics.org/en/latest/user-guide/filter/#generic-mutation-annotations)
