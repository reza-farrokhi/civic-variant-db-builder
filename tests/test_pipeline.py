import csv
import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from civic_variant_db.pipeline import build, prepare, profile_to_hgvs

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "examples" / "synthetic_evidence.tsv"
VCF = ROOT / "examples" / "synthetic_vep.vcf"


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.out = self.root / "out"

    def run_build(self, vep=VCF, evidence=EVIDENCE):
        return build(evidence, vep, "GRCh38", self.out)

    def evidence_output(self):
        with (self.out / "variant_evidence.tsv").open(encoding="utf-8", newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def changed_vcf(self, text):
        path = self.root / "changed.vcf"
        path.write_text(text, encoding="utf-8")
        return path

    def test_strict_profile_extraction(self):
        self.assertEqual(profile_to_hgvs("JAK2 V617F"), "JAK2:p.V617F")
        self.assertEqual(profile_to_hgvs("DEMO4 W50*"), "DEMO4:p.W50*")
        for value in ["DEMO1 amplification", "BRAF V600E + KRAS G12D", "BRAF V600Efs",
                      "BRAF V600E trailing", "BRAF V0E", "BRAF V600V", "BRAF X600E"]:
            with self.subTest(value=value):
                self.assertIsNone(profile_to_hgvs(value))

    def test_prepare_reports_unsupported_profiles(self):
        summary = prepare(EVIDENCE, self.out)
        self.assertEqual(summary["evidence_rows"], 8)
        self.assertEqual(summary["prepared_hgvs"], 6)
        self.assertEqual(summary["rejected_profiles"], 1)

    def test_synthetic_end_to_end_and_checked_in_expected_files(self):
        summary = self.run_build()
        self.assertEqual(summary["retained_genomic_snvs"], 3)
        self.assertEqual(summary["retained_profiles"], 3)
        self.assertEqual(summary["retained_evidence_items"], 4)
        self.assertEqual(summary["transcript_evidence_rows"], 6)
        self.assertEqual(summary["rejected_vcf_records"], 3)
        for expected in (ROOT / "examples" / "expected").iterdir():
            self.assertEqual((self.out / expected.name).read_bytes(), expected.read_bytes(), expected.name)

    def test_disease_join_is_specific_to_source_variant(self):
        self.run_build()
        rows = self.evidence_output()
        disease_by_variant = {}
        for row in rows:
            disease_by_variant.setdefault(row["source_hgvs"], set()).add(row["disease"])
        self.assertEqual(disease_by_variant["DEMO1:p.V10F"],
                         {"Example Disease Alpha", "Example Disease Beta"})
        self.assertEqual(disease_by_variant["DEMO1:p.R20H"], {"Example Disease Gamma"})

    def test_reads_named_protein_position_and_retains_matching_transcripts(self):
        self.run_build()
        rows = [row for row in self.evidence_output() if row["source_hgvs"] == "DEMO1:p.V10F"]
        self.assertEqual({row["protein_position"] for row in rows}, {"10"})
        self.assertEqual({row["transcript"] for row in rows},
                         {"DEMO_TRANSCRIPT_1", "DEMO_TRANSCRIPT_2"})

    def test_multiple_mappings_and_non_snvs_quarantined(self):
        summary = self.run_build()
        self.assertEqual(summary["rejection_reasons"], {
            "multiple_observed_genomic_mappings": 2, "non_biallelic_snv": 1,
        })

    def test_status_and_flag_are_preserved(self):
        self.run_build()
        rows = [row for row in self.evidence_output() if row["evidence_id"] == "DEMO_E2"]
        self.assertTrue(rows)
        self.assertTrue(all(row["evidence_status"] == "submitted" and row["is_flagged"] == "true"
                            for row in rows))

    def test_assembly_mismatch_fails_before_output(self):
        with self.assertRaisesRegex(ValueError, "Assembly mismatch"):
            build(EVIDENCE, VCF, "GRCh37", self.out)
        self.assertFalse(self.out.exists())

    def test_missing_assembly_is_rejected(self):
        path = self.changed_vcf(VCF.read_text(encoding="utf-8").replace("##reference=GRCh38\n", ""))
        with self.assertRaisesRegex(ValueError, "Assembly mismatch"):
            self.run_build(vep=path)

    def test_no_header_or_missing_csq_field_is_rejected(self):
        original = VCF.read_text(encoding="utf-8")
        for text in ["1\t1\t.\tA\tT\t.\t.\t.\n", original.replace("|Protein_position|", "|Wrong_position|")]:
            with self.subTest(text=text[:40]):
                with self.assertRaises(ValueError):
                    self.run_build(vep=self.changed_vcf(text))

    def test_duplicate_vcf_records_do_not_duplicate_evidence(self):
        original = VCF.read_text(encoding="utf-8")
        record = next(line for line in original.splitlines() if not line.startswith("#"))
        summary = self.run_build(vep=self.changed_vcf(original + record + "\n"))
        self.assertEqual(summary["transcript_evidence_rows"], 6)

    def test_sample_columns_are_ignored_and_not_exported(self):
        original = VCF.read_text(encoding="utf-8")
        lines = []
        for line in original.splitlines():
            if line.startswith("#CHROM"):
                line += "\tFORMAT\tPRIVATE_SAMPLE_TOKEN"
            elif not line.startswith("#"):
                line += "\tGT\t0/1"
            lines.append(line)
        self.run_build(vep=self.changed_vcf("\n".join(lines) + "\n"))
        self.assertNotIn("PRIVATE_SAMPLE_TOKEN", (self.out / "variant_evidence.tsv").read_text())

    def test_gzip_vcf(self):
        path = self.root / "example.vcf.gz"
        with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
            handle.write(VCF.read_text(encoding="utf-8"))
        self.assertEqual(self.run_build(vep=path)["retained_genomic_snvs"], 3)

    def test_duplicate_evidence_ids_are_rejected(self):
        original = EVIDENCE.read_text(encoding="utf-8")
        path = self.root / "evidence.tsv"
        path.write_text(original + original.splitlines()[1] + "\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "duplicate evidence_id"):
            self.run_build(evidence=path)

    def test_wrong_amino_acids_are_rejected(self):
        original = VCF.read_text(encoding="utf-8").replace("R/H", "R/K")
        summary = self.run_build(vep=self.changed_vcf(original))
        self.assertEqual(summary["rejection_reasons"]["no_matching_protein_transcript"], 1)

    def test_existing_outputs_are_not_overwritten(self):
        self.run_build()
        with self.assertRaisesRegex(ValueError, "new or empty"):
            self.run_build()

    def test_database_has_snv_coordinates_and_numeric_membership(self):
        self.run_build()
        lines = (self.out / "hg38_civic_snv.txt").read_text().splitlines()
        self.assertEqual(len(lines), 3)
        for line in lines:
            chrom, start, end, ref, alt, score = line.split("\t")
            self.assertEqual(start, end)
            self.assertEqual(len(ref), 1)
            self.assertEqual(len(alt), 1)
            self.assertEqual(score, "1")

    def test_cli_build(self):
        result = subprocess.run([
            sys.executable, "-m", "civic_variant_db", "build", "--evidence", str(EVIDENCE),
            "--vep", str(VCF), "--assembly", "GRCh38", "--outdir", str(self.out),
        ], cwd=ROOT, capture_output=True, text=True, check=True)
        self.assertEqual(json.loads(result.stdout)["retained_genomic_snvs"], 3)


if __name__ == "__main__":
    unittest.main()
