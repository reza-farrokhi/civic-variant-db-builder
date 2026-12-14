"""Conservative, provenance-preserving conversion of CIViC and VEP files.

Only simple protein substitutions and biallelic genomic SNVs are supported.
An observed unique mapping in VEP is not proof of biological uniqueness.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import TextIO
from urllib.parse import unquote

from . import __version__

PROFILE = re.compile(
    r"([A-Za-z0-9][A-Za-z0-9_.-]*)\s+"
    r"([ACDEFGHIKLMNPQRSTVWY])([1-9][0-9]*)([ACDEFGHIKLMNPQRSTVWY*])"
)
ASSEMBLIES = {"GRCh37": "hg19", "GRCh38": "hg38"}
REQUIRED_CSQ = {
    "Allele", "SYMBOL", "Feature_type", "Feature", "Protein_position",
    "Amino_acids", "Consequence", "IMPACT",
}
EVIDENCE_FIELDS = [
    "molecular_profile", "molecular_profile_id", "evidence_id", "disease",
    "evidence_type", "evidence_direction", "evidence_level", "significance",
    "evidence_status", "is_flagged", "therapies", "citation_id",
    "evidence_civic_url",
]
OUTPUT_FIELDS = [
    "assembly", "chrom", "start", "end", "ref", "alt", "source_hgvs",
    "gene", "transcript", "protein_position", "amino_acids", "consequence",
    "impact",
] + EVIDENCE_FIELDS
LIMITATION = (
    "Gene/protein-only descriptions are transcript-ambiguous. Unique mapping "
    "means unique in the supplied VEP file, not confirmed unique in the genome. "
    "Coordinates require independent verification before downstream research use."
)


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return path.open(encoding="utf-8-sig", newline="")


def digest(path: Path) -> str:
    sha = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            sha.update(block)
    return sha.hexdigest()


def profile_to_hgvs(profile: str) -> str | None:
    match = PROFILE.fullmatch(profile.strip())
    if not match or match[2] == match[4]:
        return None
    return f"{match[1]}:p.{match[2]}{match[3]}{match[4]}"


def read_evidence(path: Path) -> list[dict[str, str]]:
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = {"molecular_profile", "disease", "evidence_id"} - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Evidence TSV is missing columns: {', '.join(sorted(missing))}")
        rows = []
        seen_ids = set()
        for line_no, row in enumerate(reader, 2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"Malformed evidence TSV row at line {line_no}")
            clean = {key: value.strip() for key, value in row.items()}
            evidence_id = clean["evidence_id"]
            if not evidence_id or evidence_id in seen_ids:
                raise ValueError(f"Empty or duplicate evidence_id at line {line_no}")
            seen_ids.add(evidence_id)
            rows.append(clean)
    return rows


def write_tsv(path: Path, fields: list[str], rows) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, value: dict) -> None:
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")


def new_output(path: Path) -> None:
    if path.exists() and (not path.is_dir() or any(path.iterdir())):
        raise ValueError(f"Output directory must be new or empty: {path}")
    path.mkdir(parents=True, exist_ok=True)


def prepare(evidence: Path, outdir: Path) -> dict:
    rows = read_evidence(evidence)
    profiles = sorted({row["molecular_profile"] for row in rows})
    accepted, rejected = [], []
    for profile in profiles:
        hgvs = profile_to_hgvs(profile)
        if hgvs:
            accepted.append(hgvs)
        else:
            rejected.append({"molecular_profile": profile, "reason": "unsupported_profile"})
    accepted = sorted(set(accepted))
    new_output(outdir)
    (outdir / "vep_input.hgvs.txt").write_text(
        "".join(hgvs + "\n" for hgvs in accepted), encoding="utf-8", newline="\n"
    )
    write_tsv(outdir / "rejected_profiles.tsv", ["molecular_profile", "reason"], rejected)
    summary = {
        "tool_version": __version__, "evidence_sha256": digest(evidence),
        "evidence_rows": len(rows), "unique_profiles": len(profiles),
        "prepared_hgvs": len(accepted), "rejected_profiles": len(rejected),
        "mapping_limitation": LIMITATION,
    }
    write_json(outdir / "prepare_summary.json", summary)
    return summary


@dataclass(frozen=True)
class VcfRecord:
    chrom: str
    pos: int
    source_id: str
    ref: str
    alt: str
    annotations: tuple[dict[str, str], ...]

    @property
    def key(self) -> tuple[str, int, str, str]:
        return self.chrom, self.pos, self.ref, self.alt


def read_vep(path: Path, assembly: str) -> tuple[list[VcfRecord], dict]:
    fields = None
    declared = set()
    vep_version = None
    records = []
    found_columns = False
    with open_text(path) as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip():
                continue
            if line.startswith("##"):
                if line.startswith(("##VEP=", "##reference=")):
                    declared.update(re.findall(r"GRCh(?:37|38)", line))
                if line.startswith("##VEP="):
                    version = re.search(r'##VEP="([^"]+)"', line)
                    vep_version = version[1] if version else None
                if line.startswith("##INFO=<ID=CSQ,"):
                    match = re.search(r'Format:\s*([^">]+)', line)
                    fields = match[1].strip().split("|") if match else None
                continue
            if line.startswith("#CHROM\t"):
                found_columns = True
                if declared != {assembly}:
                    raise ValueError(
                        f"Assembly mismatch: requested {assembly}, VCF declares {sorted(declared)}"
                    )
                if not fields or len(fields) != len(set(fields)) or not REQUIRED_CSQ <= set(fields):
                    raise ValueError("Missing, duplicate, or incomplete VEP CSQ header fields")
                continue
            if line.startswith("#"):
                continue
            if not found_columns:
                raise ValueError("VCF has no #CHROM header before data")
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 8:
                raise ValueError(f"VCF row has fewer than 8 columns at line {line_no}")
            try:
                pos = int(parts[1])
            except ValueError as exc:
                raise ValueError(f"Invalid VCF position at line {line_no}") from exc
            if pos <= 0 or not parts[0]:
                raise ValueError(f"Invalid VCF coordinate at line {line_no}")
            info = dict(item.split("=", 1) for item in parts[7].split(";") if "=" in item)
            annotations = []
            for entry in info.get("CSQ", "").split(","):
                if not entry:
                    continue
                values = entry.split("|")
                if len(values) > len(fields):
                    raise ValueError(f"CSQ has more fields than declared at line {line_no}")
                annotations.append(dict(zip(fields, map(unquote, values))))
            # FORMAT and sample columns are deliberately neither stored nor exported.
            records.append(VcfRecord(
                parts[0], pos, unquote(parts[2]), parts[3], parts[4], tuple(annotations)
            ))
    if not found_columns:
        raise ValueError("VCF has no #CHROM header")
    return records, {"declared_assembly": assembly, "vep_version": vep_version}


def matching_transcripts(record: VcfRecord) -> list[dict[str, str]]:
    gene, change = record.source_id.split(":p.", 1)
    position = change[1:-1]
    amino_acids = f"{change[0]}/{change[-1]}"
    return [annotation for annotation in record.annotations if (
        annotation.get("SYMBOL") == gene
        and annotation.get("Feature_type") == "Transcript"
        and annotation.get("Feature")
        and annotation.get("Allele") == record.alt
        and annotation.get("Protein_position") == position
        and annotation.get("Amino_acids") == amino_acids
    )]


def key_sort(key):
    chrom, pos, ref, alt = key
    bare = chrom.removeprefix("chr")
    rank = int(bare) if bare.isdigit() else {"X": 23, "Y": 24, "M": 25, "MT": 25}.get(bare, 26)
    return rank, chrom, pos, ref, alt


def build(evidence: Path, vep: Path, assembly: str, outdir: Path) -> dict:
    if assembly not in ASSEMBLIES:
        raise ValueError(f"Unsupported assembly: {assembly}")
    evidence_rows = read_evidence(evidence)
    by_hgvs = defaultdict(list)
    for row in evidence_rows:
        hgvs = profile_to_hgvs(row["molecular_profile"])
        if hgvs:
            by_hgvs[hgvs].append(row)
    records, metadata = read_vep(vep, assembly)
    coordinates = defaultdict(set)
    for record in records:
        if record.source_id in by_hgvs:
            coordinates[record.source_id].add(record.key)

    rejected = []
    retained = []
    seen_rows = set()
    matched_profiles = set()
    observed_profiles = set()
    for record in records:
        source_id = record.source_id
        if source_id in by_hgvs:
            observed_profiles.add(source_id)
        reason = None
        annotations = []
        if source_id not in by_hgvs:
            reason = "no_exact_supported_profile"
        elif len(coordinates[source_id]) != 1:
            reason = "multiple_observed_genomic_mappings"
        elif not (len(record.ref) == len(record.alt) == 1
                  and record.ref in "ACGT" and record.alt in "ACGT" and record.ref != record.alt):
            reason = "non_biallelic_snv"
        else:
            annotations = matching_transcripts(record)
            if not annotations:
                reason = "no_matching_protein_transcript"
        if reason:
            rejected.append({
                "source_hgvs": source_id, "chrom": record.chrom, "pos": record.pos,
                "ref": record.ref, "alt": record.alt, "reason": reason,
            })
            continue
        matched_profiles.add(source_id)
        for annotation in annotations:
            for evidence_row in by_hgvs[source_id]:
                row = {
                    "assembly": assembly, "chrom": record.chrom,
                    "start": record.pos, "end": record.pos,
                    "ref": record.ref, "alt": record.alt, "source_hgvs": source_id,
                    "gene": annotation["SYMBOL"], "transcript": annotation["Feature"],
                    "protein_position": annotation["Protein_position"],
                    "amino_acids": annotation["Amino_acids"],
                    "consequence": annotation.get("Consequence", ""),
                    "impact": annotation.get("IMPACT", ""),
                    **{field: evidence_row.get(field, "") for field in EVIDENCE_FIELDS},
                }
                identity = tuple(row[field] for field in OUTPUT_FIELDS)
                if identity not in seen_rows:
                    seen_rows.add(identity)
                    retained.append(row)
    retained.sort(key=lambda row: (
        key_sort((row["chrom"], row["start"], row["ref"], row["alt"])),
        row["source_hgvs"], row["transcript"], row["evidence_id"],
    ))
    variant_keys = {(row["chrom"], row["start"], row["ref"], row["alt"]) for row in retained}
    missing = [
        {"source_hgvs": hgvs, "reason": (
            "absent_from_vep" if hgvs not in observed_profiles else "all_records_rejected"
        )}
        for hgvs in sorted(set(by_hgvs) - matched_profiles)
    ]
    summary = {
        "tool_version": __version__, **metadata,
        "evidence_sha256": digest(evidence), "vep_sha256": digest(vep),
        "evidence_rows": len(evidence_rows), "supported_profiles": len(by_hgvs),
        "vcf_records": len(records), "retained_profiles": len(matched_profiles),
        "retained_genomic_snvs": len(variant_keys), "transcript_evidence_rows": len(retained),
        "retained_evidence_items": len({row["evidence_id"] for row in retained}),
        "rejected_vcf_records": len(rejected),
        "rejection_reasons": dict(sorted(Counter(row["reason"] for row in rejected).items())),
        "unmapped_or_rejected_profiles": len(missing),
        "mapping_limitation": LIMITATION,
        "evidence_policy": "All input evidence statuses and flags are preserved; no clinical ranking.",
        "database_score": "1 = database membership only; not a pathogenicity or clinical evidence score.",
    }
    new_output(outdir)
    write_tsv(outdir / "variant_evidence.tsv", OUTPUT_FIELDS, retained)
    write_tsv(outdir / "rejected_records.tsv",
              ["source_hgvs", "chrom", "pos", "ref", "alt", "reason"], rejected)
    write_tsv(outdir / "unmapped_profiles.tsv", ["source_hgvs", "reason"], missing)
    db_file = outdir / f"{ASSEMBLIES[assembly]}_civic_snv.txt"
    with db_file.open("w", encoding="utf-8", newline="") as handle:
        for chrom, pos, ref, alt in sorted(variant_keys, key=key_sort):
            handle.write(f"{chrom}\t{pos}\t{pos}\t{ref}\t{alt}\t1\n")
    write_json(outdir / "build_summary.json", summary)
    return summary
