# Synthetic example

Every gene, transcript, evidence ID, disease, therapy and coordinate in these
fixtures is invented for software testing. They are not biological mappings,
CIViC records, patient data, or output of a real VEP execution.

The CSQ fields are deliberately reordered. The first transcript has the wrong
protein position. A second variant from the same gene has different evidence.
Another source description maps to two positions and is quarantined. A
multinucleotide change is excluded and one supported profile is missing from
VEP. Both accepted/unflagged and submitted/flagged evidence are retained.

Expected build: **3 genomic SNVs, 3 retained profiles, 4 distinct evidence
items, 6 transcript/evidence rows, 3 rejected VCF records**.

Run the commands in the root README from the repository root. Expected outputs
are checked in at `examples/expected/`; generated working outputs go in
`output/`, which Git ignores.
