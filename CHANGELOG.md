# Changelog

## Unreleased

- 16S ASV cores are anchored to the 16S-F and 16S-R primer ends found by the upstream
  primer matcher (same acceptance rule) instead of fixed read coordinates, so 19/21-nt
  barcodes and primer/linker indels no longer split one sequence into shifted ASVs.
  Core regions and lengths are unchanged (R1 90 nt, R2 50 nt).
- The 16S manifest (`tmp/16s_r1_primer_starts.tsv`) records `r1_primer_end`,
  `r2_primer_start`, `r2_primer_end` and R2 linker QC (`r2_barcode_length`,
  `r2_linker_edits`). Legacy start-only manifests remain readable; ASV typing then
  locates the primer ends from the reads.

## 0.1.0

Initial versioned release of DoTA-Seq Analyzer, including:

- single-cell taxonomy, target, ASV, and phase-variation analysis;
- canonical result schema v3.0.0 with validated JSON/JSONL outputs;
- canonical-derived reports and final-result figures;
- deterministic synthetic command-line example;
- automated unit-test workflow.
