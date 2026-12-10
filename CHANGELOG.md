# Changelog

## Unreleased

- New default cell typing `--typing-method otu`: 16S cores are clustered into 97% OTUs
  (VSEARCH) and named with GreenGenes2 (genus level). Each cell must have >=3 16S reads,
  all assigned to one OTU, no unassigned 16S reads, no other-OTU signal in its
  unclassified reads, and >10 total reads. Kraken2 and the ASV/MLE steps are skipped.
  The original ASV mode is unchanged and available with `--typing-method asv`.
  OTU mode keeps every OTU with >=10 final cells (no 0.5% cell-fraction minimum).
- Target reads whose R1 and R2 both carry barcode-linker sequence directly next to the
  primers (primer-linker artifacts with no target insert) are moved to unclassified
  before target counting, in both modes. Counts per target are written to
  `tmp/target_artifact_stats.json`. Primer matching is unchanged.
- Primer-balance figure panels without cells in the plotted range are omitted.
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
