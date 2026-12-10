"""Single source for effective pipeline defaults recorded in canonical run metadata."""

# Read-pair QC
MIN_READ_LENGTH = 130
MIN_MEAN_PHRED = 25
BARCODE_LENGTH = 20
MIN_BARCODE_Q25 = 15

# Primer classification
PRIMER_MAX_SHIFT = 4
PRIMER_MAX_MISMATCHES = 4
R2_PRIMER_START = 42
VALID_16S_R1_STARTS = tuple(range(10))
# 2026-12-03: Locate the R2 linker separately from the 16S-R primer.
# Reason: the linker gives barcode length for QC only; 16S cores are anchored to the primer ends.
R2_LINKER_SEQUENCE = "TCCATCTCATCCCTGCGTGTCA"
R2_LINKER_MAX_INDEL = 2

# Barcode clustering and taxonomy filtering
BARCODE_MAX_SHIFT = 1
MIN_16S_READS = 5
MAX_TAXONOMY_CONTAMINATION = 0.1
DEFAULT_MIN_CELLS_PER_TAXON = 10

# Taxonomy MLE
MLE_P_MATCH = 0.90
MLE_P_NONE = 0.09
MLE_P_ERROR = 0.01
MLE_ALPHA_PRIOR = 1.0
MLE_BETA_PRIOR = 9.0
MLE_MIN_CONFIDENCE = 0.95
MLE_MIN_NOISE_READS = 2
MLE_NOISE_CUTOFF_RATIO = 0.05

# ASV analysis
ASV_MAX_DISTANCE = 3
ASV_MAX_SHIFT = 3
ASV_MIN_READS = 5
ASV_MIXED_RATIO_THRESHOLD = 0.10
ASV_R1_START = 30
ASV_R1_END = 120
ASV_R2_START = 70
ASV_R2_END = 120
ASV_TAXONOMY_CONFLICT_MIN_CELLS = 10
ASV_TAXONOMY_CONFLICT_DOMINANCE = 0.99
# 2026-09-21: Define final ASV support independently of dataset size.
# Reason: final reporting should exclude both rare absolute and rare relative ASVs.
ASV_FINAL_MIN_CELL_FRACTION = 0.005
ASV_FINAL_MIN_CELL_COUNT = 10

# Target background filtering and reconstructed target sequences
TARGET_BACKGROUND_ALPHA = 0.05
TARGET_SEQUENCE_ALPHA = 0.05
TARGET_SEQUENCE_MAX_SHIFT = 2
TARGET_SEQUENCE_MAX_MISMATCHES = 0
TARGET_R1_START = 30
TARGET_R1_END = 120
TARGET_R2_START = 70
TARGET_R2_END = 120

# 2026-12-10: OTU cell typing (default) - 97% VSEARCH OTUs, Layer-1 cell QC, GreenGenes2 naming.
# Reason: replaces exact ASVs + Kraken2/MLE cell filtering; ASV mode stays available via --typing-method asv.
DEFAULT_TYPING_METHOD = "otu"
OTU_IDENTITY = 0.97                   # vsearch --id for clustering and read-to-OTU mapping
OTU_BUILD_MIN_16S_READS = 5           # barcodes with MORE than this many 16S reads define the OTUs
OTU_BUILD_MIN_UNIQUE_SIZE = 2         # singleton cores are not used to define OTUs
OTU_MAP_MAXACCEPTS = 8
OTU_MAP_MAXREJECTS = 64
# Layer-1 cell QC
OTU_MIN_CONCORDANT_READS = 3          # >= 3 16S reads, all assigned to one OTU (100% concordance)
OTU_MIN_TOTAL_BARCODE_READS = 10      # 16S + target + unclassified reads must be MORE than this
# Unclassified-read check: a cell fails when any unclassified 16S read carries >= OTU_UNCLASSIFIED_OTHER_KMERS
# 21-mers specific to another main OTU.
OTU_UNCLASSIFIED_KMER = 21
OTU_UNCLASSIFIED_MIN_16S_KMERS = 10
OTU_UNCLASSIFIED_OTHER_KMERS = 25
OTU_UNCLASSIFIED_REF_MIN_READS = 10
OTU_UNCLASSIFIED_REF_MIN_CELLS = 8
OTU_UNCLASSIFIED_MAX_REF_OTUS = 8
OTU_UNCLASSIFIED_REF_CELLS = 400
OTU_UNCLASSIFIED_REF_READS_PER_CELL = 10
OTU_UNCLASSIFIED_SPECIFIC_FRACTION = 0.30
OTU_UNCLASSIFIED_ABSENT_FRACTION = 0.02
OTU_UNCLASSIFIED_SEED = 1
# GreenGenes2 naming of OTU centroids (R1 and R2 cores matched separately; genus-level consensus)
OTU_TAXONOMY_MIN_IDENTITY = 0.94
OTU_TAXONOMY_MAXHITS = 2000
# 2026-12-10: Final abundance rule in OTU mode: >= ASV_FINAL_MIN_CELL_COUNT cells, no minimum cell fraction.
# Reason: user decision to keep small real populations (Lacticaseibacillus, 0.39% of cells at 3% spike-in);
# 97% OTUs do not fragment like exact ASVs. In the Dec 2 libraries this adds only that population.
OTU_FINAL_MIN_CELL_FRACTION = 0.0
