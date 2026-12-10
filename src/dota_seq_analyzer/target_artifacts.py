#!/usr/bin/env python3
"""Linker-junction artifact filter for target (ARG) reads.

2026-12-10: Added; applied in create_ID_packets.py before target reads are counted (ASV and OTU modes).
Reason: in the Dec 2 PE300 libraries, 99% of reads assigned to TEM (and ~30 mecA reads) were short products made
only of primer and barcode-linker sequence: R1 = primer-like start + reverse-complemented linker, R2 = barcode,
linker, reverse primer, then linker again, with no gene sequence. Both primer sites pass primer matching, so they
were counted as target reads. Real target reads never carry linker sequence next to BOTH primers.

Rule (a read already assigned to a target gene is an artifact only if both hold):
  - R1: the linker key GCAGGGATGAGATG (reverse complement of linker bases 7-20) within the first
        len(forward primer) + max_shift + 20 + 14 bases, with <= 1 mismatch;
  - R2: the linker key CATCCCTGCGTGTC (linker bases 8-21) starting within max_shift of the end of the reverse
        primer and at most 20 bases past it, with <= 1 mismatch.
Artifact reads are moved to the unclassified read category (not deleted), so read totals are unchanged.
Validated on spike-in15 (step10_primer_edits/validate_final_rule.py): 1,069/1,079 TEM and 32/32 mecA artifact
reads flagged; 0 of ~532,000 AmpC, AAC(6')-Ib, CTX-M, OXA-1-like and SHV reads flagged.
"""
from algorithm_config import R2_LINKER_SEQUENCE

_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def _reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


R1_LINKER_KEY = _reverse_complement(R2_LINKER_SEQUENCE)[6:20]   # GCAGGGATGAGATG
R2_LINKER_KEY = R2_LINKER_SEQUENCE[7:21]                         # CATCCCTGCGTGTC
WINDOW_EXTRA = 20
KEY_MAX_MISMATCHES = 1


def _contains_key(window: str, key: str, max_mm: int = KEY_MAX_MISMATCHES) -> bool:
    n = len(key)
    for start in range(len(window) - n + 1):
        mismatches = 0
        for a, b in zip(window[start:start + n], key):
            if a != b:
                mismatches += 1
                if mismatches > max_mm:
                    break
        if mismatches <= max_mm:
            return True
    return False


def is_linker_junction_artifact(r1: str, r2: str, fwd_primer: str, rev_primer: str,
                                max_shift: int, r2_primer_start: int) -> bool:
    """True when linker sequence sits directly next to both primers (no target insert)."""
    r1_end = len(fwd_primer) + max_shift + WINDOW_EXTRA + len(R1_LINKER_KEY)
    r2_from = max(0, r2_primer_start + len(rev_primer) - max_shift)
    r2_to = r2_primer_start + len(rev_primer) + max_shift + WINDOW_EXTRA + len(R2_LINKER_KEY)
    return (_contains_key(r1[:r1_end].upper(), R1_LINKER_KEY)
            and _contains_key(r2[r2_from:r2_to].upper(), R2_LINKER_KEY))


def target_primers(gene, primer_records):
    """Forward and reverse primer of a one-hot target gene vector (primer_records[0] is 16S)."""
    fwd, rev, _ = primer_records[gene.index(1) + 1]
    return fwd.strip().upper(), rev.strip().upper()
