#!/usr/bin/env python3
from typing import Optional, Tuple
import sys
# 2026-08-28: Exit non-zero when a required stage input is missing.
# Reason: the public CLI uses subprocess check=True to stop failed stages.
from helper_functions import (
    open_maybe_gzip, ensure_output_directories, SIXTEEN_S_MANIFEST_COLUMNS,
)
from algorithm_config import (
    PRIMER_MAX_MISMATCHES, PRIMER_MAX_SHIFT, R2_PRIMER_START,
    VALID_16S_R1_STARTS, R2_LINKER_SEQUENCE, R2_LINKER_MAX_INDEL,
)
import argparse
import multiprocessing
import os

EXTRACTION_CHUNK_SIZE = 2048
_16S_WORKER_CONFIG = None
# 2026-09-08: Valid starts are shared with run metadata through algorithm_config.

def determine_16s_primers(primers_filename: str) -> Tuple[str, str]:
    """Obtain the R1 & R2 primers for the 16s gene"""
    
    with open(primers_filename, 'r') as primers_file:
        for line in primers_file:
            line = line.strip("\n").split(",")
            if line[0] == "16s":
                return line[1], line[2]
    return None

def bounded_edit_distance(pattern: str, text: str, max_edits: int) -> int:
    """
    Calculate Levenshtein edit distance, stopping early once the distance
    must exceed `max_edits`.

    Optimized version:
    1. Keeps the same edit-distance logic.
    2. Avoids repeated min() calls.
    3. Avoids repeated list.append() calls by preallocating the current row.
    """
    plen = len(pattern)
    tlen = len(text)

    # If the length difference alone already exceeds the allowed edits,
    # the edit distance cannot pass.
    if abs(plen - tlen) > max_edits:
        return max_edits + 1

    previous = list(range(tlen + 1))

    for i, pattern_base in enumerate(pattern, start=1):
        current = [0] * (tlen + 1)
        current[0] = i
        row_min = i

        for j, text_base in enumerate(text, start=1):
            substitution_cost = 0 if pattern_base == text_base else 1

            deletion = previous[j] + 1
            insertion = current[j - 1] + 1
            substitution = previous[j - 1] + substitution_cost

            best = deletion
            if insertion < best:
                best = insertion
            if substitution < best:
                best = substitution

            current[j] = best

            if best < row_min:
                row_min = best

        if row_min > max_edits:
            return max_edits + 1

        previous = current

    return previous[tlen]

def check_primer_match_seq(
    seq: str, primer: str,
    max_shift: int, max_mm: int,
    centre: int = 0,
    max_indel: Optional[int] = None
) -> bool:
    """
    Check whether primer matches seq near the expected centre position.

    Find the best gapped match of `primer` in `seq` with:
      - primer aligned within `max_shift` positions of `centre`,
      - up to `max_mm` total edits (mismatches + insertions + deletions),
      - up to `max_indel` bases of length difference in the local window.

    Optimization:
    - if primer_fragment and seq_window have the same length,
      use mismatch counting instead of edit-distance DP.

    Returns True if there exists an alignment (where shift <= max shift), such that edit distance <= max_mm
    This indicates that the sequence does indeed contain the primer.
    If no alignment has edit distance <= max_mm, returns False.
    """
    seq = seq.strip().upper()
    primer = primer.strip().upper()

    slen = len(seq)
    plen = len(primer)

    if slen == 0 or plen == 0:
        return False

    if max_indel is None:
        max_indel = min(max_mm, 2)

    for shift in range(centre - max_shift, centre + max_shift + 1):

        if shift >= centre:
            seq_index_start = shift
            primer_index_start = 0
        else:
            seq_index_start = centre
            primer_index_start = abs(shift - centre)

        if seq_index_start < 0 or seq_index_start >= slen or primer_index_start >= plen:
            continue

        primer_fragment = primer[primer_index_start:]
        fragment_len = len(primer_fragment)

        min_window_len = max(1, fragment_len - max_indel)
        max_window_len = min(slen - seq_index_start, fragment_len + max_indel)

        if min_window_len > max_window_len:
            continue

        for window_len in range(min_window_len, max_window_len + 1):
            seq_window = seq[seq_index_start:seq_index_start + window_len]

            # Safety check: if Python slicing produced a shorter window,
            # skip it instead of comparing an unintended shorter sequence.
            if len(seq_window) != window_len:
                continue

            # Same length: Levenshtein distance equals mismatch count.
            # This avoids expensive DP but preserves the result.
            if fragment_len == window_len:
                mm = 0
                for a, b in zip(primer_fragment, seq_window):
                    if a != b:
                        mm += 1
                        if mm > max_mm:
                            break

                if mm <= max_mm:
                    return True

                continue

            # Different length: keep indel-aware edit distance.
            if bounded_edit_distance(primer_fragment, seq_window, max_mm) <= max_mm:
                return True

    return False


def _primer_distance_at_start(
    seq: str, primer: str, start: int, max_mm: int,
    max_indel: Optional[int] = None,
) -> Optional[int]:
    """Return the best accepted primer edit distance at one exact R1 start."""
    seq = seq.strip().upper()
    primer = primer.strip().upper()
    if not seq or not primer or start < 0 or start >= len(seq):
        return None
    if max_indel is None:
        max_indel = min(max_mm, 2)

    min_window_len = max(1, len(primer) - max_indel)
    max_window_len = min(len(seq) - start, len(primer) + max_indel)
    best = None
    for window_len in range(min_window_len, max_window_len + 1):
        distance = bounded_edit_distance(
            primer, seq[start:start + window_len], max_mm)
        if distance <= max_mm and (best is None or distance < best):
            best = distance
    return best


def find_16s_r1_primer_start(
    seq: str, primer: str, max_mm: int,
    valid_starts=VALID_16S_R1_STARTS,
) -> Optional[int]:
    """Find the best 16S-F start among the supported stagger positions."""
    # 2026-09-08: Score every valid design and select the lowest-edit match.
    # Reason: a boolean first hit cannot recover the coordinate needed downstream.
    candidates = []
    for order, start in enumerate(valid_starts):
        distance = _primer_distance_at_start(seq, primer, start, max_mm)
        if distance is not None:
            candidates.append((distance, order, start))
    if not candidates:
        return None
    return min(candidates)[2]


# 2026-12-03: Keep the coordinates of the accepted 16S primer alignments.
# Reason: ASV cores are anchored to the primer ends; acceptance uses the same candidates and edit limits as before.
def locate_16s_r1_primer_end(
    seq: str, primer: str, start: int, max_mm: int,
    max_indel: Optional[int] = None,
) -> Optional[Tuple[int, int]]:
    """Return (end, edits) of the best accepted 16S-F window at one R1 start.

    The candidate windows and scoring are those of _primer_distance_at_start.
    Ties are broken by the window length closest to the primer length.
    """
    seq = seq.strip().upper()
    primer = primer.strip().upper()
    if not seq or not primer or start < 0 or start >= len(seq):
        return None
    if max_indel is None:
        max_indel = min(max_mm, 2)
    best = None
    for window_len in range(max(1, len(primer) - max_indel),
                            min(len(seq) - start, len(primer) + max_indel) + 1):
        distance = bounded_edit_distance(
            primer, seq[start:start + window_len], max_mm)
        if distance <= max_mm:
            key = (distance, abs(window_len - len(primer)))
            if best is None or key < best[0]:
                best = (key, start + window_len, distance)
    return None if best is None else (best[1], best[2])


def locate_primer_match(
    seq: str, primer: str,
    max_shift: int, max_mm: int,
    centre: int = 0,
    max_indel: Optional[int] = None,
) -> Optional[Tuple[int, int, int]]:
    """Return (start, end, edits) of the best primer alignment near `centre`.

    Enumerates exactly the candidate alignments of check_primer_match_seq, so a
    result is returned if and only if check_primer_match_seq returns True.
    Best = fewest edits; ties -> end closest to centre + len(primer), then the
    smallest shift. For a 5'-clipped primer the start is extrapolated.
    """
    seq = seq.strip().upper()
    primer = primer.strip().upper()
    slen = len(seq)
    plen = len(primer)
    if slen == 0 or plen == 0:
        return None
    if max_indel is None:
        max_indel = min(max_mm, 2)
    expected_end = centre + plen
    best = None
    for shift in range(centre - max_shift, centre + max_shift + 1):
        if shift >= centre:
            seq_index_start = shift
            primer_index_start = 0
        else:
            seq_index_start = centre
            primer_index_start = abs(shift - centre)
        if seq_index_start < 0 or seq_index_start >= slen or primer_index_start >= plen:
            continue
        primer_fragment = primer[primer_index_start:]
        fragment_len = len(primer_fragment)
        min_window_len = max(1, fragment_len - max_indel)
        max_window_len = min(slen - seq_index_start, fragment_len + max_indel)
        for window_len in range(min_window_len, max_window_len + 1):
            seq_window = seq[seq_index_start:seq_index_start + window_len]
            if len(seq_window) != window_len:
                continue
            if fragment_len == window_len:
                distance = sum(a != b for a, b in zip(primer_fragment, seq_window))
            else:
                distance = bounded_edit_distance(primer_fragment, seq_window, max_mm)
            if distance <= max_mm:
                end = seq_index_start + window_len
                key = (distance, abs(end - expected_end), abs(shift - centre))
                if best is None or key < best[0]:
                    best = (key, seq_index_start - primer_index_start, end, distance)
    return None if best is None else (best[1], best[2], best[3])


def locate_r2_linker(
    seq: str, primer_start: int,
    linker: str = R2_LINKER_SEQUENCE, max_indel: int = R2_LINKER_MAX_INDEL,
) -> Tuple[Optional[int], Optional[int]]:
    """Return (barcode_length, edits) of the linker ending at the 16S-R primer start."""
    seq = seq.strip().upper()
    best = None
    for window_len in range(len(linker) - max_indel, len(linker) + max_indel + 1):
        start = primer_start - window_len
        if start < 0:
            continue
        distance = bounded_edit_distance(linker, seq[start:primer_start], len(linker))
        key = (distance, abs(window_len - len(linker)))
        if best is None or key < best[0]:
            best = (key, start, distance)
    return (None, None) if best is None else (best[1], best[2])


def locate_16s_primers(
    f_seq: str, r_seq: str, fwd_primer: str, rev_primer: str,
    max_shift: int, max_mm: int, primer_start_num: int,
) -> Optional[Tuple]:
    """Return the manifest coordinates of an accepted 16S read pair, else None.

    (r1_primer_start, r1_primer_end, r2_primer_start, r2_primer_end,
     r2_barcode_length, r2_linker_edits)
    """
    r1_primer_start = find_16s_r1_primer_start(f_seq, fwd_primer, max_mm)
    if r1_primer_start is None:
        return None
    r2_primer = locate_primer_match(
        r_seq, rev_primer, max_shift, max_mm, primer_start_num)
    if r2_primer is None:
        return None
    r1_primer = locate_16s_r1_primer_end(f_seq, fwd_primer, r1_primer_start, max_mm)
    if r1_primer is None:
        raise ValueError("Accepted 16S-F start has no accepted primer window")
    barcode_length, linker_edits = locate_r2_linker(r_seq, r2_primer[0])
    return (r1_primer_start, r1_primer[0], r2_primer[0], r2_primer[1],
            barcode_length, linker_edits)


def _initialize_16s_worker(fwd_primer, rev_primer, max_shift, max_mm, primer_start_num):
    """Initialize invariant 16S matching data once per worker process."""
    global _16S_WORKER_CONFIG
    _16S_WORKER_CONFIG = (fwd_primer, rev_primer, max_shift, max_mm, primer_start_num)


def _classify_16s_chunk(records):
    """Classify one ordered chunk without writing output files."""
    fwd_primer, rev_primer, max_shift, max_mm, primer_start_num = _16S_WORKER_CONFIG
    primer_coordinates = []
    for _, _, _, f_seq, r_seq, _, _ in records:
        primer_coordinates.append(locate_16s_primers(
            f_seq, r_seq, fwd_primer, rev_primer, max_shift, max_mm, primer_start_num))
    return records, primer_coordinates


def _read_16s_chunk(r1, r2, chunk_size, first_index):
    """Read contiguous paired FASTQ records while preserving input order."""
    records = []
    for _ in range(chunk_size):
        f_line = r1.readline()
        r_line = r2.readline()
        if f_line == "" or r_line == "":
            break

        id_f = f_line.strip()
        id_r = r_line.strip()
        assert id_f.split(" ")[0] == id_r.split(" ")[0]  # IDs should match
        f_seq = r1.readline().strip()
        r_seq = r2.readline().strip()
        for _ in range(2):
            f_quality = r1.readline().strip()
            r_quality = r2.readline().strip()
        records.append((first_index + len(records), id_f, id_r, f_seq, r_seq, f_quality, r_quality))
    return records


def _write_16s_record(record, primer_coordinates, fwd_primer, rev_primer, primer_start_num,
                      only_16s_r1, only_16s_r2, kraken_only_16s_r1, kraken_only_16s_r2,
                      manifest):
    """Write one already-classified record using the existing output format."""
    if primer_coordinates is None:
        return
    primer_start = primer_coordinates[0]
    read_index, id_f, id_r, f_seq, r_seq, f_quality, r_quality = record
    only_16s_r1.write(f"{id_f}\n{f_seq}\n+\n{f_quality}\n")
    only_16s_r2.write(f"{id_r}\n{r_seq}\n+\n{r_quality}\n")
    trim_start = primer_start + len(fwd_primer)
    trimmed_f_seq = f_seq[trim_start:]
    trimmed_r_seq = r_seq[(primer_start_num + len(rev_primer)):]
    trimmed_f_quality = f_quality[trim_start:]
    trimmed_r_quality = r_quality[(primer_start_num + len(rev_primer)):]
    kraken_only_16s_r1.write(f"{id_f}\n{trimmed_f_seq}\n+\n{trimmed_f_quality}\n")
    kraken_only_16s_r2.write(f"{id_r}\n{trimmed_r_seq}\n+\n{trimmed_r_quality}\n")
    read_id = id_f.split(" ")[0].lstrip("@")
    values = (read_index, read_id) + tuple(
        "NA" if value is None else value for value in primer_coordinates)
    manifest.write("\t".join(map(str, values)) + "\n")


def _create_16s_only_fastq_parallel(
    r1_filename, r2_filename, only_16s_r1_filename, only_16s_r2_filename,
    kraken_only_16s_r1_filename, kraken_only_16s_r2_filename,
    manifest_filename, fwd_primer, rev_primer, max_shift, max_mm,
    primer_start_num, analysis_workers
):
    """Classify read chunks in workers; keep all output writing in the parent."""
    with open_maybe_gzip(r1_filename, "rt") as r1, \
         open_maybe_gzip(r2_filename, "rt") as r2, \
         open(only_16s_r1_filename, "w") as only_16s_r1, \
         open(only_16s_r2_filename, "w") as only_16s_r2, \
         open(kraken_only_16s_r1_filename, "w") as kraken_only_16s_r1, \
         open(kraken_only_16s_r2_filename, "w") as kraken_only_16s_r2, \
         open(manifest_filename, "w") as manifest:
        manifest.write("\t".join(SIXTEEN_S_MANIFEST_COLUMNS) + "\n")
        def chunks():
            first_index = 0
            while True:
                records = _read_16s_chunk(r1, r2, EXTRACTION_CHUNK_SIZE, first_index)
                if not records:
                    return
                yield records
                first_index += len(records)

        with multiprocessing.Pool(
            processes=analysis_workers,
            initializer=_initialize_16s_worker,
            initargs=(fwd_primer, rev_primer, max_shift, max_mm, primer_start_num),
        ) as pool:
            processed = 0
            for records, primer_coordinates in pool.imap(_classify_16s_chunk, chunks()):
                for record, coordinates in zip(records, primer_coordinates):
                    _write_16s_record(
                        record, coordinates, fwd_primer, rev_primer, primer_start_num,
                        only_16s_r1, only_16s_r2, kraken_only_16s_r1, kraken_only_16s_r2,
                        manifest,
                    )
                processed += len(records)
                if processed % 1000 == 0:
                    print(f"Processed {processed//1000},000 reads")


def create_16s_only_fastq(
    r1_filename: str, r2_filename: str,
    only_16s_r1_filename: str, only_16s_r2_filename: str,
    kraken_only_16s_r1_filename: str, kraken_only_16s_r2_filename: str,
    manifest_filename: str, primers_filename: str,
    max_shift: int, max_mm: int,
    primer_start_num: int = 42,
    analysis_workers: int = 1,
):
    """
    Extract reads whose fwd & rev sequences both contain 16s primers.
    Write these 16s reads to fwd & rev fastq files, 
    with primers, barcodes, & overlap regions trimmed off - 
    this will be used for Kraken 16s taxonomic classification.
    Also write these 16s reads to other fwd & rev fastq files, without trimming - 
    this will be used for all other downstream processing, 
    where knowing the primers & barcodes is important.
    """

    # determine forward & reverse 16s primers, by parsing through primers file
    fwd_primer, rev_primer = determine_16s_primers(primers_filename)

    if analysis_workers < 1:
        raise ValueError("analysis_workers must be at least 1")
    # 2026-09-04: Parallelize only independent 16S primer decisions in chunks.
    # Reason: reuse the existing analysis worker setting without changing matching semantics.
    if analysis_workers > 1:
        return _create_16s_only_fastq_parallel(
            r1_filename, r2_filename, only_16s_r1_filename, only_16s_r2_filename,
            kraken_only_16s_r1_filename, kraken_only_16s_r2_filename,
            manifest_filename, fwd_primer, rev_primer, max_shift, max_mm,
            primer_start_num, analysis_workers,
        )

    # open files, both original (to read from) and new (to write to)
    with open_maybe_gzip(r1_filename, "rt") as r1, \
    open_maybe_gzip(r2_filename, "rt") as r2, \
    open(only_16s_r1_filename, "w") as only_16s_r1, \
    open(only_16s_r2_filename, "w") as only_16s_r2, \
    open(kraken_only_16s_r1_filename, "w") as kraken_only_16s_r1, \
    open(kraken_only_16s_r2_filename, "w") as kraken_only_16s_r2, \
    open(manifest_filename, "w") as manifest:

        manifest.write("\t".join(SIXTEEN_S_MANIFEST_COLUMNS) + "\n")
        # read in the read_ID line
        i = 0
        f_line = r1.readline()
        r_line = r2.readline()

        while (f_line != "") and (r_line != ""):

            id_f = f_line.strip()
            id_r = r_line.strip()
            assert id_f.split(" ")[0] == id_r.split(" ")[0]  # IDs should match

            f_seq = r1.readline().strip()
            r_seq = r2.readline().strip()

            for _ in range(2):
                f_quality = r1.readline().strip()
                r_quality = r2.readline().strip()

            # note that 16s primers must be present in both R1 and R2 reads
            primer_coordinates = locate_16s_primers(
                f_seq, r_seq, fwd_primer, rev_primer, max_shift, max_mm, primer_start_num)
            if primer_coordinates is not None:
                record = (i, id_f, id_r, f_seq, r_seq, f_quality, r_quality)
                _write_16s_record(
                    record, primer_coordinates, fwd_primer, rev_primer, primer_start_num,
                    only_16s_r1, only_16s_r2, kraken_only_16s_r1,
                    kraken_only_16s_r2, manifest,
                )

            # prepare for next read
            f_line = r1.readline()
            r_line = r2.readline()

            i += 1
            if i % 1000 == 0:
                print(f"Processed {i//1000},000 reads")

            
def main():
    parser = argparse.ArgumentParser()

    # take input parameters
    # 2026-08-10: Expose all paired-read CLI inputs as R1 and R2.
    # Reason: users provide sequencing reads as R1/R2 files.
    parser.add_argument("--r1_fastq", type=str, required=True)
    parser.add_argument("--r2_fastq", type=str, required=True)
    parser.add_argument("--primers_filename", type=str, required=True)
    # 2026-08-10: Route generated read files to the temporary-output directory by default.
    # Reason: intermediate FASTQ files should not clutter the result root.
    parser.add_argument("--r1_only_16s_fastq", type=str, default="tmp/only_16s_R1.fastq")
    parser.add_argument("--r2_only_16s_fastq", type=str, default="tmp/only_16s_R2.fastq")
    parser.add_argument("--kraken_r1_only_16s_fastq", type=str, default="tmp/kraken_R1.fastq")
    parser.add_argument("--kraken_r2_only_16s_fastq", type=str, default="tmp/kraken_R2.fastq")
    parser.add_argument("--r1_16s_manifest", type=str, default="tmp/16s_r1_primer_starts.tsv")
    parser.add_argument("--max_shift_primer", type=int, default=PRIMER_MAX_SHIFT)
    parser.add_argument("--max_mm_primer", type=int, default=PRIMER_MAX_MISMATCHES)
    parser.add_argument("--primer_start_num", type=int, default=R2_PRIMER_START)
    parser.add_argument("-@", "--threads", dest="analysis_workers", type=int, default=1, metavar="INT")

    args = parser.parse_args()

    # 2026-08-10: Materialize the organized output directories before writing files.
    # Reason: default tmp paths must work in a new result directory.
    ensure_output_directories(
        args.r1_only_16s_fastq, args.r2_only_16s_fastq,
        args.kraken_r1_only_16s_fastq, args.kraken_r2_only_16s_fastq,
        args.r1_16s_manifest)
    
    # make sure input file paths exist
    if not os.path.exists(args.r1_fastq):
        print(f"❌ Error: input file not found: {args.r1_fastq}")
        sys.exit(1)
    if not os.path.exists(args.r2_fastq):
        print(f"❌ Error: input file not found: {args.r2_fastq}")
        sys.exit(1)
    if not os.path.exists(args.primers_filename):
        print(f"❌ Error: input file not found: {args.primers_filename}")
        sys.exit(1)

    create_16s_only_fastq(
        args.r1_fastq, args.r2_fastq,
        args.r1_only_16s_fastq, args.r2_only_16s_fastq,
        args.kraken_r1_only_16s_fastq, args.kraken_r2_only_16s_fastq,
        args.r1_16s_manifest, args.primers_filename, args.max_shift_primer,
        args.max_mm_primer, args.primer_start_num, args.analysis_workers)

if __name__ == "__main__":
    main()
