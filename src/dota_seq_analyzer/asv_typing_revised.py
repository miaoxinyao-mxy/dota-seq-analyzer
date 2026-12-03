#!/usr/bin/env python3
import sys
import re
import json
import pandas as pd
from collections import defaultdict, Counter
from typing import List, Dict
from helper_functions import (
    get_arg_names, ensure_output_directories, parse_16s_manifest_header,
)
from extract_16s_reads import (
    determine_16s_primers, locate_16s_r1_primer_end, locate_primer_match,
)
from algorithm_config import (
    PRIMER_MAX_MISMATCHES, PRIMER_MAX_SHIFT, R2_PRIMER_START,
    ASV_MAX_DISTANCE as MAX_DISTANCE, ASV_MAX_SHIFT as MAX_SHIFT,
    ASV_MIN_READS as MIN_READS,
    ASV_MIXED_RATIO_THRESHOLD as MIXED_RATIO_THRESHOLD,
    ASV_R1_START as R1_START, ASV_R1_END as R1_END,
    ASV_R2_START as R2_START, ASV_R2_END as R2_END,
    ASV_TAXONOMY_CONFLICT_MIN_CELLS,
    ASV_TAXONOMY_CONFLICT_DOMINANCE,
)
import os
import argparse
# 2026-08-28: Exit non-zero when a required stage input is missing.
# Reason: the public CLI uses subprocess check=True to stop failed stages.

# Algorithm constants are imported from algorithm_config so runtime metadata and
# the implementation always use the same effective values.


def semi_global_distance(a, b, max_shift=2):
    """
    Calculates the minimum mismatch distance between two sequences allowing 
    a sliding window shift to adjust for potential sequencing indels/offsets.
    """
    best = 999999
    for shift in range(-max_shift, max_shift + 1):
        if shift >= 0:
            a_sub = a[shift:]
            b_sub = b[:len(a_sub)]
        else:
            b_sub = b[-shift:]
            a_sub = a[:len(b_sub)]

        n = min(len(a_sub), len(b_sub))
        if n == 0:
            continue

        a_sub = a_sub[:n]
        b_sub = b_sub[:n]

        mismatches = sum(x != y for x, y in zip(a_sub, b_sub))
        best = min(best, mismatches)
    return best

def paired_semi_global_distance(a, b, max_shift=2):
    """Compare paired R1|R2 cores while allowing each read its own shift."""
    a_r1, a_r2 = a.split("|", 1)
    b_r1, b_r2 = b.split("|", 1)
    # 2026-08-28: Compare R1 and R2 independently instead of sharing one shift.
    # Reason: each read can have a valid indexing/length shift independent of its mate.
    return max(
        semi_global_distance(a_r1, b_r1, max_shift=max_shift),
        semi_global_distance(a_r2, b_r2, max_shift=max_shift),
    )

def within_cluster_boundary(candidate_seqs, new_seq, max_dist=2):
    """
    Check whether adding new_seq keeps the whole cluster boundary <= max_dist.
    """
    for old_seq in candidate_seqs:
        d = paired_semi_global_distance(new_seq, old_seq, max_shift=MAX_SHIFT)
        if d > max_dist:
            return False, d
    return True, max_dist


def read_final_barcodes(barcode_summary_tsv_filename: str) -> List[str]:
    """Returns all barcodes from the filtered barcode summary tsv table"""
    
    df = pd.read_csv(barcode_summary_tsv_filename, sep="\t", index_col = "Barcode")
    return df.index.to_list()


def read_b_with_ids(b_with_ids_filename: str) -> Dict[str, List[str]]:
    """Maps each cell barcode to its corresponding 16s sequencing Read IDs."""

    bc_to_ids = {}

    with open(b_with_ids_filename, 'r') as b_with_ids_file:
        for line in b_with_ids_file:
            # parse barcode line
            bc, ids = line.strip("\n").split(": ")
            _16s_ids = ids.split(" | ")[0].split(", ")

            # 2026-08-27: Normalize and remove empty read IDs in one pass.
            # Reason: the previous exact-string removals missed tabs and other whitespace-only IDs.
            _16s_ids = [read_id.strip() for read_id in _16s_ids if read_id.strip()]

            # add to bc_to_ids dict
            bc_to_ids[bc] = _16s_ids
            
    return bc_to_ids


def read_16s_revised(fwd_16s_fastq: str, rev_16s_fastq: str) -> Dict[str, List[str]]:
    """Read in the sequences for all 16s reads"""
    _16s_reads = {}

    with open(fwd_16s_fastq, 'r') as fwd_file, open(rev_16s_fastq, 'r') as rev_file:
        # reading in and parsing fastq files
        f_line = fwd_file.readline()
        r_line = rev_file.readline()
        # 2026-08-27: Track the current FASTQ record for mismatch diagnostics.
        # Reason: the previous error message referenced undefined variable i.
        line_num = 1

        while (f_line != "") and (r_line != ""):
            id_f = f_line.strip().split(" ")[0].strip("@")
            id_r = r_line.strip().split(" ")[0].strip("@")
            assert id_f == id_r, f"R1/R2 read ID mismatch near FASTQ line {line_num}"
            f_seq = fwd_file.readline().strip()
            r_seq = rev_file.readline().strip()
            
            # main functionality: add to _16s_reads dict
            _16s_reads[id_f] = [f_seq, r_seq]

            # prepare for next read, accounting for 4-line fastq format
            for _ in range(3):
                f_line = fwd_file.readline()
                r_line = rev_file.readline()
            line_num += 4

    return _16s_reads
    

# 2026-12-03: Anchor 16S cores to the primer ends recorded upstream.
# Reason: fixed read coordinates split one sequence into shifted ASVs when a barcode is 19/21 nt or a
# primer/linker carries an indel. Core regions and lengths are unchanged (R1 90 nt, R2 50 nt).
def read_16s_manifest(manifest_filename: str) -> Dict[str, tuple]:
    """Load (r1_primer_start, r1_primer_end, r2_primer_end) per accepted 16S read ID.

    Legacy start-only manifests give None for both primer ends; conduct_asv_typing
    then locates them from the reads with the upstream primer matcher.
    """
    primers = {}
    with open(manifest_filename, "r") as manifest:
        columns = parse_16s_manifest_header(manifest.readline())
        index = {name: i for i, name in enumerate(columns)}
        legacy = "r1_primer_end" not in index
        for line in manifest:
            values = line.rstrip("\n").split("\t")
            if len(values) != len(columns):
                raise ValueError(f"Invalid 16S manifest row: {line.rstrip()!r}")
            r1_primer_start = int(values[index["r1_primer_start"]])
            if legacy:
                primers[values[1]] = (r1_primer_start, None, None)
            else:
                primers[values[1]] = (
                    r1_primer_start,
                    int(values[index["r1_primer_end"]]),
                    int(values[index["r2_primer_end"]]),
                )
    return primers


def core_offsets(fwd_primer: str, rev_primer: str):
    """Distances from the 16S-F and 16S-R primer ends to the configured core starts."""
    r1_offset = R1_START - len(fwd_primer)
    r2_offset = R2_START - (R2_PRIMER_START + len(rev_primer))
    if r1_offset < 0 or r2_offset < 0:
        raise ValueError("ASV core starts must lie after the 16S primers")
    return r1_offset, r2_offset


def locate_16s_primer_ends(r1, r2, r1_primer_start, fwd_primer, rev_primer):
    """Primer ends for a legacy manifest row, using the upstream primer matcher."""
    r1_primer = locate_16s_r1_primer_end(
        r1, fwd_primer, r1_primer_start, PRIMER_MAX_MISMATCHES)
    r2_primer = locate_primer_match(
        r2, rev_primer, PRIMER_MAX_SHIFT, PRIMER_MAX_MISMATCHES, R2_PRIMER_START)
    if r1_primer is None or r2_primer is None:
        return None
    return r1_primer[0], r2_primer[1]


def extract_core(r1, r2, r1_core_start, r2_core_start):
    """Slices and concatenates the hypervariable core regions from R1 and R2."""
    r1_end = r1_core_start + (R1_END - R1_START)
    r2_end = r2_core_start + (R2_END - R2_START)
    if len(r1) < r1_end or len(r2) < r2_end:
        return None
    return r1[r1_core_start:r1_end] + "|" + r2[r2_core_start:r2_end]


# =====================================================================
# CORE ALGORITHM: GRADIENT THREE-TIER CLASSIFICATION ENGINE
# =====================================================================
def summarize_barcode(core_counter):
    """
    Performs single-cell de-multiplexing and quality control using a centered 
    dominant ASV topology. Handles intragenomic heterogeneity (<=2bp) and filters 
    ambient contamination via a progressive bio-physical ratio matrix.
    """
    reads_used = sum(core_counter.values())

    if reads_used == 0:
        return {
            "reads_used": 0, "raw_unique": 0, "dominant_raw_count": 0,
            "coexisting_2bp_reads": 0, "final_count": 0, "max_observed_dist": 0,
            "secondary_reads": 0, "status": "no_usable_reads", "consensus_seq": "NA"
        }

    # 1. Lock onto the Absolute Dominant Sequence (The true biological center of the cell)
    dominant_seq, raw_dominant_count = core_counter.most_common(1)[0]
    
    # 2. Dynamic low-frequency noise gate (Filters 5% baseline sequencer cross-talk/errors)
    noise_threshold = max(2, int(reads_used * 0.05))

    final_count = raw_dominant_count
    coexisting_2bp_reads = 0
    max_observed_dist = 0
    cluster_seqs = [dominant_seq]
    
    # Tracks reads of distinct out-of-bounds (>2bp) secondary alleles that clear the noise gate
    total_unauthorized_secondary_reads = 0

    # 3. Topological Clustering and Sorting Matrix
    for seq, count in core_counter.most_common():
        if seq == dominant_seq:
            continue
            
        # Compute sliding distance to the single dominant hub
        d = paired_semi_global_distance(seq, dominant_seq, max_shift=MAX_SHIFT)
        
        if d <= MAX_DISTANCE:
            ok, boundary_d = within_cluster_boundary(
                cluster_seqs,
                seq,
                max_dist=MAX_DISTANCE
            )   

            if ok:
                final_count += count
                coexisting_2bp_reads += count
                cluster_seqs.append(seq)

                if d > max_observed_dist:
                    max_observed_dist = d
            else:
                if count >= noise_threshold:
                    total_unauthorized_secondary_reads += count
                    if boundary_d > max_observed_dist:
                        max_observed_dist = boundary_d
        else:
            if count >= noise_threshold:
                total_unauthorized_secondary_reads += count
                if d > max_observed_dist:
                    max_observed_dist = d

    # 4. Bio-Physical Ratio Classification (Three-Tier Resolution)
    total_valid_pool = final_count + total_unauthorized_secondary_reads
    secondary_ratio = total_unauthorized_secondary_reads / total_valid_pool if total_valid_pool > 0 else 0.0

    if reads_used < MIN_READS:
        status = "low_depth"
    elif total_unauthorized_secondary_reads == 0:
        # Perfectly pristine single cell with no external interference
        status = "single_ASV"
    elif secondary_ratio >= MIXED_RATIO_THRESHOLD:
        # High-abundance alien strain detected (>= 20%). Conclusive evidence of microfluidic doublet/multiplet.
        status = "mixed_ASV"
    else:
        # [THE MIDDLE GROUND]: Distinct ASV exists but represents < 20% of the droplet.
        # Categorized as an ambient DNA soup contamination or a rare structural copy number outlier.
        # Retained as a functional single cell while flagging the technical imperfection.
        status = "corrupted_single_ASV"

    final_fraction = final_count / reads_used if reads_used > 0 else 0.0

    return {
        "reads_used": reads_used,
        "raw_unique": len(core_counter),
        "dominant_raw_count": raw_dominant_count,
        "coexisting_2bp_reads": coexisting_2bp_reads,
        "final_count": final_count,
        "final_fraction": final_fraction,
        "max_observed_dist": max_observed_dist,
        "secondary_reads": total_unauthorized_secondary_reads,
        "status": status,
        "consensus_seq": dominant_seq
    }



# =====================================================================
# DOWNSTREAM REPORT DATA EXPANSION AND GENERATION
# =====================================================================
def conduct_asv_typing(
    barcode_summary_tsv_filename: str, b_with_ids_filename: str,
    fwd_16s_fastq: str, rev_16s_fastq: str, r1_16s_manifest: str,
    asv_barcode_summary_tsv_filename: str,
    candidate_asv_barcode_summary_tsv_filename: str,
    global_asv_tsv_filename: str, primers_file: str,
    filter_corrupted: bool = False
    ):
    """Run the full ASV typing algorithm"""

    # read in input files
    final_barcodes = read_final_barcodes(barcode_summary_tsv_filename)
    bc_to_ids = read_b_with_ids(b_with_ids_filename)
    _16s_reads = read_16s_revised(fwd_16s_fastq, rev_16s_fastq)
    primer_coordinates = read_16s_manifest(r1_16s_manifest)
    fwd_primer, rev_primer = determine_16s_primers(primers_file)
    r1_offset, r2_offset = core_offsets(fwd_primer, rev_primer)

    # run ASV typing for each cell
    barcode_summary = {}
    global_counter = Counter()
    for bc in final_barcodes:
        core_counter = Counter()
        for rid in bc_to_ids.get(bc, []):
            if rid not in primer_coordinates:
                raise ValueError(f"16S read missing from primer manifest: {rid}")
            r1, r2 = _16s_reads[rid]
            r1_primer_start, r1_primer_end, r2_primer_end = primer_coordinates[rid]
            if r1_primer_end is None:
                ends = locate_16s_primer_ends(r1, r2, r1_primer_start, fwd_primer, rev_primer)
                if ends is None:
                    raise ValueError(f"16S primers not found for manifest read: {rid}")
                r1_primer_end, r2_primer_end = ends
            core = extract_core(
                r1, r2, r1_primer_end + r1_offset, r2_primer_end + r2_offset)
            if core is None:
                continue
            core_counter[core] += 1

        s = summarize_barcode(core_counter)
        barcode_summary[bc] = s

        # Both pristine and corrupted single cells contribute their dominant ASV to the global registry
        if s["status"] in ["single_ASV", "corrupted_single_ASV"]:
            global_counter[s["consensus_seq"]] += 1


    # 2026-08-28: Emit standardized public ASV cluster identifiers.
    # Reason: distinguish generated sequence clusters from biological variant names.
    # Keep this pre-filter order so ASV IDs and sequences do not change.
    seq_to_asv = {}
    global_asv_records = []
    for i, (seq, cell_count) in enumerate(global_counter.most_common(), start=1):
        asv_id = f"ASV_{i}"
        seq_to_asv[seq] = asv_id
        global_asv_records.append((asv_id, seq))

    # write barcode summary, but with new ASV columns appended
    # also filter out cells classified as having mixed ASVs
    filter_stats = {}
    filtered_df = write_ASV_barcode_summary(
        barcode_summary_tsv_filename, final_barcodes, \
        barcode_summary, seq_to_asv, \
        asv_barcode_summary_tsv_filename,
        candidate_asv_barcode_summary_tsv_filename,
        primers_file, filter_corrupted, filter_stats)

    # 2026-09-08: Recalculate global ASV cell counts after all cell filters.
    # Reason: global_asv.tsv must agree with the surviving ASV barcode summary.
    surviving_counts = filtered_df["Assigned_core_asv"].value_counts()
    with open(global_asv_tsv_filename, "w") as out:
        out.write("Core_ASV_ID\tcell_count\tcore_sequence\n")
        for asv_id, sequence in global_asv_records:
            cell_count = int(surviving_counts.get(asv_id, 0))
            if cell_count > 0:
                out.write(f"{asv_id}\t{cell_count}\t{sequence}\n")
    filter_stats["final_asvs"] = int((surviving_counts > 0).sum())
    return filter_stats


def filter_asv_taxonomy_conflicts(
    df_combined, min_cells: int = ASV_TAXONOMY_CONFLICT_MIN_CELLS,
    dominance: float = ASV_TAXONOMY_CONFLICT_DOMINANCE,
    exclusion_reasons: Dict[str, tuple[str, str]] = None,
):
    """Remove cells conflicting with a strongly dominant phylum within an ASV."""
    # 2026-09-08: Compare ASV assignments with explicit phylum fields.
    # Reason: a strongly supported ASV should not retain cells assigned to a
    # conflicting broad taxon in the final high-confidence matrix.
    phylum = df_combined["Predicted taxonomy"].astype("string").str.extract(
        r"(?:^|\| )P - ([^|]+)", expand=False
    )
    support = df_combined.groupby("Assigned_core_asv")["Assigned_core_asv"].transform("size")
    phylum_counts = (
        pd.DataFrame({"Assigned_core_asv": df_combined["Assigned_core_asv"], "phylum": phylum})
        .groupby(["Assigned_core_asv", "phylum"], dropna=False)
        .size()
        .rename("count")
        .reset_index()
    )
    phylum_counts = phylum_counts.sort_values(
        ["Assigned_core_asv", "count", "phylum"],
        ascending=[True, False, True],
        na_position="last",
    )
    dominant_phylum = phylum_counts.drop_duplicates("Assigned_core_asv").set_index(
        "Assigned_core_asv"
    )["phylum"]
    dominant_count = phylum_counts.drop_duplicates("Assigned_core_asv").set_index(
        "Assigned_core_asv"
    )["count"]
    dominant_for_cell = df_combined["Assigned_core_asv"].map(dominant_phylum)
    dominant_fraction = (
        df_combined["Assigned_core_asv"].map(dominant_count)
        / df_combined["Assigned_core_asv"].map(
            df_combined["Assigned_core_asv"].value_counts()
        )
    )
    conflict = (
        (support >= min_cells)
        & (dominant_fraction >= dominance)
        & dominant_for_cell.notna()
        & (dominant_for_cell != "None")
        & phylum.notna()
        & (phylum != dominant_for_cell)
    )
    conflict_barcodes = df_combined.index[conflict].to_list()
    removed_counts = df_combined.loc[conflict, "Assigned_core_asv"].value_counts().to_dict()
    if exclusion_reasons is not None:
        for barcode in conflict_barcodes:
            exclusion_reasons[str(barcode)] = (
                "asv_taxonomy_conflict", "ASV_taxonomy_conflict")
    if removed_counts:
        df_combined.loc[conflict, "Status"] = "ASV_taxonomy_conflict"
        df_combined.drop(index=df_combined.index[conflict], inplace=True)
        print("ASV-taxonomy conflicts removed:", sum(removed_counts.values()))
        for asv_id, count in removed_counts.items():
            print(f"  {asv_id}: {count}")
    else:
        print("ASV-taxonomy conflicts removed: 0")
    return removed_counts


def filter_ASV(
    df_combined, filter_corrupted: bool = False,
    exclusion_reasons: Dict[str, tuple[str, str]] = None,
):
    """Filter out cells classified as having mixed ASVs, and optionally low-confidence single ASVs"""
    
    original_num_barcodes = len(df_combined)

    extra_info = ""
    if filter_corrupted: 
        extra_info = " or corrupted single ASV"
    print("Filter out barcodes identified as having a mixed ASV" + extra_info +  "...")

    # 2026-08-10: Build one removal mask before changing the DataFrame.
    # Reason: deleting a row during iteration can make the next .loc lookup fail.
    statuses_to_remove = {"mixed_ASV", "low_depth"}
    if filter_corrupted:
        statuses_to_remove.add("corrupted_single_ASV")
    status_mask = df_combined["Status"].isin(statuses_to_remove)
    if exclusion_reasons is not None:
        for barcode, status in df_combined.loc[status_mask, "Status"].items():
            exclusion_reasons[str(barcode)] = ("asv_status_quality", str(status))
    df_combined.drop(index=df_combined.index[status_mask], inplace=True)
    after_status_filter = len(df_combined)
    conflict_counts = filter_asv_taxonomy_conflicts(
        df_combined, exclusion_reasons=exclusion_reasons)

    print("Pre-filtering # of barcodes:", original_num_barcodes)
    print("  # of barcodes filtered out:", original_num_barcodes-len(df_combined))
    print("  # of barcodes remaining:", len(df_combined))
    return {
        "before_asv_filter": original_num_barcodes,
        "after_asv_status_filter": after_status_filter,
        "asv_taxonomy_conflicts_removed": sum(conflict_counts.values()),
        "final_cells": len(df_combined),
    }


def write_ASV_barcode_summary(filtered_barcode_summary_tsv_filename: str, \
    final_barcodes: List[str], barcode_summary: Dict, seq_to_asv: Dict, \
    asv_barcode_summary_tsv_filename: str,
    candidate_asv_barcode_summary_tsv_filename: str, primers_file: str,
    filter_corrupted: bool = False, filter_stats: Dict = None):
    """
    Write revised barcode summary - specifically, add new columns for per-cell ASV information, 
    and filter cells based on their ASV status.
    """
    
    df_original = pd.read_csv(filtered_barcode_summary_tsv_filename, sep="\t", index_col = "Barcode")
    df_asv = pd.DataFrame(columns = ["Reads_used_for_ASV", "Raw unique_core_sequences", \
    "Dominant_raw_read_count", "Coexisting_2bp_reads", "Unauthorized_secondary_reads", \
    "Final_cell_asv_reads", "Max_internal_distance", "Assigned_core_asv", "Status"])

    arg_names = get_arg_names(primers_file)
    df_original[arg_names] = df_original[arg_names].astype("Int64")

    # write ASV-specific columns of barcode summary
    i = 0
    for bc in final_barcodes:
        s = barcode_summary[bc]
        asv_id = seq_to_asv.get(s["consensus_seq"], "NA")
        df_asv.loc[bc] = [s['reads_used'], s['raw_unique'], s['dominant_raw_count'], \
        s['coexisting_2bp_reads'], s['secondary_reads'], s['final_count'], \
        s['max_observed_dist'], asv_id, s['status']]

        i += 1
        if i % 1000 == 0:
            print(f"Processed {i//1000},000 barcodes")

    # re-arrange order of columns in barcode summary to be: MLE info | ASV info | ARG info
    mle_info_cols = ["Predicted taxonomy", "Confidence", "Contamination", "Total # of 16s reads", "Technical noise count"]
    df_original_mle_info = df_original[mle_info_cols]
    df_original_args = pd.DataFrame(df_original)
    for col in mle_info_cols:
        df_original_args.drop(col, axis = 1, inplace = True)

    df_combined = pd.concat([df_original_mle_info, df_asv, df_original_args], axis=1)
    candidate_df = df_combined.copy()
    exclusion_reasons = {}
    observed_filter_stats = filter_ASV(
        df_combined, filter_corrupted, exclusion_reasons)
    if filter_stats is not None:
        filter_stats.update(observed_filter_stats)

    # 2026-09-21: Preserve every cell entering ASV typing with its next-stage decision.
    # Reason: final abundance filtering must not erase earlier ASV QC provenance.
    candidate_df["Final_filter_stage"] = "asv_abundance"
    candidate_df["Final_filter_reason"] = ""
    for barcode, (stage, reason) in exclusion_reasons.items():
        candidate_df.loc[barcode, "Final_filter_stage"] = stage
        candidate_df.loc[barcode, "Final_filter_reason"] = reason
    candidate_df.to_csv(
        candidate_asv_barcode_summary_tsv_filename,
        sep="\t", index_label="Barcode")

    df_combined.to_csv(asv_barcode_summary_tsv_filename, sep = "\t", index_label = "Barcode")
    return df_combined


# 2026-08-10: Parse command-line booleans from explicit true/false strings.
# Reason: bool("False") is True in Python and silently enables the wrong ASV filter.
def parse_bool(value: str) -> bool:
    normalized = value.strip().lower()
    if normalized in {"true", "1", "yes", "y"}:
        return True
    if normalized in {"false", "0", "no", "n"}:
        return False
    raise argparse.ArgumentTypeError("expected true/false")


def main():
    parser = argparse.ArgumentParser()

    # take input parameters
    parser.add_argument("--barcode_summary_tsv", type=str, required=True)
    parser.add_argument("--b_with_ids", type=str, required=True)
    # 2026-08-10: Expose ASV paired reads as R1/R2 in the public CLI.
    # Reason: sequencing inputs are named R1 and R2, not forward/reverse.
    parser.add_argument("--r1_16s_fastq", type=str, required=True)
    parser.add_argument("--r2_16s_fastq", type=str, required=True)
    parser.add_argument("--r1_16s_manifest", type=str, required=True)
    # 2026-08-10: Route sequence-variant tables to tmp by default.
    # Reason: these tables support taxonomic assignment but are not the primary result.
    parser.add_argument("--asv_barcode_summary_tsv", type=str, default = "tmp/asv_barcode_summary.tsv")
    parser.add_argument(
        "--candidate_asv_barcode_summary_tsv", type=str,
        default="tmp/candidate_asv_barcode_summary.tsv")
    parser.add_argument("--global_asv_tsv", type=str, default = "tmp/global_asv.tsv")
    # 2026-08-10: Use parse_bool for predictable CLI behavior.
    # Reason: argparse type=bool treats every non-empty string as True.
    parser.add_argument("--filter_corrupted", type=parse_bool, default=False)
    parser.add_argument("--primers_file", type=str, required=True)
    parser.add_argument("--stats_json")

    args = parser.parse_args()

    # 2026-08-10: Materialize the temporary output directory before writing ASV tables.
    # Reason: the default tmp paths must work in a new result directory.
    ensure_output_directories(
        args.asv_barcode_summary_tsv,
        args.candidate_asv_barcode_summary_tsv,
        args.global_asv_tsv)
    
    # make sure input file paths exist
    if not os.path.exists(args.barcode_summary_tsv):
        print(f"❌ Error: input file not found: {args.barcode_summary_tsv}")
        sys.exit(1)
    if not os.path.exists(args.b_with_ids):
        print(f"❌ Error: input file not found: {args.b_with_ids}")
        sys.exit(1)
    if not os.path.exists(args.r1_16s_fastq):
        print(f"❌ Error: input file not found: {args.r1_16s_fastq}")
        sys.exit(1)
    if not os.path.exists(args.r2_16s_fastq):
        print(f"❌ Error: input file not found: {args.r2_16s_fastq}")
        sys.exit(1)
    if not os.path.exists(args.r1_16s_manifest):
        print(f"❌ Error: input file not found: {args.r1_16s_manifest}")
        sys.exit(1)
    if not os.path.exists(args.primers_file):
        print(f"❌ Error: input file not found: {args.primers_file}")
        sys.exit(1)

    stats = conduct_asv_typing(
        args.barcode_summary_tsv, args.b_with_ids,
        args.r1_16s_fastq, args.r2_16s_fastq, args.r1_16s_manifest,
        args.asv_barcode_summary_tsv,
        args.candidate_asv_barcode_summary_tsv,
        args.global_asv_tsv, args.primers_file, args.filter_corrupted
    )
    if args.stats_json:
        ensure_output_directories(args.stats_json)
        with open(args.stats_json, "w", encoding="utf-8") as handle:
            json.dump(stats, handle, indent=2)
            handle.write("\n")

if __name__ == "__main__":
    main()
