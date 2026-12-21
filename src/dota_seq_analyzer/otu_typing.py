#!/usr/bin/env python3
"""OTU cell typing: 97% VSEARCH OTUs, Layer-1 cell QC, and GreenGenes2 OTU naming.

2026-12-10: Added as the default cell-typing method (--typing-method otu).
Reason: replaces exact ASVs and Kraken2/MLE cell filtering. Written so every downstream module
(filter_args, canonical_results, reports, figures) is shared with ASV mode: this step writes the
same four files as asv_typing_revised.py (cell table, candidate table, global sequence table, stats).

Steps
1. 16S cores: the ASV-mode primer-end cores (R1 90 nt + R2 50 nt, concatenated to 140 nt) of every
   16S read in barcodes with >= OTU_MIN_CONCORDANT_READS 16S reads. Cores with N are not used.
2. OTUs (VSEARCH): unique cores of barcodes with > OTU_BUILD_MIN_16S_READS 16S reads, size >= 2,
   --cluster_size --id 0.97, then --uchime_denovo on the centroids. All unique cores are then mapped
   to the non-chimeric OTUs (--usearch_global --id 0.97, best hit; ties -> larger OTU).
3. Layer-1 cell QC, in this order (first failure is the reason):
   - >= 3 16S reads assigned to OTUs                     else too_few_assigned_16s_reads
   - all assigned reads in one OTU                       else mixed_OTU
   - every 16S read of the barcode assigned (100%)       else unassigned_16s_reads
   - no unclassified read with >= 25 21-mers specific to another main OTU
                                                         else other_OTU_in_unclassified_reads
   - 16S + target + unclassified reads > 10              else low_total_barcode_reads
   Passing cells get status single_OTU.
4. OTU names: OTU_1, OTU_2, ... by number of Layer-1 cells. Taxonomy: the centroid R1 and R2 cores are
   matched separately to GreenGenes2 (library/seqs.fna of the taxonomy database, >= 94% identity);
   references hit by both are ranked by approximate mismatches; the lineage of the equally-best
   references is reported down to the deepest rank where they all agree, at most genus
   (species is not resolved by this 16S region and is always None).

Optional: --species_templates (2026-12-21)
For communities whose species are known. Steps 2 and 4 are replaced: every unique core is assigned to the
closest 16S template (>= OTU_IDENTITY), so close relatives stay apart and 16S copies of one species stay together
when they share a template name. Cores equally close to several species are "tied": they count for the cell's
species if it is one of them, otherwise as unassigned. Step 3 and everything after it are unchanged.

The target background filter (filter_args.py) and the final abundance filter run unchanged afterwards.
Kraken2 and the taxonomy MLE are not used.
"""
import argparse
import json
import multiprocessing
import os
import random
import subprocess
import sys
from collections import Counter

import pandas as pd

import asv_typing_revised as at
from extract_16s_reads import determine_16s_primers
from helper_functions import get_arg_names, ensure_output_directories, open_maybe_gzip
from algorithm_config import (
    OTU_IDENTITY, OTU_BUILD_MIN_16S_READS, OTU_BUILD_MIN_UNIQUE_SIZE,
    OTU_MAP_MAXACCEPTS, OTU_MAP_MAXREJECTS,
    OTU_MIN_CONCORDANT_READS, OTU_MIN_TOTAL_BARCODE_READS,
    OTU_UNCLASSIFIED_KMER, OTU_UNCLASSIFIED_MIN_16S_KMERS, OTU_UNCLASSIFIED_OTHER_KMERS,
    OTU_UNCLASSIFIED_REF_MIN_READS, OTU_UNCLASSIFIED_REF_MIN_CELLS, OTU_UNCLASSIFIED_MAX_REF_OTUS,
    OTU_UNCLASSIFIED_REF_CELLS, OTU_UNCLASSIFIED_REF_READS_PER_CELL,
    OTU_UNCLASSIFIED_SPECIFIC_FRACTION, OTU_UNCLASSIFIED_ABSENT_FRACTION, OTU_UNCLASSIFIED_SEED,
    OTU_TAXONOMY_MIN_IDENTITY, OTU_TAXONOMY_MAXHITS, PRIMER_MAX_MISMATCHES,
)

MLE_COLUMNS = ["Predicted taxonomy", "Confidence", "Contamination", "Total # of 16s reads", "Technical noise count"]
# Same column layout as the ASV cell table, so position-based readers (first gene column) are unchanged.
ASV_COLUMNS = ["Reads_used_for_ASV", "Raw unique_core_sequences", "Dominant_raw_read_count",
               "Coexisting_2bp_reads", "Unauthorized_secondary_reads", "Final_cell_asv_reads",
               "Max_internal_distance", "Assigned_core_asv", "Status"]
PASS_STATUS = "single_OTU"
RANK_CODES = [("domain", "R1"), ("phylum", "P"), ("class", "C"), ("order", "O"), ("family", "F"), ("genus", "G")]
R1_CORE_LENGTH = at.R1_END - at.R1_START

_WORKER = {}


# ---------------------------------------------------------------- inputs
def read_b_with_ids_all(path):
    """Per barcode: 16S read IDs, and the number of 16S, target and unclassified reads; unclassified IDs."""
    ids16, totals, unclassified = {}, {}, {}
    with open(path) as handle:
        for line in handle:
            barcode, ids = line.rstrip("\n").split(": ", 1)
            fields = [[x.strip() for x in part.split(",") if x.strip()] for part in ids.split(" | ")]
            fields += [[]] * (3 - len(fields))
            ids16[barcode] = fields[0]
            totals[barcode] = len(fields[0]) + len(fields[1]) + len(fields[2])
            unclassified[barcode] = fields[2]
    return ids16, totals, unclassified


def read_fastq_subset(path, wanted):
    out = {}
    with open(path) as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            seq = handle.readline().strip()
            handle.readline()
            handle.readline()
            read_id = header[1:].split()[0]
            if read_id in wanted:
                out[read_id] = seq
    return out


def write_fasta(path, records):
    with open(path, "w") as handle:
        for name, seq in records:
            handle.write(f">{name}\n{seq}\n")


def read_fasta(path):
    out, name = {}, None
    if not os.path.exists(path):
        return out
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].strip()
                out[name] = ""
            else:
                out[name] += line.strip()
    return out


# ---------------------------------------------------------------- 1. cores
def _extract_chunk(barcodes):
    reads, manifest, ids16, fwd, rev, r1_offset, r2_offset = _WORKER["args"]
    out = []
    for barcode in barcodes:
        cores = Counter()
        found = 0
        for read_id in ids16.get(barcode, []):
            if read_id not in reads or read_id not in manifest:
                continue
            found += 1
            r1, r2 = reads[read_id]
            r1_primer_start, r1_primer_end, r2_primer_end = manifest[read_id]
            if r1_primer_end is None:
                ends = at.locate_16s_primer_ends(r1, r2, r1_primer_start, fwd, rev)
                if ends is None:
                    continue
                r1_primer_end, r2_primer_end = ends
            core = at.extract_core(r1, r2, r1_primer_end + r1_offset, r2_primer_end + r2_offset)
            if core and "N" not in core:
                cores[core.replace("|", "")] += 1
        out.append((barcode, found, cores))
    return out


def extract_cores(barcodes, reads, manifest, ids16, primers_file, threads):
    fwd, rev = determine_16s_primers(primers_file)
    r1_offset, r2_offset = at.core_offsets(fwd, rev)
    _WORKER["args"] = (reads, manifest, ids16, fwd, rev, r1_offset, r2_offset)
    chunks = [barcodes[i:i + 2000] for i in range(0, len(barcodes), 2000)]
    if threads > 1:
        with multiprocessing.get_context("fork").Pool(threads) as pool:
            parts = pool.map(_extract_chunk, chunks)
    else:
        parts = [_extract_chunk(chunk) for chunk in chunks]
    return [item for part in parts for item in part]


# ---------------------------------------------------------------- 2. OTUs
def run_vsearch(vsearch, log_path, *arguments, threads=1):
    command = [vsearch, *map(str, arguments), "--threads", str(threads)]
    result = subprocess.run(command, capture_output=True, text=True)
    with open(log_path, "a") as log:
        log.write(" ".join(command) + "\n" + result.stderr + "\n")
    if result.returncode:
        raise RuntimeError(f"vsearch failed: {' '.join(command)}\n{result.stderr}")


def best_hits(map_path, otu_size):
    """Best OTU per query: highest identity, ties -> larger OTU (first seen if still tied)."""
    best = {}
    with open(map_path) as handle:
        for line in handle:
            query, target, identity = line.rstrip("\n").split("\t")
            query = query.split(";")[0]
            target = target.split(";")[0]
            key = (float(identity), otu_size[target])
            if query not in best or key > best[query][0]:
                best[query] = (key, target)
    return {query: value[1] for query, value in best.items()}


def build_and_map_otus(core_results, n16, work_dir, vsearch, threads, log_path):
    build = Counter()
    for barcode, _, cores in core_results:
        if n16[barcode] > OTU_BUILD_MIN_16S_READS:
            build.update(cores)
    build_order = [seq for seq, _ in build.most_common()]
    write_fasta(f"{work_dir}/build_uniques_min{OTU_BUILD_MIN_UNIQUE_SIZE}.fa",
                [(f"b{i};size={build[s]}", s) for i, s in enumerate(build_order)
                 if build[s] >= OTU_BUILD_MIN_UNIQUE_SIZE])
    run_vsearch(vsearch, log_path, "--cluster_size", f"{work_dir}/build_uniques_min{OTU_BUILD_MIN_UNIQUE_SIZE}.fa",
                "--id", OTU_IDENTITY, "--strand", "plus", "--sizein", "--sizeout",
                "--centroids", f"{work_dir}/centroids.fa", "--uc", f"{work_dir}/clusters.uc", threads=threads)
    run_vsearch(vsearch, log_path, "--uchime_denovo", f"{work_dir}/centroids.fa", "--sizein", "--sizeout",
                "--nonchimeras", f"{work_dir}/otus.fa", "--chimeras", f"{work_dir}/chimeric_centroids.fa",
                "--uchimeout", f"{work_dir}/uchime.tsv", threads=threads)
    otu_fasta = read_fasta(f"{work_dir}/otus.fa")
    otu_seq = {name.split(";")[0]: seq for name, seq in otu_fasta.items()}
    otu_size = {name.split(";")[0]: int(name.split("size=")[1].rstrip(";")) for name in otu_fasta}

    uniques = Counter()
    for _, _, cores in core_results:
        uniques.update(cores)
    order = [seq for seq, _ in uniques.most_common()]
    unique_id = {seq: f"u{i}" for i, seq in enumerate(order)}
    write_fasta(f"{work_dir}/uniques.fa", [(f"{unique_id[s]};size={uniques[s]}", s) for s in order])
    run_vsearch(vsearch, log_path, "--usearch_global", f"{work_dir}/uniques.fa", "--db", f"{work_dir}/otus.fa",
                "--id", OTU_IDENTITY, "--strand", "plus", "--sizein",
                "--maxaccepts", OTU_MAP_MAXACCEPTS, "--maxrejects", OTU_MAP_MAXREJECTS, "--top_hits_only",
                "--userout", f"{work_dir}/map.tsv", "--userfields", "query+target+id", threads=threads)
    hits = best_hits(f"{work_dir}/map.tsv", otu_size)
    assignment = {seq: hits[unique_id[seq]] for seq in order if unique_id[seq] in hits}
    stats = {
        "build_unique_cores": len(build), "build_unique_cores_min_size": sum(1 for s in build_order if build[s] >= OTU_BUILD_MIN_UNIQUE_SIZE),
        "centroids": len(read_fasta(f"{work_dir}/centroids.fa")),
        "chimeric_centroids": len(read_fasta(f"{work_dir}/chimeric_centroids.fa")),
        "otus": len(otu_seq), "unique_cores": len(order),
        "unique_cores_assigned": len(assignment),
        "core_reads": int(sum(uniques.values())),
        "core_reads_assigned": int(sum(uniques[s] for s in assignment)),
    }
    return otu_seq, otu_size, assignment, stats


# ---------------------------------------------------------------- 2b. known species: 16S templates
_IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "U": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT",
          "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}


def find_primer_end(seq, primer):
    """(mismatches, end) of the best primer site in seq, or None above PRIMER_MAX_MISMATCHES."""
    allowed = [_IUPAC[base] for base in primer.upper()]
    best = None
    for start in range(len(seq) - len(primer) + 1):
        mismatches = sum(base not in ok for base, ok in zip(seq[start:start + len(primer)], allowed))
        if mismatches <= PRIMER_MAX_MISMATCHES and (best is None or mismatches < best[0]):
            best = (mismatches, start + len(primer))
    return best


def template_core(seq, fwd, rev, r1_offset, r2_offset):
    """The core a read pair of this template would give (R1 part + R2 part), or None."""
    r1_length, r2_length = R1_CORE_LENGTH, at.R2_END - at.R2_START
    strands = [seq, reverse_complement(seq)]
    sites = [(site, i) for i, strand in enumerate(strands) if (site := find_primer_end(strand, fwd))]
    if not sites:
        return None
    (_, r1_end), strand = min(sites)
    # R2 is normally read from the opposite strand; the same strand is only for libraries built that way.
    r2_sites = [(site[0], order, site[1], other) for order, other in enumerate((1 - strand, strand))
                if (site := find_primer_end(strands[other], rev))]
    if not r2_sites:
        return None
    _, _, r2_end, r2_strand = min(r2_sites)
    r1 = strands[strand][r1_end + r1_offset:][:r1_length]
    r2 = strands[r2_strand][r2_end + r2_offset:][:r2_length]
    core = r1 + r2
    return core if len(core) == r1_length + r2_length and set(core) <= set("ACGT") else None


def load_templates(path, primers_file):
    """[(species, core)] from a FASTA. The header is the species name; repeat it for several 16S copies."""
    records = []
    with open_maybe_gzip(str(path), "r") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                records.append([" ".join(line[1:].split()), ""])
            elif line:
                records[-1][1] += line.upper().replace("U", "T")
    fwd, rev = determine_16s_primers(primers_file)
    offsets = at.core_offsets(fwd, rev)
    templates, owner = [], {}
    for species, seq in records:
        if "|" in species or species in ("", "None"):
            raise ValueError(f"Species template name not allowed: '{species}'")
        core = template_core(seq, fwd, rev, *offsets)
        if core is None:
            raise ValueError(f"Species template '{species}' must contain both 16S primer sites and the "
                             "sequenced region after them, without ambiguous bases")
        if owner.setdefault(core, species) != species:
            raise ValueError(f"Species templates '{owner[core]}' and '{species}' are identical in the sequenced 16S "
                             "region and cannot be told apart; give them one shared name")
        if (species, core) not in templates:
            templates.append((species, core))
    return templates


def map_to_templates(core_results, templates, work_dir, vsearch, threads, log_path):
    """Same outputs as build_and_map_otus (keys are species names), plus tied cores -> set of species."""
    uniques = Counter()
    for _, _, cores in core_results:
        uniques.update(cores)
    order = [seq for seq, _ in uniques.most_common()]
    write_fasta(f"{work_dir}/uniques.fa", [(f"u{i};size={uniques[s]}", s) for i, s in enumerate(order)])
    write_fasta(f"{work_dir}/template_cores.fa", [(f"t{i}", core) for i, (_, core) in enumerate(templates)])
    # Every template is compared (no early stop): the closest one must be found among near-identical species.
    run_vsearch(vsearch, log_path, "--usearch_global", f"{work_dir}/uniques.fa", "--db", f"{work_dir}/template_cores.fa",
                "--id", OTU_IDENTITY, "--strand", "plus", "--maxaccepts", 0, "--maxrejects", 0,
                "--userout", f"{work_dir}/map.tsv", "--userfields", "query+target+id", threads=threads)
    best = {}
    with open(f"{work_dir}/map.tsv") as handle:
        for line in handle:
            query, target, identity = line.rstrip("\n").split("\t")
            seq, species = order[int(query.split(";")[0][1:])], templates[int(target[1:])][0]
            identity = float(identity)
            if seq not in best or identity > best[seq][0]:
                best[seq] = (identity, {species})
            elif identity == best[seq][0]:
                best[seq][1].add(species)
    assignment = {seq: next(iter(species)) for seq, (_, species) in best.items() if len(species) == 1}
    tied = {seq: species for seq, (_, species) in best.items() if len(species) > 1}
    otu_seq, otu_size = {}, Counter()
    for species, core in templates:
        otu_seq.setdefault(species, core)
    for seq, species in assignment.items():
        otu_size[species] += uniques[seq]
    stats = {
        "species_templates": len(templates), "species": len(otu_seq), "unique_cores": len(order),
        "unique_cores_assigned": len(assignment), "unique_cores_tied": len(tied),
        "core_reads": int(sum(uniques.values())),
        "core_reads_assigned": int(sum(uniques[s] for s in assignment)),
        "core_reads_tied": int(sum(uniques[s] for s in tied)),
    }
    return otu_seq, otu_size, assignment, tied, stats


# ---------------------------------------------------------------- 3. Layer-1 QC: unclassified reads
def kmers(seq):
    k = OTU_UNCLASSIFIED_KMER
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(seq):
    return seq.translate(_COMPLEMENT)[::-1]


def other_otu_unclassified_reads(cells, ids16, unclassified_ids, reads, filtered_r1, unclassified_r2):
    """Per barcode: unclassified reads that look like 16S of another main OTU (>= 25 specific 21-mers).

    cells: DataFrame of barcodes with one OTU and >= 3 assigned reads (columns top_otu, assigned_reads,
    total_16s_reads). Main OTUs and their specific 21-mers come from deep single-OTU barcodes."""
    deep = cells[(cells.assigned_reads >= OTU_UNCLASSIFIED_REF_MIN_READS)
                 & (cells.assigned_reads == cells.total_16s_reads)]
    main = [otu for otu, n in deep.top_otu.value_counts().items()
            if n >= OTU_UNCLASSIFIED_REF_MIN_CELLS][:OTU_UNCLASSIFIED_MAX_REF_OTUS]
    random.seed(OTU_UNCLASSIFIED_SEED)
    reference = {}
    for otu in main:
        barcodes = list(deep.index[deep.top_otu == otu])
        random.shuffle(barcodes)
        reference[otu] = barcodes[:OTU_UNCLASSIFIED_REF_CELLS]
    frequency = {}
    for otu, barcodes in reference.items():
        counts, n = Counter(), 0
        for barcode in barcodes:
            for read_id in ids16[barcode][:OTU_UNCLASSIFIED_REF_READS_PER_CELL]:
                if read_id in reads:
                    r1, r2 = reads[read_id]
                    counts.update(kmers(r1) | kmers(r2))
                    n += 1
        frequency[otu] = {k: v / n for k, v in counts.items() if v / n >= OTU_UNCLASSIFIED_ABSENT_FRACTION}
    any_16s = {k for otu in main for k, v in frequency[otu].items() if v >= OTU_UNCLASSIFIED_SPECIFIC_FRACTION}
    specific = {otu: {k for k, v in frequency[otu].items()
                      if v >= OTU_UNCLASSIFIED_SPECIFIC_FRACTION and all(k not in frequency[p] for p in main if p != otu)}
                for otu in main}

    top = cells.top_otu.to_dict()
    owner = {read_id: barcode for barcode in cells.index for read_id in unclassified_ids.get(barcode, [])}
    u1 = read_fastq_subset(filtered_r1, owner)
    u2 = read_fastq_subset(unclassified_r2, owner)
    n16, other = Counter(), Counter()
    for read_id, barcode in owner.items():
        found = set()
        for seq in (u1.get(read_id, ""), u2.get(read_id, "")):
            found |= kmers(seq) | kmers(reverse_complement(seq))
        if len(found & any_16s) < OTU_UNCLASSIFIED_MIN_16S_KMERS:
            continue
        n16[barcode] += 1
        own = top[barcode]
        if own not in specific:
            continue
        hit = max((len(found & specific[otu]) for otu in main if otu != own), default=0)
        other[barcode] += hit >= OTU_UNCLASSIFIED_OTHER_KMERS
    stats = {"reference_otus": main, "specific_kmers": {o: len(v) for o, v in specific.items()},
             "unclassified_16s_reads": int(sum(n16.values())),
             "unclassified_other_otu_reads": int(sum(other.values()))}
    return n16, other, stats


# ---------------------------------------------------------------- 4. GreenGenes2 naming
def load_taxonomy(taxonomy_db):
    names, parent, rank = {}, {}, {}
    with open(f"{taxonomy_db}/taxonomy/names.dmp") as handle:
        for line in handle:
            fields = line.split("\t|\t")
            if "scientific name" in line:
                names[fields[0]] = fields[1]
    with open(f"{taxonomy_db}/taxonomy/nodes.dmp") as handle:
        for line in handle:
            fields = line.split("\t|\t")
            parent[fields[0]] = fields[1]
            rank[fields[0]] = fields[2]
    return names, parent, rank


def lineage_of(taxid, names, parent, rank):
    """Rank -> name; GreenGenes2 rank prefixes (g__, f__, ...) are removed, as in the Kraken2 report names."""
    out = {}
    while taxid in parent and taxid != "1":
        name = names.get(taxid)
        if name is not None and len(name) > 3 and name[1:3] == "__":
            name = name[3:]
        out.setdefault(rank[taxid], name)
        taxid = parent[taxid]
    return out


def name_otus(otu_ids, otu_sequences, taxonomy_db, vsearch, threads, work_dir, log_path):
    """Genus-level GreenGenes2 lineage per OTU, in the pipeline's 'R1 - x | P - y | ...' format."""
    reference = f"{taxonomy_db}/library/seqs.fna"
    if not os.path.exists(reference):
        raise FileNotFoundError(f"GreenGenes2 sequences not found: {reference}")
    write_fasta(f"{work_dir}/otu_r1.fa", [(o, otu_sequences[o][:R1_CORE_LENGTH]) for o in otu_ids])
    write_fasta(f"{work_dir}/otu_r2.fa", [(o, otu_sequences[o][R1_CORE_LENGTH:]) for o in otu_ids])
    hits = {}
    for part in ("r1", "r2"):
        run_vsearch(vsearch, log_path, "--usearch_global", f"{work_dir}/otu_{part}.fa", "--db", reference,
                    "--id", OTU_TAXONOMY_MIN_IDENTITY, "--maxaccepts", OTU_TAXONOMY_MAXHITS,
                    "--maxrejects", OTU_TAXONOMY_MAXHITS, "--maxhits", OTU_TAXONOMY_MAXHITS, "--strand", "both",
                    "--userout", f"{work_dir}/otu_{part}_gg2.tsv", "--userfields", "query+target+id",
                    "--quiet", threads=threads)
        hits[part] = pd.read_csv(f"{work_dir}/otu_{part}_gg2.tsv", sep="\t", names=["otu", "target", "id"])
    merged = hits["r1"].merge(hits["r2"], on=["otu", "target"], suffixes=("1", "2"))
    # approximate mismatches over the 140-nt core (R1 90 nt + R2 50 nt)
    merged["mismatches"] = (100 - merged.id1) * 0.9 + (100 - merged.id2) * 0.5
    names, parent, rank = load_taxonomy(taxonomy_db)
    result, rows = {}, []
    for otu in otu_ids:
        group = merged[merged.otu == otu]
        lineage = {code: None for _, code in RANK_CODES}
        best, n_best, genera = None, 0, ""
        if len(group):
            best = float(group.mismatches.min())
            top = group[group.mismatches <= best + 0.01]
            n_best = len(top)
            lineages = [lineage_of(t.split("|")[-1], names, parent, rank) for t in top.target]
            for rank_name, code in RANK_CODES:
                values = {lin.get(rank_name) for lin in lineages}
                if len(values) != 1 or None in values:
                    break
                lineage[code] = values.pop()
            genera = ";".join(f"{g}:{n}" for g, n in Counter(lin.get("genus") for lin in lineages).most_common(5))
        text = " | ".join(f"{code} - {lineage[code]}" for _, code in RANK_CODES) + " | S - None"
        result[otu] = text
        rows.append({"OTU": otu, "gg2_lineage": text, "best_hit_mismatches_approx": best,
                     "equally_best_references": n_best, "genera_of_best_references": genera})
    pd.DataFrame(rows).to_csv(f"{work_dir}/otu_taxonomy.tsv", sep="\t", index=False)
    return result


# ---------------------------------------------------------------- main
def conduct_otu_typing(args):
    work_dir = args.work_dir
    os.makedirs(work_dir, exist_ok=True)
    log_path = f"{work_dir}/vsearch.log"
    open(log_path, "w").close()
    arg_names = get_arg_names(args.primers_file)

    summary = pd.read_csv(args.unfiltered_barcode_summary_tsv, sep="\t", index_col="Barcode")
    n16 = summary["Total # of 16s reads"].astype(int)
    candidates = list(summary.index[n16 >= OTU_MIN_CONCORDANT_READS])
    ids16, totals, unclassified_ids = read_b_with_ids_all(args.b_with_ids)
    reads = at.read_16s_revised(args.r1_16s_fastq, args.r2_16s_fastq)
    manifest = at.read_16s_manifest(args.r1_16s_manifest)
    print(f"OTU typing: {len(candidates)} barcodes with >= {OTU_MIN_CONCORDANT_READS} 16S reads", flush=True)

    core_results = extract_cores(candidates, reads, manifest, ids16, args.primers_file, args.threads)
    tied = {}
    if args.species_templates:
        otu_seq, otu_size, assignment, tied, otu_stats = map_to_templates(
            core_results, load_templates(args.species_templates, args.primers_file),
            work_dir, args.vsearch, args.threads, log_path)
    else:
        otu_seq, otu_size, assignment, otu_stats = build_and_map_otus(
            core_results, n16, work_dir, args.vsearch, args.threads, log_path)

    rows = []
    for barcode, found, cores in core_results:
        otu_counts = Counter()
        for seq, count in cores.items():
            if seq in assignment:
                otu_counts[assignment[seq]] += count
        if tied and otu_counts:
            top = otu_counts.most_common(1)[0][0]
            otu_counts[top] += sum(count for seq, count in cores.items() if top in tied.get(seq, ()))
        ranked = otu_counts.most_common()
        assigned = sum(otu_counts.values())
        rows.append({
            "Barcode": barcode, "total_16s_reads": int(n16[barcode]), "reads_found": found,
            "reads_with_core": int(sum(cores.values())), "unique_cores": len(cores),
            "dominant_core_reads": max(cores.values()) if cores else 0,
            "assigned_reads": assigned, "n_otus": len(ranked),
            "top_otu": ranked[0][0] if ranked else "", "top_otu_reads": ranked[0][1] if ranked else 0,
            "total_barcode_reads": totals.get(barcode, 0),
        })
    qc = pd.DataFrame(rows).set_index("Barcode")

    one_otu = qc[(qc.n_otus == 1) & (qc.assigned_reads >= OTU_MIN_CONCORDANT_READS)]
    unc16, unc_other, unc_stats = other_otu_unclassified_reads(
        one_otu, ids16, unclassified_ids, reads, args.filtered_r1_fastq, args.unclassified_r2_fastq)
    del reads
    qc["unclassified_16s_reads"] = [unc16.get(b, 0) for b in qc.index]
    qc["unclassified_other_otu_reads"] = [unc_other.get(b, 0) for b in qc.index]

    def reason(row):
        if row.assigned_reads < OTU_MIN_CONCORDANT_READS:
            return "too_few_assigned_16s_reads"
        if row.n_otus > 1:
            return "mixed_OTU"
        if row.assigned_reads != row.total_16s_reads:
            return "unassigned_16s_reads"
        if row.unclassified_other_otu_reads > 0:
            return "other_OTU_in_unclassified_reads"
        if row.total_barcode_reads <= OTU_MIN_TOTAL_BARCODE_READS:
            return "low_total_barcode_reads"
        return PASS_STATUS
    qc["status"] = qc.apply(reason, axis=1)
    passed = qc.status == PASS_STATUS

    # OTU names: by Layer-1 cells, then by OTU size for OTUs without cells
    cell_counts = qc.loc[passed, "top_otu"].value_counts()
    order = list(cell_counts.index) + sorted((o for o in otu_seq if o not in cell_counts.index),
                                             key=lambda o: -otu_size[o])
    otu_name = {centroid: f"OTU_{i}" for i, centroid in enumerate(order, start=1)}
    qc["otu"] = qc.top_otu.map(lambda c: otu_name.get(c, ""))
    named = {otu_name[c]: otu_seq[c] for c in cell_counts.index}
    lineage = name_otus(list(named), named, args.taxonomy_db, args.vsearch, args.threads, work_dir, log_path)
    if args.species_templates:
        for species in cell_counts.index:
            lineage[otu_name[species]] = lineage[otu_name[species]].replace(" | S - None", f" | S - {species}")
    qc.to_csv(args.otu_cell_qc_tsv, sep="\t")

    # cell tables in the ASV-mode layout
    table = pd.DataFrame(index=qc.index)
    table["Predicted taxonomy"] = qc.otu.map(lambda o: lineage.get(o))
    table["Confidence"] = pd.NA
    table["Contamination"] = pd.NA
    table["Total # of 16s reads"] = qc.total_16s_reads
    table["Technical noise count"] = pd.NA
    table["Reads_used_for_ASV"] = qc.reads_with_core
    table["Raw unique_core_sequences"] = qc.unique_cores
    table["Dominant_raw_read_count"] = qc.dominant_core_reads
    table["Coexisting_2bp_reads"] = 0
    table["Unauthorized_secondary_reads"] = qc.assigned_reads - qc.top_otu_reads
    table["Final_cell_asv_reads"] = qc.top_otu_reads
    table["Max_internal_distance"] = pd.NA
    table["Assigned_core_asv"] = qc.otu.replace("", "NA")
    table["Status"] = qc.status
    table[arg_names] = summary.loc[qc.index, arg_names].astype("Int64")

    candidate = table.copy()
    candidate["Final_filter_stage"] = ["asv_abundance" if p else "otu_layer1_qc" for p in passed]
    candidate["Final_filter_reason"] = ["" if p else s for p, s in zip(passed, qc.status)]
    candidate.to_csv(args.candidate_asv_barcode_summary_tsv, sep="\t", index_label="Barcode")
    table[passed].to_csv(args.asv_barcode_summary_tsv, sep="\t", index_label="Barcode")

    with open(args.global_asv_tsv, "w") as out:
        out.write("Core_ASV_ID\tcell_count\tcore_sequence\n")
        for name, seq in named.items():
            out.write(f"{name}\t{int((qc.otu[passed] == name).sum())}\t{seq[:R1_CORE_LENGTH]}|{seq[R1_CORE_LENGTH:]}\n")

    stats = {
        "before_asv_filter": int(len(qc)),
        "after_asv_status_filter": int(passed.sum()),
        "asv_taxonomy_conflicts_removed": 0,
        "final_cells": int(passed.sum()),
        "final_asvs": int(len(named)),
    }
    otu_stats.update(unc_stats)
    otu_stats["layer1_status"] = {k: int(v) for k, v in qc.status.value_counts().items()}
    with open(f"{work_dir}/otu_stats.json", "w") as handle:
        json.dump(otu_stats, handle, indent=2)
    print(json.dumps(otu_stats["layer1_status"]), flush=True)
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--unfiltered_barcode_summary_tsv", required=True)
    parser.add_argument("--b_with_ids", required=True)
    parser.add_argument("--r1_16s_fastq", required=True)
    parser.add_argument("--r2_16s_fastq", required=True)
    parser.add_argument("--r1_16s_manifest", required=True)
    parser.add_argument("--filtered_r1_fastq", required=True)
    parser.add_argument("--unclassified_r2_fastq", required=True)
    parser.add_argument("--primers_file", required=True)
    parser.add_argument("--taxonomy_db", required=True, help="GreenGenes2 database directory (library/seqs.fna, taxonomy/*.dmp)")
    parser.add_argument("--species_templates", help="FASTA of known species' 16S sequences; replaces OTU building")
    parser.add_argument("--vsearch", default="vsearch")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--work_dir", default="tmp/otu")
    parser.add_argument("--asv_barcode_summary_tsv", default="tmp/asv_barcode_summary.tsv")
    parser.add_argument("--candidate_asv_barcode_summary_tsv", default="tmp/candidate_asv_barcode_summary.tsv")
    parser.add_argument("--global_asv_tsv", default="tmp/global_asv.tsv")
    parser.add_argument("--otu_cell_qc_tsv", default="tmp/otu/otu_cell_qc.tsv")
    parser.add_argument("--stats_json")
    args = parser.parse_args()

    for path in (args.unfiltered_barcode_summary_tsv, args.b_with_ids, args.r1_16s_fastq, args.r2_16s_fastq,
                 args.r1_16s_manifest, args.filtered_r1_fastq, args.unclassified_r2_fastq, args.primers_file):
        if not os.path.exists(path):
            print(f"❌ Error: input file not found: {path}")
            sys.exit(1)
    if args.species_templates and not os.path.exists(args.species_templates):
        print(f"❌ Error: input file not found: {args.species_templates}")
        sys.exit(1)
    ensure_output_directories(args.asv_barcode_summary_tsv, args.candidate_asv_barcode_summary_tsv,
                              args.global_asv_tsv, args.otu_cell_qc_tsv)
    stats = conduct_otu_typing(args)
    if args.stats_json:
        ensure_output_directories(args.stats_json)
        with open(args.stats_json, "w", encoding="utf-8") as handle:
            json.dump(stats, handle, indent=2)
            handle.write("\n")


if __name__ == "__main__":
    main()
