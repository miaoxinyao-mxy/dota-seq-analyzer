"""Regression tests for 16S ASV cores anchored to the recorded primer ends (2026-12-03).

Synthetic read pairs carry a known true core:
  R1 = stagger + 16S-F + insert                      true R1 core = insert[12:102]
  R2 = barcode + linker + 16S-R + revcomp(insert)    true R2 core = revcomp(insert)[2:52]
Cases: 19/20/21-nt barcodes, primer substitutions/indels, linker errors (alone and combined
with off-length barcodes), and genuine 1-bp core variants. Every case must be accepted by the
unchanged upstream acceptance rule and yield exactly the true core.
"""
import io
import random
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "src" / "dota_seq_analyzer"))

import asv_typing_revised as asv  # noqa: E402
import canonical_results  # noqa: E402
import create_ID_packets as packets  # noqa: E402
import extract_16s_reads as extract  # noqa: E402
from algorithm_config import (  # noqa: E402
    PRIMER_MAX_MISMATCHES, PRIMER_MAX_SHIFT, R2_LINKER_SEQUENCE, R2_PRIMER_START,
)
from helper_functions import (  # noqa: E402
    SIXTEEN_S_MANIFEST_COLUMNS, SIXTEEN_S_MANIFEST_LEGACY_COLUMNS, parse_16s_manifest_header,
)

FWD = "CCTACGGGAGGCAGCAGT"
REV = "GGACTACCAGGGTATCTAATCCTGTT"
LINKER = R2_LINKER_SEQUENCE
SUB = {"A": "C", "C": "G", "G": "T", "T": "A"}
_rng = random.Random(20261203)
INSERT = "".join(_rng.choice("ACGT") for _ in range(420))


def revcomp(seq):
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def substitute(seq, *positions):
    seq = list(seq)
    for position in positions:
        seq[position] = SUB[seq[position]]
    return "".join(seq)


def delete(seq, *positions):
    return "".join(base for i, base in enumerate(seq) if i not in positions)


def insert_base(seq, position, base="A"):
    return seq[:position] + base + seq[position:]


GARBLED = substitute(LINKER, 1, 4, 7, 10, 13, 16, 18, 20)

# name: (barcode length, F primer, linker, R primer, R1-core variant pos, R2-core variant pos)
CASES = {
    "perfect, 20-nt barcode": (20, FWD, LINKER, REV, None, None),
    "19-nt barcode": (19, FWD, LINKER, REV, None, None),
    "21-nt barcode": (21, FWD, LINKER, REV, None, None),
    "F primer 1 substitution": (20, substitute(FWD, 6), LINKER, REV, None, None),
    "F primer 1-nt deletion": (20, delete(FWD, 8), LINKER, REV, None, None),
    "F primer 1-nt insertion": (20, insert_base(FWD, 8, "T"), LINKER, REV, None, None),
    "F primer 2-nt deletion": (20, delete(FWD, 5, 11), LINKER, REV, None, None),
    "R primer 1 substitution": (20, FWD, LINKER, substitute(REV, 10), None, None),
    "R primer 1-nt deletion": (20, FWD, LINKER, delete(REV, 12), None, None),
    "R primer 1-nt insertion": (20, FWD, LINKER, insert_base(REV, 12, "C"), None, None),
    "R primer 3 substitutions": (20, FWD, LINKER, substitute(REV, 5, 12, 19), None, None),
    "linker 1 substitution": (20, FWD, substitute(LINKER, 10), REV, None, None),
    "linker 3 substitutions": (20, FWD, substitute(LINKER, 3, 10, 17), REV, None, None),
    "linker 1-nt deletion": (20, FWD, delete(LINKER, 10), REV, None, None),
    "linker 1-nt insertion": (20, FWD, insert_base(LINKER, 10, "G"), REV, None, None),
    "linker 2-nt deletion": (20, FWD, delete(LINKER, 6, 14), REV, None, None),
    "linker garbled (8 substitutions)": (20, FWD, GARBLED, REV, None, None),
    "19-nt barcode + linker 1 substitution": (19, FWD, substitute(LINKER, 10), REV, None, None),
    "21-nt barcode + R primer deletion": (21, FWD, LINKER, delete(REV, 12), None, None),
    "19-nt barcode + linker garbled": (19, FWD, GARBLED, REV, None, None),
    "21-nt barcode + linker garbled": (21, FWD, GARBLED, REV, None, None),
    "21-nt barcode + linker 4 subs + R primer 3 subs":
        (21, FWD, substitute(LINKER, 2, 8, 14, 19), substitute(REV, 5, 12, 19), None, None),
    "1-bp variant in R1 core": (20, FWD, LINKER, REV, 40, None),
    "1-bp variant in R2 core": (20, FWD, LINKER, REV, None, 25),
    "1-bp variant in R1 core + 19-nt barcode": (19, FWD, LINKER, REV, 40, None),
    "1-bp variant in R2 core + 21-nt barcode + linker garbled": (21, FWD, GARBLED, REV, None, 25),
}
INTACT_LINKER_CASES = {name for name, case in CASES.items() if case[2] == LINKER}


def make_pair(case, stagger, read_length, rng):
    barcode_length, fwd, linker, rev, r1_variant, r2_variant = case
    insert = INSERT
    if r1_variant is not None:
        insert = substitute(insert, 12 + r1_variant)
    insert_rc = revcomp(insert)
    if r2_variant is not None:
        insert_rc = substitute(insert_rc, 2 + r2_variant)
    random_bases = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    r1 = (random_bases(stagger) + fwd + insert)[:read_length]
    r2 = (random_bases(barcode_length) + linker + rev + insert_rc)[:read_length]
    return r1, r2, insert[12:102] + "|" + insert_rc[2:52]


def core_from_coordinates(r1, r2, r1_primer_end, r2_primer_end):
    r1_offset, r2_offset = asv.core_offsets(FWD, REV)
    return asv.extract_core(r1, r2, r1_primer_end + r1_offset, r2_primer_end + r2_offset)


def upstream_accepts(r1, r2):
    """The acceptance rule used before primer coordinates were recorded."""
    return (extract.find_16s_r1_primer_start(r1, FWD, PRIMER_MAX_MISMATCHES) is not None
            and extract.check_primer_match_seq(
                r2, REV, PRIMER_MAX_SHIFT, PRIMER_MAX_MISMATCHES, R2_PRIMER_START))


def locate(r1, r2):
    return extract.locate_16s_primers(
        r1, r2, FWD, REV, PRIMER_MAX_SHIFT, PRIMER_MAX_MISMATCHES, R2_PRIMER_START)


class SyntheticPrimerEndCoreTests(unittest.TestCase):
    def test_synthetic_cases_yield_the_true_core(self):
        for name, case in CASES.items():
            rng = random.Random(name)
            for read_length in (150, 300):
                for stagger in (0, 4, 5, 8):
                    for _ in range(5):
                        r1, r2, truth = make_pair(case, stagger, read_length, rng)
                        with self.subTest(case=name, stagger=stagger, read_length=read_length):
                            self.assertTrue(upstream_accepts(r1, r2))
                            coordinates = locate(r1, r2)
                            self.assertIsNotNone(coordinates)
                            self.assertEqual(stagger, coordinates[0])
                            self.assertEqual(
                                truth, core_from_coordinates(r1, r2, coordinates[1], coordinates[3]))
                            if name in INTACT_LINKER_CASES:
                                self.assertEqual(case[0], coordinates[4])
                                self.assertEqual(0, coordinates[5])

    def test_genuine_1bp_variants_stay_distinct(self):
        rng = random.Random("variants")
        for barcode_length, linker in ((19, LINKER), (20, LINKER), (21, GARBLED)):
            reference = (barcode_length, FWD, linker, REV, None, None)
            for variant in ((barcode_length, FWD, linker, REV, 40, None),
                            (barcode_length, FWD, linker, REV, None, 25)):
                cores = []
                for case in (reference, variant):
                    r1, r2, truth = make_pair(case, 4, 300, rng)
                    coordinates = locate(r1, r2)
                    core = core_from_coordinates(r1, r2, coordinates[1], coordinates[3])
                    self.assertEqual(truth, core)
                    cores.append(core)
                self.assertEqual(1, sum(a != b for a, b in zip(*cores)))

    def test_primer_ends_follow_primer_indels(self):
        rng = random.Random("ends")
        r1, r2, _ = make_pair(CASES["F primer 1-nt deletion"], 5, 300, rng)
        self.assertEqual(5 + len(FWD) - 1, locate(r1, r2)[1])
        r1, r2, _ = make_pair(CASES["21-nt barcode + R primer deletion"], 0, 300, rng)
        self.assertEqual(21 + len(LINKER) + len(REV) - 1, locate(r1, r2)[3])


class AcceptanceIsUnchangedTests(unittest.TestCase):
    def test_r2_primer_located_iff_upstream_check_passes(self):
        rng = random.Random("acceptance")
        for _ in range(3000):
            rev = REV
            for _ in range(rng.randrange(0, 7)):
                position = rng.randrange(len(rev))
                kind = rng.choice("sdi")
                if kind == "s":
                    rev = substitute(rev, position)
                elif kind == "d":
                    rev = delete(rev, position)
                else:
                    rev = insert_base(rev, position, rng.choice("ACGT"))
            barcode = "".join(rng.choice("ACGT") for _ in range(rng.choice((14, 18, 19, 20, 21, 24))))
            r2 = barcode + LINKER + rev + revcomp(INSERT)[:120]
            self.assertEqual(
                extract.check_primer_match_seq(
                    r2, REV, PRIMER_MAX_SHIFT, PRIMER_MAX_MISMATCHES, R2_PRIMER_START),
                extract.locate_primer_match(
                    r2, REV, PRIMER_MAX_SHIFT, PRIMER_MAX_MISMATCHES, R2_PRIMER_START) is not None)

    def test_r1_primer_end_exists_for_every_accepted_start(self):
        rng = random.Random("r1")
        for _ in range(2000):
            fwd = FWD
            for _ in range(rng.randrange(0, 6)):
                position = rng.randrange(len(fwd))
                fwd = rng.choice((substitute(fwd, position), delete(fwd, position),
                                  insert_base(fwd, position, rng.choice("ACGT"))))
            r1 = "".join(rng.choice("ACGT") for _ in range(rng.choice((0, 4, 5, 8)))) + fwd + INSERT[:200]
            start = extract.find_16s_r1_primer_start(r1, FWD, PRIMER_MAX_MISMATCHES)
            if start is not None:
                self.assertIsNotNone(extract.locate_16s_r1_primer_end(
                    r1, FWD, start, PRIMER_MAX_MISMATCHES))


class ManifestCompatibilityTests(unittest.TestCase):
    def _reads(self):
        rng = random.Random("manifest")
        pairs = []
        for index, name in enumerate(CASES):
            r1, r2, truth = make_pair(CASES[name], (0, 4, 5, 8)[index % 4], 300, rng)
            pairs.append((f"read{index}", r1, r2, truth))
        return pairs

    def _write_inputs(self, tmp, pairs):
        primers = tmp / "primers.csv"
        primers.write_text(f"Primer,F,R,Mode\n16s,{FWD},{REV},single\n")
        for mate, column in (("R1", 1), ("R2", 2)):
            with open(tmp / f"{mate}.fastq", "w") as handle:
                for pair in pairs:
                    handle.write(f"@{pair[0]} 1:N:0:x\n{pair[column]}\n+\n{'I' * len(pair[column])}\n")
        names = ("only_R1", "only_R2", "kraken_R1", "kraken_R2")
        outputs = [str(tmp / f"{name}.fastq") for name in names]
        manifest = tmp / "manifest.tsv"
        extract.create_16s_only_fastq(
            str(tmp / "R1.fastq"), str(tmp / "R2.fastq"), *outputs, str(manifest), str(primers),
            max_shift=PRIMER_MAX_SHIFT, max_mm=PRIMER_MAX_MISMATCHES,
            primer_start_num=R2_PRIMER_START, analysis_workers=1)
        return manifest

    def test_new_and_legacy_manifests_give_identical_cores(self):
        pairs = self._reads()
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            manifest = self._write_inputs(tmp, pairs)
            lines = manifest.read_text().splitlines()
            self.assertEqual("\t".join(SIXTEEN_S_MANIFEST_COLUMNS), lines[0])
            legacy = tmp / "legacy.tsv"
            legacy.write_text("\n".join("\t".join(line.split("\t")[:3]) for line in lines) + "\n")

            current = asv.read_16s_manifest(str(manifest))
            old = asv.read_16s_manifest(str(legacy))
            self.assertEqual(len(pairs), len(current))
            for read_id, r1, r2, truth in pairs:
                start, r1_end, r2_end = current[read_id]
                self.assertEqual((start, None, None), old[read_id])
                legacy_ends = asv.locate_16s_primer_ends(r1, r2, start, FWD, REV)
                self.assertEqual((r1_end, r2_end), legacy_ends)
                self.assertEqual(truth, core_from_coordinates(r1, r2, r1_end, r2_end))

            self.assertEqual(canonical_results._read_stagger_counts(manifest),
                             canonical_results._read_stagger_counts(legacy))
            for path in (manifest, legacy):
                with open(path) as handle:
                    reader = packets.Ordered16SManifest(handle)
                    starts = [reader.consume_for_read(i, pair[0]) for i, pair in enumerate(pairs)]
                    reader.assert_finished()
                self.assertEqual([current[pair[0]][0] for pair in pairs], starts)

    def test_parallel_and_serial_manifests_match(self):
        pairs = self._reads()
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            serial = self._write_inputs(tmp, pairs).read_text()
            records = [(i, f"@{p[0]}", f"@{p[0]}", p[1], p[2], "I" * len(p[1]), "I" * len(p[2]))
                       for i, p in enumerate(pairs)]
            extract._initialize_16s_worker(FWD, REV, PRIMER_MAX_SHIFT, PRIMER_MAX_MISMATCHES,
                                           R2_PRIMER_START)
            _, coordinates = extract._classify_16s_chunk(records)
            manifest = io.StringIO()
            sinks = [io.StringIO() for _ in range(4)]
            for record, coords in zip(records, coordinates):
                extract._write_16s_record(record, coords, FWD, REV, R2_PRIMER_START, *sinks, manifest)
            self.assertEqual(serial.splitlines()[1:], manifest.getvalue().splitlines())

    def test_header_validation(self):
        self.assertEqual(SIXTEEN_S_MANIFEST_LEGACY_COLUMNS,
                         parse_16s_manifest_header("read_index\tread_id\tr1_primer_start\n"))
        self.assertEqual(SIXTEEN_S_MANIFEST_COLUMNS,
                         parse_16s_manifest_header("\t".join(SIXTEEN_S_MANIFEST_COLUMNS)))
        with self.assertRaises(ValueError):
            parse_16s_manifest_header("read_index\tread_id\n")


if __name__ == "__main__":
    unittest.main()
