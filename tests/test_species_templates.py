"""Species templates: core extraction from full 16S sequences, closest-species assignment, ties and cell QC."""
import random
import shutil
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src/dota_seq_analyzer"))
import otu_typing as ot  # noqa: E402

RNG = random.Random(11)
FWD, REV = "CCTACGGGAGGCAGCAGT", "GGACTACCAGGGTATCTAATCCTGTT"


def dna(n):
    return "".join(RNG.choice("ACGT") for _ in range(n))


def mutate(seq, *positions):
    swap = {"A": "C", "C": "A", "G": "T", "T": "G"}
    return "".join(swap[b] if i in positions else b for i, b in enumerate(seq))


class SpeciesTemplates(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)
        self.root = Path(self.dir.name)
        self.primers = self.root / "primers.csv"
        self.primers.write_text(f"Primer,F,R,Mode\n16s,{FWD},{REV},\nTEM,CCCC,GGGG,\n")
        self.insert = dna(400)
        self.gene = dna(40) + FWD + self.insert + ot.reverse_complement(REV) + dna(40)

    def load(self, *records):
        path = self.root / "t.fa"
        path.write_text("".join(f">{n}\n{s}\n" for n, s in records))
        return ot.load_templates(path, self.primers)

    def test_core_equals_read_core_on_either_strand(self):
        r1 = FWD + self.insert
        r2 = "A" * ot.at.R2_PRIMER_START + REV + ot.reverse_complement(self.insert)
        fwd_off, rev_off = ot.at.core_offsets(FWD, REV)
        expected = ot.at.extract_core(r1, r2, len(FWD) + fwd_off, ot.at.R2_PRIMER_START + len(REV) + rev_off).replace("|", "")
        self.assertEqual(self.load(("A b", self.gene)), [("A b", expected)])
        self.assertEqual(self.load(("A b", ot.reverse_complement(self.gene))), [("A b", expected)])

    def test_bad_templates_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "primer sites"):
            self.load(("A", self.insert))
        with self.assertRaisesRegex(ValueError, "cannot be told apart"):
            self.load(("A", self.gene), ("B", self.gene))
        with self.assertRaisesRegex(ValueError, "not allowed"):
            self.load(("A|B", self.gene))
        self.assertEqual(len(self.load(("A", self.gene), ("A", self.gene))), 1)

    def _map(self, templates, hits, cores):
        def fake(vsearch, log, *arguments, threads=1):
            (self.root / "map.tsv").write_text("".join(f"{q}\t{t}\t{i}\n" for q, t, i in hits))
        with mock.patch.object(ot, "run_vsearch", fake):
            return ot.map_to_templates([("BC", 9, Counter(cores))], templates, str(self.root), "vsearch", 1, "log")

    def test_closest_species_ties_and_copies(self):
        templates = [("A", "AAAA"), ("B", "CCCC"), ("A", "GGGG")]
        hits = [("u0;size=5", "t0", 99.0), ("u0;size=5", "t1", 100.0),   # B is closer
                ("u1;size=4", "t0", 98.0), ("u1;size=4", "t1", 98.0),    # tied between A and B
                ("u2;size=3", "t0", 98.0), ("u2;size=3", "t2", 98.0)]    # two copies of A are not a tie
        _, size, assignment, tied, stats = self._map(templates, hits, {"s0": 5, "s1": 4, "s2": 3, "s3": 2})
        self.assertEqual(assignment, {"s0": "B", "s2": "A"})
        self.assertEqual(tied, {"s1": {"A", "B"}})
        self.assertEqual((size["A"], size["B"], stats["core_reads_tied"]), (3, 5, 4))

    @unittest.skipUnless(shutil.which("vsearch"), "vsearch not on PATH")
    def test_with_vsearch_separates_relatives_above_97_percent(self):
        a = dna(140)
        b = mutate(a, 20, 60)  # 98.6% identical: one 97% OTU
        other = dna(140)
        templates = [("A", a), ("B", b)]
        cores = {a: 9, b: 8, mutate(a, 100): 3, mutate(a, 20): 2, other: 1}
        _, _, assignment, tied, _ = ot.map_to_templates(
            [("BC", 23, Counter(cores))], templates, str(self.root), shutil.which("vsearch"), 1, str(self.root / "log"))
        self.assertEqual(assignment, {a: "A", b: "B", mutate(a, 100): "A"})
        self.assertEqual(tied, {mutate(a, 20): {"A", "B"}})


if __name__ == "__main__":
    unittest.main()
