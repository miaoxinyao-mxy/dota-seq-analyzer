"""Target-sequence clustering: shifted copies merge into their own cluster; real variants stay separate."""
import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src/dota_seq_analyzer"))
import sub_arg_database_revised as sub  # noqa: E402

RNG = random.Random(7)


def dna(n):
    return "".join(RNG.choice("ACGT") for _ in range(n))


def pair(template, r1_shift=0, r2_shift=0):
    """90 + 50 nt cores; templates have 5 spare bases around each core."""
    return template[5 + r1_shift:95 + r1_shift] + "|" + template[105 + r2_shift:155 + r2_shift]


def reads(prefix, n):
    return [f"{prefix}{i}|BC" for i in range(n)]


def cluster(seqs, max_mm=0, max_shift=2):
    seqs = {s: list(ids) for s, ids in seqs.items()}
    return sub.cluster_sub_arg_seqs(["g"], [seqs], [0], max_mm, max_shift)[0]


class TargetSequenceClustering(unittest.TestCase):
    def setUp(self):
        self.a, self.b = dna(165), dna(165)

    def test_shifted_copy_merges_when_gene_has_two_sequences(self):
        out = cluster({pair(self.a): reads("a", 9), pair(self.b): reads("b", 8),
                       pair(self.a, 1): reads("as", 2), pair(self.b, 0, -2): reads("bs", 1)})
        self.assertEqual({s: len(i) for s, i in out.items()}, {pair(self.a): 11, pair(self.b): 9})

    def test_single_base_variant_stays_separate(self):
        core = pair(self.a)
        variant = core[:40] + ("A" if core[40] != "A" else "C") + core[41:]
        self.assertEqual(len(cluster({core: reads("a", 9), variant: reads("v", 5)})), 2)

    def test_shift_beyond_limit_stays_separate(self):
        self.assertEqual(len(cluster({pair(self.a): reads("a", 9), pair(self.a, 3): reads("s", 2)})), 2)

    def test_boundary_blocks_chaining(self):
        # -2 and +2 both match the dominant sequence but are 4 apart, so they may not share its cluster
        out = cluster({pair(self.a): reads("a", 9), pair(self.a, 2): reads("p", 3), pair(self.a, -2): reads("m", 2)})
        self.assertEqual({s: len(i) for s, i in out.items()}, {pair(self.a): 12, pair(self.a, -2): 2})

    def test_no_reads_lost_and_index_equals_full_scan(self):
        class Full(sub.ShiftIndex):
            def candidates(self, seq):
                return list(self.order)
        original = sub.ShiftIndex
        for _ in range(60):
            templates = [dna(165) for _ in range(3)] + ["ACAC" * 42]
            seqs = {}
            for i in range(25):
                t = RNG.choice(templates)
                s = pair(t, RNG.randint(-4, 4), RNG.randint(-4, 4))
                if RNG.random() < .1:
                    s = s[:-1]
                seqs.setdefault(s, []).extend(reads(f"r{i}_", RNG.randint(1, 5)))
            fast = cluster(seqs)
            sub.ShiftIndex = Full
            try:
                full = cluster(seqs)
            finally:
                sub.ShiftIndex = original
            self.assertEqual(list(fast.items()), list(full.items()))
            self.assertEqual(sorted(sum(fast.values(), [])), sorted(sum(seqs.values(), [])))


if __name__ == "__main__":
    unittest.main()
