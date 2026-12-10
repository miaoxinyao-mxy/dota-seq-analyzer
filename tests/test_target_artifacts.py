import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "src" / "dota_seq_analyzer"))

import create_ID_packets as packets  # noqa: E402
from target_artifacts import is_linker_junction_artifact, _reverse_complement  # noqa: E402

LINKER = "TCCATCTCATCCCTGCGTGTCA"
TEM_F, TEM_R = "GGTAAGATCCTTGAGAGTTTTCGCCC", "TACGATACGGGAGGGCTTACCATCT"
CTX_F, CTX_R = "GCGATGTGCAGCACCAGTAA", "CACCGCTGCCGGTTTTATC"


def random_seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


class LinkerJunctionArtifactTests(unittest.TestCase):
    # 2026-12-10: Real TEM-assigned read pair from spike-in15 (primer + linker, no TEM sequence).
    TEM_ARTIFACT_R1 = ("GGTAAGATCCTGGCGAGTTTTCGACTTTCGACTGGTGACACGCAGGGATGAGATGGTAAGCCCTCCCGTATCGTA"
                       "CGACACGCAGGGATG")
    TEM_ARTIFACT_R2 = ("TTTGATGGTTGTTTGGCTGGCCCATCTCATCCCTGCGTGTCATACGATACGGGAGGGCTTACCATCTCATCCCTGCGTG"
                       "TCGTACGATACGGGAGGGCTTACCATCTCAT")

    def test_real_tem_artifact_is_flagged(self):
        self.assertTrue(is_linker_junction_artifact(
            self.TEM_ARTIFACT_R1, self.TEM_ARTIFACT_R2, TEM_F, TEM_R, 4, 42))

    def test_target_read_with_insert_is_kept(self):
        insert = random_seq(260, 1)
        r1 = CTX_F + insert
        r2 = random_seq(20, 2) + LINKER + CTX_R + _reverse_complement(insert)
        self.assertFalse(is_linker_junction_artifact(r1, r2, CTX_F, CTX_R, 4, 42))

    def test_short_amplicon_read_through_on_one_side_is_kept(self):
        # R1 reads through a short insert into the reverse primer and linker; R2 has a real insert.
        insert = random_seq(120, 3)
        barcode = random_seq(20, 4)
        r1 = CTX_F + insert + _reverse_complement(barcode + LINKER + CTX_R)
        r2 = barcode + LINKER + CTX_R + _reverse_complement(insert) + _reverse_complement(CTX_F)
        self.assertFalse(is_linker_junction_artifact(r1, r2, CTX_F, CTX_R, 4, 42))

    def test_one_mismatch_in_linker_key_still_flagged(self):
        r2 = self.TEM_ARTIFACT_R2.replace("CATCTCATCCCTGCGTGTCGTAC", "CATCTCACCCCTGCGTGTCGTAC", 1)
        self.assertTrue(is_linker_junction_artifact(self.TEM_ARTIFACT_R1, r2, TEM_F, TEM_R, 4, 42))

    def test_packet_reclassification_moves_artifact_to_unclassified(self):
        primers = ["Primer,F,R,Sub-ARG\n", "16s,CCTACGGGAGGCAGCAGT,GGACTACCAGGGTATCTAATCCTGTT,single\n",
                   f"TEM,{TEM_F},{TEM_R},family\n", f"CTX-M,{CTX_F},{CTX_R},family\n"]
        records = packets.make_primer_records(primers)
        unmatched = [0, 0]
        counts = [0, 0]
        gene = packets._reclassify_artifact(
            [1, 0], self.TEM_ARTIFACT_R1, self.TEM_ARTIFACT_R2, records, 4, 42, unmatched, counts)
        self.assertEqual(unmatched, gene)
        self.assertEqual([1, 0], counts)
        self.assertEqual("16s", packets._reclassify_artifact(
            "16s", self.TEM_ARTIFACT_R1, self.TEM_ARTIFACT_R2, records, 4, 42, unmatched, counts))


if __name__ == "__main__":
    unittest.main()
