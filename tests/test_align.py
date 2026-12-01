"""정렬 방식의 정확성 검사. 표준 모듈(unittest)만 쓴다.

    make test   (= PYTHONPATH=src python3 -m unittest discover -s tests -v)
"""

import random
import unittest

from align.common import Counter
from align.sw import smith_waterman
from seqdata import mutate, random_dna, rng_for, sample_queries


class SmithWatermanTest(unittest.TestCase):
    def test_hand_example_from_midterm_slides(self):
        hit = smith_waterman("ACGTTG", "GACGATGC")
        self.assertEqual(hit.score, 4)
        self.assertEqual((hit.aq, hit.ar), ("ACGTTG", "ACGATG"))
        self.assertEqual((hit.r_start, hit.r_end), (1, 7))

    def test_counts_every_cell(self):
        c = Counter()
        smith_waterman("ACGT" * 5, "TTGCA" * 7, c)
        self.assertEqual(c.dp_cells, 20 * 35)

    def test_empty_and_no_match(self):
        self.assertEqual(smith_waterman("", "ACGT").score, 0)
        self.assertEqual(smith_waterman("AAAA", "CCCC").score, 0)

    def test_exact_substring_scores_its_length(self):
        r = "TTTTACGTACGGATCCTTTT"
        hit = smith_waterman("ACGTACGGATCC", r)
        self.assertEqual(hit.score, 12)
        self.assertEqual((hit.r_start, hit.r_end), (4, 16))


class DataTest(unittest.TestCase):
    def test_mutate_without_mutation_is_identity(self):
        rng = random.Random(1)
        s = random_dna(500, rng)
        self.assertEqual(mutate(s, 0.0, rng), s)

    def test_mutation_rate_is_close_to_p(self):
        rng = random.Random(2)
        s = "A" * 20000
        t = mutate(s, 0.2, rng, indel_ratio=0.0)
        self.assertAlmostEqual(sum(c != "A" for c in t) / len(t), 0.2, delta=0.01)

    def test_same_seed_gives_same_queries(self):
        ref = random_dna(2000, rng_for("t", "ref"))
        a = sample_queries(ref, 200, 0.1, 5, rng_for("t", "q"))
        b = sample_queries(ref, 200, 0.1, 5, rng_for("t", "q"))
        self.assertEqual(a, b)

    def test_unmutated_query_is_found_at_its_source(self):
        ref = random_dna(2000, rng_for("t", "ref2"))
        for qd in sample_queries(ref, 200, 0.0, 3, rng_for("t", "q2")):
            hit = smith_waterman(qd["seq"], ref)
            self.assertEqual((hit.score, hit.r_start, hit.r_end), (200, qd["start"], qd["end"]))


if __name__ == "__main__":
    unittest.main()
