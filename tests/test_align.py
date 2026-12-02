"""정렬 방식의 정확성 검사. 표준 모듈(unittest)만 쓴다.

    make test   (= PYTHONPATH=src python3 -m unittest discover -s tests -v)
"""

import random
import unittest
from functools import lru_cache

from align.blast_like import _extend, blast_align
from align.common import Counter
from align.scoring import GAP, sub
from align.fasta_like import fasta_align
from align.kmer_index import build_index
from align.sw import banded_sw, smith_waterman
from seqdata import mutate, random_dna, rng_for, sample_queries


def brute_local_score(q, r):
    """지역 정렬의 정의 그대로: 모든 부분 문자열 쌍의 전역 정렬 점수 중 최댓값.

    SW와는 다른 방식(재귀 + 메모)이라 SW 구현의 독립적인 기준이 된다.
    """
    best = 0
    for a in range(len(q) + 1):
        for b in range(a, len(q) + 1):
            for c in range(len(r) + 1):
                for d in range(c, len(r) + 1):
                    best = max(best, _global(q[a:b], r[c:d]))
    return best


@lru_cache(maxsize=None)
def _global(x, y):
    if not x:
        return GAP * len(y)
    if not y:
        return GAP * len(x)
    return max(_global(x[1:], y[1:]) + sub(x[0], y[0]),
               _global(x[1:], y) + GAP,
               _global(x, y[1:]) + GAP)


class SmithWatermanTest(unittest.TestCase):
    def test_hand_example_from_midterm_slides(self):
        hit = smith_waterman("ACGTTG", "GACGATGC")
        self.assertEqual(hit.score, 4)
        self.assertEqual((hit.aq, hit.ar), ("ACGTTG", "ACGATG"))
        self.assertEqual((hit.r_start, hit.r_end), (1, 7))

    def test_matches_brute_force_on_tiny_inputs(self):
        rng = random.Random(7)
        for _ in range(300):
            q = random_dna(rng.randint(0, 6), rng)
            r = random_dna(rng.randint(0, 6), rng)
            self.assertEqual(smith_waterman(q, r).score, brute_local_score(q, r), (q, r))

    def test_counts_every_cell(self):
        c = Counter()
        smith_waterman("ACGT" * 5, "TTGCA" * 7, c)
        self.assertEqual(c.dp_cells, 20 * 35)

    def test_empty_and_no_match(self):
        self.assertEqual(smith_waterman("", "ACGT").score, 0)
        self.assertEqual(smith_waterman("AAAA", "CCCC").score, 0)

    def test_full_width_band_equals_full_table(self):
        rng = random.Random(11)
        for _ in range(100):
            q = random_dna(rng.randint(1, 30), rng)
            r = random_dna(rng.randint(1, 60), rng)
            full = smith_waterman(q, r)
            band = banded_sw(q, r, -len(q), len(r))
            self.assertEqual(band.score, full.score, (q, r))

    def test_narrow_band_never_beats_full_table(self):
        rng = random.Random(12)
        for _ in range(100):
            r = random_dna(200, rng)
            q = mutate(r[50:110], 0.2, rng)
            w = rng.randint(0, 8)
            self.assertLessEqual(banded_sw(q, r, 50 - w, 50 + w).score, smith_waterman(q, r).score)

    def test_exact_substring_scores_its_length(self):
        r = "TTTTACGTACGGATCCTTTT"
        hit = smith_waterman("ACGTACGGATCC", r)
        self.assertEqual(hit.score, 12)
        self.assertEqual((hit.r_start, hit.r_end), (4, 16))


class FastaLikeTest(unittest.TestCase):
    def setUp(self):
        self.ref = random_dna(3000, rng_for("t", "fasta"))
        self.index = build_index(self.ref, 6)

    def test_exact_query_is_found_with_full_score(self):
        for s in (0, 1234, 2800):
            hit = fasta_align(self.ref[s:s + 200], self.ref, self.index, 6)
            self.assertEqual((hit.score, hit.r_start, hit.r_end), (200, s, s + 200))

    def test_never_beats_smith_waterman(self):
        for qd in sample_queries(self.ref, 200, 0.3, 10, rng_for("t", "fq")):
            hit = fasta_align(qd["seq"], self.ref, self.index, 6)
            self.assertLessEqual(hit.score if hit else 0, smith_waterman(qd["seq"], self.ref).score)

    def test_no_shared_kmer_means_no_hit(self):
        self.assertIsNone(fasta_align("C" * 200, "A" * 500, build_index("A" * 500, 6), 6))


class BlastLikeTest(unittest.TestCase):
    def setUp(self):
        self.ref = random_dna(3000, rng_for("t", "blast"))
        self.index = build_index(self.ref, 11)

    def test_extension_stops_after_xdrop(self):
        # 씨앗 뒤로 일치 5개, 그다음 불일치가 이어진다
        r = "ACGTACGTACG" + "TTTTT" + "AAAAAAAA"
        q = "ACGTACGTACG" + "TTTTT" + "CCCCCCCC"
        c = Counter()
        score, qs, qe = _extend(q, r, 0, 0, 11, xdrop=3, counter=c)
        self.assertEqual((score, qs, qe), (16, 0, 16))
        self.assertEqual(c.ext_steps, 5 + 4)  # 일치 5 + 불일치 4번째에서 멈춤

    def test_exact_query_is_found_with_full_score(self):
        for s in (0, 1234, 2800):
            hit = blast_align(self.ref[s:s + 200], self.ref, self.index, 11)
            self.assertEqual((hit.score, hit.r_start, hit.r_end), (200, s, s + 200))

    def test_never_beats_smith_waterman(self):
        for qd in sample_queries(self.ref, 200, 0.3, 10, rng_for("t", "bq")):
            hit = blast_align(qd["seq"], self.ref, self.index, 11)
            self.assertLessEqual(hit.score if hit else 0, smith_waterman(qd["seq"], self.ref).score)

    def test_no_shared_kmer_means_no_hit(self):
        self.assertIsNone(blast_align("C" * 200, "A" * 500, build_index("A" * 500, 11), 11))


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
