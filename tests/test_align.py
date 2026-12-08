"""세 정렬 방식의 정확성 검사. 표준 모듈(unittest)만 쓴다.

    make test   (= PYTHONPATH=src python3 -m unittest discover -s tests -v)

검사는 METHODS 표를 훑는다. 방식을 하나 더 넣으면 같은 검사를 받는다.
"""

import itertools
import math
import random
import unittest
from functools import lru_cache

from align import METHODS, Counter, build_index, index_k, run
from align.blast_like import _extend
from align.scoring import GAP, score_alignment, sub
from align.sw import banded_sw, smith_waterman
from seqdata import mutate, random_dna, rng_for, sample_queries
from theory import ka_lambda, random_hits, random_hsp_tail, seed_prob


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


def overlap_frac(hit, start, end):
    if hit is None:
        return 0.0
    return max(0, min(hit.r_end, end) - max(hit.r_start, start)) / (end - start)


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


class AllMethodsTest(unittest.TestCase):
    """METHODS 표의 모든 방식에 같은 검사를 한다."""

    def setUp(self):
        self.rng = rng_for("tests", "all-methods")
        self.ref = random_dna(3000, self.rng)
        self.index = {k: build_index(self.ref, k) for k in {index_k(m) for m in METHODS} if k}

    def _run(self, method, q):
        k = index_k(method)
        return run(method, q, self.ref, index=self.index.get(k))

    def test_exact_query_is_found_with_full_score(self):
        for s in (0, 1234, 2800):
            q = self.ref[s:s + 200]
            for method in METHODS:
                hit = self._run(method, q)
                self.assertEqual(hit.score, 200, method)
                self.assertEqual((hit.r_start, hit.r_end), (s, s + 200), method)

    def test_reported_score_matches_rescored_alignment(self):
        for qd in sample_queries(self.ref, 200, 0.15, 10, self.rng):
            for method in METHODS:
                hit = self._run(method, qd["seq"])
                if hit is None:
                    continue
                self.assertEqual(score_alignment(hit.aq, hit.ar), hit.score, method)
                self.assertEqual(hit.aq.replace("-", ""), qd["seq"][hit.q_start:hit.q_end], method)
                self.assertEqual(hit.ar.replace("-", ""), self.ref[hit.r_start:hit.r_end], method)

    def test_heuristics_never_beat_smith_waterman(self):
        for qd in sample_queries(self.ref, 200, 0.3, 10, self.rng):
            best = smith_waterman(qd["seq"], self.ref).score
            for method in METHODS:
                hit = self._run(method, qd["seq"])
                score = hit.score if hit else 0
                self.assertLessEqual(score, best, method)

    def test_low_mutation_queries_are_found(self):
        for qd in sample_queries(self.ref, 200, 0.05, 10, self.rng):
            for method in METHODS:
                hit = self._run(method, qd["seq"])
                self.assertGreaterEqual(overlap_frac(hit, qd["start"], qd["end"]), 0.5, method)

    def test_masking_skips_only_overfrequent_kmers(self):
        q = self.ref[1000:1200]
        poly_a = "A" * 500
        for method in METHODS:
            k = index_k(method)
            if not k:
                continue
            # 무작위 참조에는 50번 넘게 나오는 k-mer가 없으므로 결과가 그대로여야 한다
            self.assertEqual(run(method, q, self.ref, index=self.index[k], max_occ=50).score, 200)
            c = Counter()
            self.assertIsNone(run(method, "A" * 200, poly_a, counter=c, max_occ=50))
            self.assertEqual((c.seed_hits, c.masked), (0, c.kmer_lookups))


class IndelDriftTest(unittest.TestCase):
    """질의 가운데에 30bp 삭제가 있으면 정렬이 대각선 30칸을 건너간다."""

    def setUp(self):
        rng = random.Random(21)
        self.ref = random_dna(3000, rng)
        self.q = self.ref[1000:1100] + self.ref[1130:1230]
        self.best = smith_waterman(self.q, self.ref)

    def test_optimum_bridges_the_deletion(self):
        # 100 + 100 - 30*2 = 140: 갭을 내고 두 반쪽을 잇는 편이 한쪽(100)보다 낫다
        self.assertEqual(self.best.score, 140)
        self.assertEqual((self.best.r_start, self.best.r_end), (1000, 1230))

    def test_blast_window_covers_the_drift(self):
        self.assertEqual(run("blast", self.q, self.ref).score, self.best.score)

    def test_fasta_band_cannot_cross_a_gap_wider_than_the_band(self):
        # 띠 반폭 16 < 30 이므로 두 반쪽이 서로 다른 후보 대각선이 된다 (알려진 한계)
        self.assertEqual(run("fasta", self.q, self.ref).score, 100)


class BlastExtensionTest(unittest.TestCase):
    def test_extension_stops_after_xdrop(self):
        # 씨앗 뒤로 일치 5개, 그다음 불일치가 이어진다
        r = "ACGTACGTACG" + "TTTTT" + "AAAAAAAA"
        q = "ACGTACGTACG" + "TTTTT" + "CCCCCCCC"
        c = Counter()
        score, qs, qe = _extend(q, r, 0, 0, 11, xdrop=3, counter=c)
        self.assertEqual((score, qs, qe), (16, 0, 16))
        self.assertEqual(c.ext_steps, 5 + 4)  # 일치 5 + 불일치 4번째에서 멈춤

    def test_no_seed_means_no_hit(self):
        r = "A" * 500
        q = "C" * 200
        self.assertIsNone(run("blast", q, r))
        self.assertIsNone(run("fasta", q, r))

    def test_min_hsp_skips_weak_candidates(self):
        ref = random_dna(20000, random.Random(2))
        q = ref[5000:5200]
        # 질의 일부 12bp를 다른 곳에 심어 점수가 낮은 가짜 HSP를 만든다
        ref = ref[:15000] + q[50:62] + ref[15012:]
        idx = build_index(ref, 11)
        c0, c1 = Counter(), Counter()
        h0 = run("blast", q, ref, index=idx, counter=c0)
        h1 = run("blast", q, ref, index=idx, counter=c1, min_hsp=16)
        self.assertGreaterEqual(c0.candidates, 2)
        self.assertEqual(c1.candidates, 1)
        self.assertEqual((h1.score, h1.r_start, h1.r_end), (h0.score, h0.r_start, h0.r_end))


class DataAndTheoryTest(unittest.TestCase):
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

    def test_random_hsp_tail_matches_simulation(self):
        rng = random.Random(7)
        n = 5000
        scores = []
        for _ in range(n):
            seed = random_dna(11, rng)
            left = random_dna(40, rng)
            # 맨 왼쪽 씨앗만 늘리므로 바로 앞 칸은 불일치로 만든다
            other = random_dna(39, rng) + rng.choice([b for b in "ACGT" if b != left[-1]])
            q = left + seed + random_dna(40, rng)
            r = other + seed + random_dna(40, rng)
            scores.append(_extend(q, r, 40, 40, 11, 10, Counter())[0])
        for t, delta in ((13, 0.02), (14, 0.015)):
            self.assertAlmostEqual(sum(x >= t for x in scores) / n, random_hsp_tail(t), delta=delta)

    def test_seed_prob_matches_enumeration(self):
        for L, k, q in [(6, 3, 0.7), (8, 2, 0.5), (7, 4, 0.9)]:
            exact = 0.0
            for bits in itertools.product((0, 1), repeat=L):
                run_len = best = 0
                for b in bits:
                    run_len = run_len + 1 if b else 0
                    best = max(best, run_len)
                if best >= k:
                    exact += math.prod(q if b else 1 - q for b in bits)
            self.assertAlmostEqual(seed_prob(L, k, q), exact, places=12)

    def test_seed_prob_matches_midterm_numbers(self):
        self.assertAlmostEqual(seed_prob(200, 11, 0.7), 0.706, places=3)
        self.assertAlmostEqual(seed_prob(200, 11, 0.6), 0.246, places=3)

    def test_random_hits_and_lambda(self):
        self.assertAlmostEqual(random_hits(200, 10000, 8), 29.4, places=1)
        self.assertAlmostEqual(ka_lambda(), math.log(3), places=9)


if __name__ == "__main__":
    unittest.main()
