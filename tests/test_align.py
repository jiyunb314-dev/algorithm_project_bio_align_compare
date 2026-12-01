"""정렬 방식의 정확성 검사. 표준 모듈(unittest)만 쓴다.

    make test   (= PYTHONPATH=src python3 -m unittest discover -s tests -v)
"""

import unittest

from align.common import Counter
from align.sw import smith_waterman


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


if __name__ == "__main__":
    unittest.main()
