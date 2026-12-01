"""Smith-Waterman 지역 정렬 (Smith & Waterman, 1981).

H[i][j] = max(0, H[i-1][j-1] + s(q_i, r_j), H[i-1][j] + GAP, H[i][j-1] + GAP)

표 H와 함께 각 칸이 어디서 왔는지(P)를 저장해 두고, 가장 큰 칸에서부터
0이 나올 때까지 거꾸로 따라간다.
"""

from .common import Counter, Hit
from .scoring import GAP, sub

STOP, DIAG, UP, LEFT = 0, 1, 2, 3


def smith_waterman(q, r, counter=None):
    """질의 q와 참조 r 전체에 대해 최적 지역 정렬을 구한다. 시간·공간 O(mn)."""
    m, n = len(q), len(r)
    if counter is None:
        counter = Counter()
    counter.dp_cells += m * n

    H = [[0] * (n + 1) for _ in range(m + 1)]
    P = [[STOP] * (n + 1) for _ in range(m + 1)]
    best, bi, bj = 0, 0, 0
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            d = H[i - 1][j - 1] + sub(q[i - 1], r[j - 1])
            u = H[i - 1][j] + GAP
            left = H[i][j - 1] + GAP
            h, p = 0, STOP
            if d > h:
                h, p = d, DIAG
            if u > h:
                h, p = u, UP
            if left > h:
                h, p = left, LEFT
            H[i][j] = h
            P[i][j] = p
            if h > best:
                best, bi, bj = h, i, j

    if best == 0:
        return Hit(0, 0, 0, 0, 0)
    return _traceback(q, r, P, best, bi, bj)


def _traceback(q, r, P, best, bi, bj):
    i, j = bi, bj
    aq, ar = [], []
    while P[i][j] != STOP:
        if P[i][j] == DIAG:
            aq.append(q[i - 1])
            ar.append(r[j - 1])
            i, j = i - 1, j - 1
        elif P[i][j] == UP:
            aq.append(q[i - 1])
            ar.append("-")
            i -= 1
        else:
            aq.append("-")
            ar.append(r[j - 1])
            j -= 1
    return Hit(best, i, bi, j, bj, "".join(reversed(aq)), "".join(reversed(ar)))
