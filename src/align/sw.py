"""Smith-Waterman 지역 정렬 (Smith & Waterman, 1981).

H[i][j] = max(0, H[i-1][j-1] + s(q_i, r_j), H[i-1][j] + GAP, H[i][j-1] + GAP)

표 전체를 채우는 smith_waterman과, FASTA식이 쓰는 띠 정렬 banded_sw가 있다.
역추적 포인터는 따로 저장하지 않고, 저장해 둔 H 값에서 어느 칸에서 왔는지
다시 계산한다. 포인터 표를 두면 메모리가 두 배가 된다.
"""

from itertools import islice

from .common import Counter, Hit
from .scoring import GAP, MATCH, MISMATCH, sub


def smith_waterman(q, r, counter=None):
    """질의 q와 참조 r 전체에 대해 최적 지역 정렬을 구한다. 시간·공간 O(mn)."""
    m, n = len(q), len(r)
    if counter is None:
        counter = Counter()
    counter.dp_cells += m * n
    if m == 0 or n == 0:
        return Hit(0, 0, 0, 0, 0)

    rows = [[0] * (n + 1)]
    best, bi, bj = 0, 0, 0
    for i in range(1, m + 1):
        qi = q[i - 1]
        prev = rows[i - 1]
        cur = [0]
        append = cur.append
        left = 0
        # zip으로 prev[j-1], prev[j]를 함께 꺼내 인덱스 계산을 줄였다.
        for rj, diag, up in zip(r, prev, islice(prev, 1, None)):
            h = diag + MATCH if rj == qi else diag + MISMATCH
            up += GAP
            if up > h:
                h = up
            left += GAP
            if left > h:
                h = left
            if h < 0:
                h = 0
            append(h)
            left = h
        rows.append(cur)
        row_best = max(cur)
        if row_best > best:
            best, bi, bj = row_best, i, cur.index(row_best)

    if best == 0:
        return Hit(0, 0, 0, 0, 0)
    return _traceback_full(q, r, rows, bi, bj)


def _traceback_full(q, r, rows, bi, bj):
    i, j = bi, bj
    aq, ar = [], []
    while i > 0 and j > 0 and rows[i][j] > 0:
        h = rows[i][j]
        if h == rows[i - 1][j - 1] + sub(q[i - 1], r[j - 1]):
            aq.append(q[i - 1])
            ar.append(r[j - 1])
            i, j = i - 1, j - 1
        elif h == rows[i - 1][j] + GAP:
            aq.append(q[i - 1])
            ar.append("-")
            i -= 1
        else:
            aq.append("-")
            ar.append(r[j - 1])
            j -= 1
    return Hit(rows[bi][bj], i, bi, j, bj, "".join(reversed(aq)), "".join(reversed(ar)))


def banded_sw(q, r, dlo, dhi, counter=None):
    """대각선 d = j - i 가 [dlo, dhi] 안인 칸만 채우는 지역 정렬.

    행마다 띠 안의 칸만 저장한다. 같은 대각선이 같은 열 번호(idx)에 오도록
    맞춰 두면 이웃 칸은 위 행의 idx(대각), idx+1(위), 같은 행의 idx-1(왼쪽)이다.
    띠 밖의 칸은 0으로 본다. 지역 정렬은 어디서든 새로 시작할 수 있으므로
    0으로 두어도 띠 안에서 얻을 수 있는 정렬만 만든다.
    """
    m, n = len(q), len(r)
    if counter is None:
        counter = Counter()
    width = dhi - dlo + 1
    if m == 0 or n == 0 or width <= 0:
        return Hit(0, 0, 0, 0, 0)

    rows = [[0] * (width + 1)]
    best, bi, bidx = 0, 0, 0
    cells = 0
    for i in range(1, m + 1):
        qi = q[i - 1]
        prev = rows[i - 1]
        cur = [0] * (width + 1)
        # 이 행에서 띠가 덮는 참조 열 j의 범위 (1 ≤ j ≤ n)
        j_lo = max(1, i + dlo)
        j_hi = min(n, i + dhi)
        left = 0
        for j in range(j_lo, j_hi + 1):
            idx = j - i - dlo
            d = prev[idx] + (MATCH if r[j - 1] == qi else MISMATCH)
            u = prev[idx + 1] + GAP
            h = d if d > u else u
            lft = left + GAP
            if lft > h:
                h = lft
            if h < 0:
                h = 0
            cur[idx] = h
            left = h
            if h > best:
                best, bi, bidx = h, i, idx
        if j_hi >= j_lo:
            cells += j_hi - j_lo + 1
        rows.append(cur)
    counter.dp_cells += cells

    if best == 0:
        return Hit(0, 0, 0, 0, 0)
    return _traceback_band(q, r, rows, dlo, bi, bidx)


def _traceback_band(q, r, rows, dlo, bi, bidx):
    i, idx = bi, bidx
    bj = bi + dlo + bidx
    j = bj
    aq, ar = [], []
    while i > 0 and j > 0 and rows[i][idx] > 0:
        h = rows[i][idx]
        if h == rows[i - 1][idx] + sub(q[i - 1], r[j - 1]):
            aq.append(q[i - 1])
            ar.append(r[j - 1])
            i, j = i - 1, j - 1
        elif h == rows[i - 1][idx + 1] + GAP:
            aq.append(q[i - 1])
            ar.append("-")
            i, idx = i - 1, idx + 1
        else:
            aq.append("-")
            ar.append(r[j - 1])
            j, idx = j - 1, idx - 1
    return Hit(rows[bi][bidx], i, bi, j, bj, "".join(reversed(aq)), "".join(reversed(ar)))


def sw_window(q, r, lo, hi, counter=None):
    """참조의 r[lo:hi] 구간에서만 Smith-Waterman을 하고 좌표를 원래대로 돌린다."""
    lo, hi = max(0, lo), min(len(r), hi)
    hit = smith_waterman(q, r[lo:hi], counter)
    hit.r_start += lo
    hit.r_end += lo
    return hit
