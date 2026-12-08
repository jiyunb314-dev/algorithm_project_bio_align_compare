"""BLAST 방식 (Altschul et al., 1990)을 줄인 판.

1) 질의의 k-mer마다 인덱스를 조회해 완전 일치(씨앗)를 찾는다
2) 씨앗에서 갭 없이 양쪽으로 늘리다가, 점수가 지금까지 최고점보다 xdrop 이상
   떨어지면 멈춘다 (X-drop). 이미 확장한 구간 안의 씨앗은 건너뛴다
3) 점수가 높은 확장(HSP) top개를 골라, 그 대각선 주변 창에서 Smith-Waterman
   min_hsp를 주면 점수가 그보다 낮은 HSP는 창 정렬을 하지 않는다 (가장 높은 하나는 남긴다)

실제 blastn은 2단계 뒤에 갭을 허용하는 X-drop 확장을 하고, E-value로 결과를
거르며, DUST로 저복잡도 구간을 가린다. 여기서는 3단계를 창 안의 SW로 대신했다.
"""

from .common import Counter
from .sw import sw_window


def _extend(q, r, i, j, k, xdrop, counter):
    """씨앗 q[i:i+k] == r[j:j+k] 를 갭 없이 양쪽으로 늘린다.

    돌려주는 값: (점수, 질의 시작, 질의 끝). 끝은 포함하지 않는다.
    """
    m, n = len(q), len(r)
    steps = 0

    # 오른쪽
    s = best = 0
    qi, rj = i + k, j + k
    best_len = 0
    length = 0
    while qi < m and rj < n:
        s += 1 if q[qi] == r[rj] else -1
        length += 1
        steps += 1
        if s > best:
            best, best_len = s, length
        elif s < best - xdrop:
            break
        qi += 1
        rj += 1
    right_score, right_len = best, best_len

    # 왼쪽
    s = best = 0
    qi, rj = i - 1, j - 1
    best_len = 0
    length = 0
    while qi >= 0 and rj >= 0:
        s += 1 if q[qi] == r[rj] else -1
        length += 1
        steps += 1
        if s > best:
            best, best_len = s, length
        elif s < best - xdrop:
            break
        qi -= 1
        rj -= 1
    left_score, left_len = best, best_len

    counter.ext_steps += steps
    return k + left_score + right_score, i - left_len, i + k + right_len


def blast_align(q, r, index, k, xdrop=10, top=3, margin=50, max_occ=None, min_hsp=None, counter=None):
    if counter is None:
        counter = Counter()
    m = len(q)

    reach = {}   # 대각선 → 이 대각선에서 이미 확장한 질의 구간의 끝
    hsps = []    # (점수, 질의 시작, 질의 끝, 대각선)
    for i in range(m - k + 1):
        counter.kmer_lookups += 1
        pos = index.get(q[i:i + k])
        if not pos:
            continue
        if max_occ is not None and len(pos) > max_occ:
            counter.masked += 1
            continue
        counter.seed_hits += len(pos)
        for j in pos:
            d = j - i
            if reach.get(d, -1) > i:
                continue
            score, qs, qe = _extend(q, r, i, j, k, xdrop, counter)
            counter.extensions += 1
            reach[d] = qe
            hsps.append((score, qs, qe, d))
    if not hsps:
        return None

    hsps.sort(key=lambda h: (-h[0], h[3]))
    counter.extra["best_hsp"] = hsps[0][0]
    chosen = []
    for score, qs, qe, d in hsps:
        # 최고 HSP까지 버리면 변이가 많은 질의는 결과가 아예 없어지므로 하나는 남긴다
        if chosen and min_hsp is not None and score < min_hsp:
            break
        if any(abs(d - e) <= margin for e in chosen):
            continue
        chosen.append(d)
        if len(chosen) == top:
            break
    counter.candidates += len(chosen)

    best = None
    for d in chosen:
        hit = sw_window(q, r, d - margin, d + m + margin, counter)
        if best is None or hit.score > best.score:
            best = hit
    return best
