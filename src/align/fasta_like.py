"""FASTA 방식 (Lipman & Pearson 1985; Pearson & Lipman 1988)을 줄인 판.

1) 질의의 k-mer마다 인덱스를 조회하고, 일치 (i, j)마다 대각선 d = j - i 에 +1
2) 일치가 많이 쌓인 대각선을 top개 고른다 (서로 band 안이면 하나로 본다)
3) 고른 대각선마다 [d - band, d + band] 띠 안에서만 Smith-Waterman

실제 FASTA는 대각선 위의 일치 구간에 점수를 매겨(init1) 이어 붙이고(initn)
띠 정렬(opt)을 한다. 여기서는 1단계를 "대각선별 일치 개수"로 단순화했다.
"""

from .common import Counter
from .sw import banded_sw


def fasta_align(q, r, index, k, top=5, band=16, max_occ=None, counter=None):
    if counter is None:
        counter = Counter()
    m = len(q)

    diag_count = {}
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
            diag_count[d] = diag_count.get(d, 0) + 1
    if not diag_count:
        return None

    # 개수가 많은 순, 같으면 대각선 번호 순 (실행마다 같은 결과가 나오게)
    chosen = []
    for d, _ in sorted(diag_count.items(), key=lambda dc: (-dc[1], dc[0])):
        if any(abs(d - e) <= band for e in chosen):
            continue
        chosen.append(d)
        if len(chosen) == top:
            break
    counter.candidates += len(chosen)
    counter.extra["top_diag_count"] = diag_count[chosen[0]]

    best = None
    for d in chosen:
        hit = banded_sw(q, r, d - band, d + band, counter)
        if best is None or hit.score > best.score:
            best = hit
    return best
