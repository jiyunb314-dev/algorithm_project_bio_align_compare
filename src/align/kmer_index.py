"""참조 서열의 길이 k 조각(k-mer) → 등장 위치 목록.

FASTA식과 BLAST식이 같은 인덱스 코드를 쓴다. 인덱스를 만드는 시간은
질의 시간과 따로 잰다. 같은 참조에 질의를 여러 번 하면 한 번만 만들면 된다.
"""

from collections import defaultdict


def build_index(r, k):
    """O(n). 각 k-mer가 나오는 참조 위치를 오름차순 목록으로 저장한다."""
    idx = defaultdict(list)
    for j in range(len(r) - k + 1):
        idx[r[j:j + k]].append(j)
    return dict(idx)


def index_stats(idx):
    """인덱스 크기 확인용: 서로 다른 k-mer 수, 전체 위치 수, 가장 흔한 k-mer의 등장 수."""
    sizes = [len(v) for v in idx.values()]
    return {
        "distinct": len(sizes),
        "positions": sum(sizes),
        "max_occ": max(sizes) if sizes else 0,
    }
