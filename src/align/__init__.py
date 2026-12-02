"""세 정렬 방식을 하나의 표(METHODS)로 묶는다.

벤치와 테스트는 이 표만 훑는다. 방식을 하나 더 넣으면 그 순간부터
같은 실험과 같은 검사를 받는다.

    hit = run("blast", q, r, index=idx[11], counter=c)
"""

from .blast_like import blast_align
from .common import Counter, Hit
from .fasta_like import fasta_align
from .kmer_index import build_index
from .sw import smith_waterman

# 방식별 기본 파라미터. k는 FASTA의 DNA 기본 ktup 6, blastn 기본 단어 길이 11.
DEFAULTS = {
    "sw": {},
    "fasta": {"k": 6, "top": 5, "band": 16},
    "blast": {"k": 11, "xdrop": 10, "top": 3, "margin": 50},
}

NAMES = {"sw": "Smith-Waterman", "fasta": "FASTA-like", "blast": "BLAST-like"}

METHODS = list(DEFAULTS)


def params_for(method, **override):
    p = dict(DEFAULTS[method])
    p.update({key: v for key, v in override.items() if v is not None})
    return p


def index_k(method, **override):
    """이 방식이 쓰는 인덱스의 k. 인덱스가 필요 없으면 None."""
    return params_for(method, **override).get("k")


def run(method, q, r, index=None, counter=None, **override):
    """방식 이름으로 정렬을 실행한다. 못 찾으면 None."""
    if counter is None:
        counter = Counter()
    p = params_for(method, **override)
    if method == "sw":
        return smith_waterman(q, r, counter)
    if index is None:
        index = build_index(r, p["k"])
    if method == "fasta":
        return fasta_align(q, r, index, counter=counter, **p)
    if method == "blast":
        return blast_align(q, r, index, counter=counter, **p)
    raise KeyError(method)


__all__ = ["Counter", "Hit", "METHODS", "NAMES", "DEFAULTS", "build_index", "index_k", "params_for", "run"]
