"""실험 입력 만들기. 시드를 고정하면 언제 돌려도 같은 서열이 나온다.

- random_dna: A, C, G, T를 같은 확률로 뽑은 참조
- mutate: 치환(비율 p), 삽입·삭제(각 p/10)를 넣어 질의를 만든다
- sample_queries: 참조에서 구간을 잘라 변이를 넣고, 잘라낸 위치를 정답으로 남긴다
"""

import random

BASES = "ACGT"


def rng_for(*key):
    """실험 이름과 조건으로 시드를 만든다. 조건마다 독립이면서 재현된다."""
    return random.Random("/".join(str(x) for x in key))


def random_dna(n, rng):
    return "".join(rng.choices(BASES, k=n))


def mutate(seq, p, rng, indel_ratio=0.1):
    """위치마다 삭제(p·ratio) → 치환(p) → 뒤에 삽입(p·ratio) 순으로 변이를 넣는다."""
    pid = p * indel_ratio
    out = []
    for c in seq:
        if rng.random() < pid:
            pass  # 삭제
        else:
            if rng.random() < p:
                c = rng.choice([b for b in BASES if b != c])
            out.append(c)
        if rng.random() < pid:
            out.append(rng.choice(BASES))
    return "".join(out)


def sample_queries(ref, m, p, count, rng):
    """참조에서 길이 m 구간을 잘라 변이를 넣는다. 잘라낸 위치가 정답이다."""
    n = len(ref)
    queries = []
    for qid in range(count):
        s = rng.randrange(0, n - m + 1)
        queries.append({"qid": qid, "start": s, "end": s + m, "seq": mutate(ref[s:s + m], p, rng)})
    return queries


def read_fasta(path):
    with open(path) as f:
        return "".join(line.strip().upper() for line in f if not line.startswith(">"))
