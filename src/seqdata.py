"""실험 입력 만들기. 시드를 고정하면 언제 돌려도 같은 서열이 나온다.

- random_dna: A, C, G, T를 같은 확률로 뽑은 참조
- mutate: 치환(비율 p), 삽입·삭제(각 p/10)를 넣어 질의를 만든다
- add_repeats: 300bp 반복 요소의 사본(10% 변이)을 참조 곳곳에 심는다 (E4)
- add_low_complexity: (AC)n 같은 저복잡도 블록을 심는다 (E4b)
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


def sample_queries(ref, m, p, count, rng, allowed=None, starts=None):
    """참조에서 길이 m 구간을 잘라 변이를 넣는다. 잘라낸 위치가 정답이다.

    allowed: 질의의 출처로 써도 되는 위치(True/False 목록). 반복 구간을 피할 때 쓴다.
    starts: 출처 위치를 직접 정할 때.
    """
    n = len(ref)
    queries = []
    for qid in range(count):
        if starts is not None:
            s = starts[qid]
        else:
            for _ in range(10000):
                s = rng.randrange(0, n - m + 1)
                if allowed is None or all(allowed[s:s + m]):
                    break
            else:
                raise RuntimeError("no allowed region long enough")
        src = ref[s:s + m]
        queries.append({"qid": qid, "start": s, "end": s + m, "seq": mutate(src, p, rng)})
    return queries


def add_repeats(ref, fraction, rng, unit=300, divergence=0.10):
    """반복 요소 하나를 만들고, 서로 10% 다른 사본으로 참조의 fraction만큼을 덮는다.

    돌려주는 값: (새 참조, 사본 시작 위치 목록, 반복 구간 표시)
    사람 유전체의 Alu(약 300bp, 사본끼리 수~수십 % 차이)를 흉내 낸 것이다.
    """
    n = len(ref)
    copies = int(round(fraction * n / unit))
    element = random_dna(unit, rng)
    seq = list(ref)
    mask = [False] * n
    starts = []
    slots = list(range(0, n - unit + 1, unit))
    rng.shuffle(slots)
    for s in sorted(slots[:copies]):
        copy = mutate(element, divergence, rng, indel_ratio=0.0)
        seq[s:s + unit] = copy
        for t in range(s, s + unit):
            mask[t] = True
        starts.append(s)
    return "".join(seq), starts, mask


def add_low_complexity(ref, fraction, rng, block=100, motif="AC"):
    """참조의 fraction만큼을 motif 반복 블록((AC)50 등)으로 바꾼다."""
    n = len(ref)
    blocks = int(round(fraction * n / block))
    seq = list(ref)
    mask = [False] * n
    slots = list(range(0, n - block + 1, block))
    rng.shuffle(slots)
    tile = (motif * (block // len(motif) + 1))[:block]
    for s in sorted(slots[:blocks]):
        seq[s:s + block] = tile
        for t in range(s, s + block):
            mask[t] = True
    return "".join(seq), mask


def read_fasta(path):
    with open(path) as f:
        return "".join(line.strip().upper() for line in f if not line.startswith(">"))
