"""세 방식으로 같은 질의 하나를 정렬해 결과와 작업량을 나란히 보여 준다.

    make demo
    PYTHONPATH=src python3 tools/demo.py --n 20000 --p 0.2 --seed 3
"""

import argparse
import time

from align import METHODS, NAMES, Counter, build_index, index_k, run
from seqdata import random_dna, rng_for, sample_queries


def show_alignment(hit, width=70):
    marks = "".join("|" if a == b and a != "-" else " " for a, b in zip(hit.aq, hit.ar))
    for s in range(0, min(len(hit.aq), width * 2), width):
        print(f"    Q {hit.aq[s:s + width]}")
        print(f"      {marks[s:s + width]}")
        print(f"    R {hit.ar[s:s + width]}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=10000)
    ap.add_argument("--p", type=float, default=0.15)
    ap.add_argument("--seed", default="demo")
    args = ap.parse_args()

    rng = rng_for(args.seed, args.n, args.p)
    ref = random_dna(args.n, rng)
    qd = sample_queries(ref, 200, args.p, 1, rng)[0]
    print(f"참조 n = {args.n}, 질의 {len(qd['seq'])}bp, 정답 구간 [{qd['start']}, {qd['end']})\n")
    print(f"{'방식':<16}{'점수':>6}{'찾은 구간':>18}{'시간(ms)':>10}{'DP 칸':>10}{'씨앗':>8}")
    hits = {}
    for method in METHODS:
        k = index_k(method)
        idx = build_index(ref, k) if k else None
        c = Counter()
        t0 = time.perf_counter()
        hit = run(method, qd["seq"], ref, index=idx, counter=c)
        dt = (time.perf_counter() - t0) * 1000
        hits[method] = hit
        where = f"[{hit.r_start}, {hit.r_end})" if hit else "없음"
        print(f"{NAMES[method]:<16}{hit.score if hit else 0:>6}{where:>18}{dt:>10.1f}{c.dp_cells:>10}{c.seed_hits:>8}")
    print("\nSmith-Waterman 정렬 (앞부분):")
    show_alignment(hits["sw"])


if __name__ == "__main__":
    main()
