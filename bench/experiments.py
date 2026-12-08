"""실험과 보조 측정. 결과는 results/<실험>.csv 에 한 줄 = 질의 하나로 남긴다.

    PYTHONPATH=src python3 bench/experiments.py e1 e2         # 원하는 실험만
    PYTHONPATH=src python3 bench/experiments.py all           # 전부 (2코어에서 1시간 이상)
    PYTHONPATH=src python3 bench/experiments.py all --quick   # 작은 크기로 빠르게

공통: 질의 길이 m = 200, 점수 +1/-1/-2, 치환 p와 삽입·삭제 각 p/10.
"""

import argparse
import os
import sys
import time

sys.path.insert(0, os.path.dirname(__file__))

from align import DEFAULTS, Counter, build_index, index_k, run  # noqa: E402
from align.kmer_index import index_stats  # noqa: E402
from harness import (Runner, attach_timing, median_time, overlap_frac, peak_memory,  # noqa: E402
                     seed_in_truth, write_csv, write_env)
from seqdata import (add_low_complexity, add_repeats, mutate, random_dna, read_fasta,  # noqa: E402
                     rng_for, sample_queries)

M = 200
ROOT = os.path.join(os.path.dirname(__file__), "..")
RESULTS = os.path.join(ROOT, "results")
LAMBDA = os.path.join(ROOT, "data", "lambda.fasta")

BASE_VARIANTS = [("sw", "sw", {}), ("fasta", "fasta", {}), ("blast", "blast", {})]


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def e1_length(quick):
    """E1 참조 길이 n. 작은 n(200~700)은 휴리스틱의 고정비가 SW보다 큰지 보려고 넣었다."""
    ns = [200, 500, 1000, 5000] if quick else \
        [200, 300, 500, 700, 1000, 2000, 5000, 10000, 20000, 50000, 100000]
    nq, tq = (5, 3) if quick else (50, 10)
    rows = []
    for n in ns:
        rng = rng_for("e1", n)
        ref = random_dna(n, rng)
        queries = sample_queries(ref, M, 0.1, nq, rng)
        r = Runner(ref, queries, BASE_VARIANTS)
        acc = r.accuracy_rows({"exp": "e1", "n": n, "p": 0.1})
        reps = 3 if n >= 50000 else 5
        rows += attach_timing(acc, r.timing(tq, reps))
        log(f"e1 n={n} done")
    return rows


def e2_mutation(quick):
    """E2 변이율 p. 검출률 곡선이 주인공이라 질의를 100개로 늘렸다."""
    ps = [0.0, 0.2, 0.4] if quick else [round(0.05 * i, 2) for i in range(11)]
    n = 2000 if quick else 10000
    nq, tq = (5, 2) if quick else (100, 10)
    rng = rng_for("e2", "ref")
    ref = random_dna(n, rng)
    rows = []
    for p in ps:
        queries = sample_queries(ref, M, p, nq, rng_for("e2", p))
        r = Runner(ref, queries, BASE_VARIANTS)
        acc = r.accuracy_rows({"exp": "e2", "n": n, "p": p})
        rows += attach_timing(acc, r.timing(tq, 3))
        log(f"e2 p={p} done")
    return rows


def e2b_noise_vs_length(quick):
    """E2b 같은 변이율이라도 참조가 길면 SW가 더 일찍 놓치는지 (잡음 바닥이 ln n에 따라 오르므로)."""
    ns = [1000, 3000] if quick else [1000, 10000, 100000]
    ps = [0.45] if quick else [0.40, 0.45]
    nq = 5 if quick else 50
    rows = []
    for n in ns:
        rng = rng_for("e2b", n)
        ref = random_dna(n, rng)
        for p in ps:
            queries = sample_queries(ref, M, p, nq, rng_for("e2b", n, p))
            r = Runner(ref, queries, [("sw", "sw", {})])
            rows += r.accuracy_rows({"exp": "e2b", "n": n, "p": p})
            log(f"e2b n={n} p={p} done")
    return rows


def e3_seed_length(quick):
    """E3 씨앗 길이 k. SW 결과는 k와 무관하므로 p마다 한 번만 계산해 재사용한다."""
    ks = [4, 8, 12] if quick else list(range(4, 15))
    n = 2000 if quick else 10000
    nq, tq = (5, 2) if quick else (50, 10)
    rng = rng_for("e3", "ref")
    ref = random_dna(n, rng)
    rows = []
    for p in (0.1, 0.3):
        queries = sample_queries(ref, M, p, nq, rng_for("e3", p))
        sw_cache = {}
        Runner(ref, queries, [("sw", "sw", {})], sw_cache).accuracy_rows({})
        for k in ks:
            variants = [("fasta", "fasta", {"k": k}), ("blast", "blast", {"k": k})]
            r = Runner(ref, queries, variants, sw_cache)
            acc = r.accuracy_rows({"exp": "e3", "n": n, "p": p})
            rows += attach_timing(acc, r.timing(tq, 3))
        log(f"e3 p={p} done")
    return rows


def e4_repeats(quick):
    """E4 반복 서열. 질의를 반복 사본에서 뽑으면 씨앗이 모든 사본에 맞는다.

    엄격한 성공 = 원래 사본을 찾음, 느슨한 성공 = 어느 사본이든 같은 자리를 찾음.
    """
    fracs = [0.0, 0.3] if quick else [0.0, 0.1, 0.3, 0.5]
    n = 3000 if quick else 10000
    nq, tq = (5, 2) if quick else (50, 10)
    rows = []
    for f in fracs:
        rng = rng_for("e4", f)
        ref = random_dna(n, rng)
        copies = []
        if f > 0:
            ref, copies, _ = add_repeats(ref, f, rng)
            picks = [rng.choice(copies) + rng.randrange(0, 101) for _ in range(nq)]
            queries = sample_queries(ref, M, 0.1, nq, rng, starts=picks)
        else:
            queries = sample_queries(ref, M, 0.1, nq, rng)
        r = Runner(ref, queries, BASE_VARIANTS)
        acc = attach_timing(r.accuracy_rows({"exp": "e4", "n": n, "p": 0.1, "repeat_frac": f,
                                             "copies": len(copies)}), r.timing(tq, 3))
        for row in acc:
            ok_any = row["success"]
            if copies and row["r_start"] != "":
                off = row["start"] - max(c for c in copies if c <= row["start"])
                for c in copies:
                    a, b = c + off, c + off + M
                    if max(0, min(row["r_end"], b) - max(row["r_start"], a)) >= M / 2:
                        ok_any = 1
            row["success_any_copy"] = ok_any
        rows += acc
        log(f"e4 frac={f} done")
    return rows


def e4b_low_complexity(quick):
    """E4b 저복잡도. 질의 가운데 40bp가 (AC)20이고, 참조의 다른 곳에 (AC)n 블록을 늘린다.

    질의마다 참조를 새로 만들어, 질의 자신의 (AC)20 말고는 블록 비율만 바뀌게 했다.
    마스킹(max_occ=50: 참조에서 50번 넘게 나오는 k-mer는 건너뜀)도 함께 잰다.
    """
    fracs = [0.0, 0.3] if quick else [0.0, 0.1, 0.3, 0.5]
    n = 3000 if quick else 10000
    nq, tq = (4, 2) if quick else (30, 10)
    variants = BASE_VARIANTS + [("fasta_mask", "fasta", {"max_occ": 50}),
                                ("blast_mask", "blast", {"max_occ": 50})]
    rows = []
    for f in fracs:
        for qi in range(nq):
            rng = rng_for("e4b", f, qi)
            ref, mask = add_low_complexity(random_dna(n, rng), f, rng)
            for _ in range(10000):
                s = rng.randrange(0, n - M + 1)
                if not any(mask[max(0, s - 50):s + M + 50]):
                    break
            ref = ref[:s + 80] + "AC" * 20 + ref[s + 120:]
            queries = [{"qid": qi, "start": s, "end": s + M, "seq": mutate(ref[s:s + M], 0.1, rng)}]
            r = Runner(ref, queries, variants)
            acc = r.accuracy_rows({"exp": "e4b", "n": n, "p": 0.1, "lc_frac": f})
            timing = r.timing(1, 3) if qi < tq else {}
            rows += attach_timing(acc, timing)
        log(f"e4b frac={f} done")
    return rows


def e4c_worst_case(quick):
    """E4c 최악에 가까운 입력. 참조의 50%가 (AC)n이고, 질의 가운데 L bp를 (AC)n으로 바꾼다.

    L = 200이면 질의 전체가 저복잡도라 씨앗 수가 Θ(mn)에 가까워진다.
    정답이 여러 곳일 수 있으므로 이 실험은 시간과 작업량만 본다.
    """
    lens = [0, 100, 200] if quick else [0, 50, 100, 150, 200]
    n = 3000 if quick else 10000
    nq = 2 if quick else 10
    variants = BASE_VARIANTS + [("fasta_mask", "fasta", {"max_occ": 50}),
                                ("blast_mask", "blast", {"max_occ": 50})]
    rows = []
    for L in lens:
        for qi in range(nq):
            rng = rng_for("e4c", L, qi)
            ref, mask = add_low_complexity(random_dna(n, rng), 0.5, rng)
            for _ in range(10000):
                s = rng.randrange(0, n - M + 1)
                if not any(mask[max(0, s - 50):s + M + 50]):
                    break
            a = s + (M - L) // 2
            ref = ref[:a] + ("AC" * M)[:L] + ref[a + L:]
            queries = [{"qid": qi, "start": s, "end": s + M, "seq": mutate(ref[s:s + M], 0.1, rng)}]
            r = Runner(ref, queries, variants)
            acc = r.accuracy_rows({"exp": "e4c", "n": n, "p": 0.1, "lc_frac": 0.5, "lc_len": L})
            rows += attach_timing(acc, r.timing(1, 3))
        log(f"e4c L={L} done")
    return rows


def e4d_homopolymer(quick):
    """E4d 이론상 최악: 참조와 질의가 모두 poly-A. 모든 k-mer가 모든 위치에 맞아
    씨앗 수가 정확히 (m-k+1)(n-k+1) = Θ(mn)이 된다. 정답이 정의되지 않으므로 시간과 작업량만 본다.
    """
    ns = [1000, 3000] if quick else [1000, 3000, 10000]
    rows = []
    for n in ns:
        ref = "A" * n
        for p in (0.0, 0.1):
            rng = rng_for("e4d", n, p)
            queries = [{"qid": qi, "start": 0, "end": M, "seq": mutate("A" * M, p, rng)} for qi in range(3)]
            variants = BASE_VARIANTS + [("blast_mask", "blast", {"max_occ": 50})]
            r = Runner(ref, queries, variants)
            acc = r.accuracy_rows({"exp": "e4d", "n": n, "p": p})
            rows += attach_timing(acc, r.timing(3, 3))
        log(f"e4d n={n} done")
    return rows


def e5_lambda(quick):
    """E5 실제 서열 (람다 파지 48,502bp)과 같은 길이의 무작위 서열 비교."""
    real = read_fasta(LAMBDA)
    n = len(real)
    if quick:
        real, n = real[:5000], 5000
    nq, tq = (4, 2) if quick else (50, 10)
    refs = {"lambda": real, "random": random_dna(n, rng_for("e5", "random"))}
    rows = []
    for name, ref in refs.items():
        for p in (0.1, 0.25):
            queries = sample_queries(ref, M, p, nq, rng_for("e5", name, p))
            r = Runner(ref, queries, BASE_VARIANTS)
            acc = r.accuracy_rows({"exp": "e5", "ref": name, "n": n, "p": p})
            rows += attach_timing(acc, r.timing(tq, 3))
            log(f"e5 {name} p={p} done")
    return rows


def e5_more(quick):
    """E5 보충. 람다와 무작위의 BLAST식 검출률 차이가 진짜인지 질의를 늘려 확인한다.

    SW를 돌리지 않고 휴리스틱의 성공 여부와 정답 근처 씨앗 유무만 센다.
    """
    real = read_fasta(LAMBDA)
    n = len(real)
    if quick:
        real, n = real[:5000], 5000
    nq = 20 if quick else 300
    refs = {"lambda": real, "random": random_dna(n, rng_for("e5", "random"))}
    rows = []
    for name, ref in refs.items():
        idx = {k: build_index(ref, k) for k in (6, 11)}
        queries = sample_queries(ref, M, 0.25, nq, rng_for("e5more", name))
        for qd in queries:
            for method in ("fasta", "blast"):
                k = index_k(method)
                c = Counter()
                hit = run(method, qd["seq"], ref, index=idx[k], counter=c)
                rows.append({"exp": "e5more", "ref": name, "n": n, "p": 0.25, "method": method,
                             "qid": qd["qid"], "success": int(overlap_frac(hit, qd["start"], qd["end"]) >= 0.5),
                             "seed_in_truth": int(seed_in_truth(qd["seq"], idx[k], k, qd["start"], qd["end"])),
                             "seed_hits": c.seed_hits})
        log(f"e5more {name} done")
    return rows


def e6_hsp_threshold(quick):
    """E6 BLAST식 개선: 확장 점수가 min_hsp보다 낮은 HSP는 창 정렬하지 않는다.

    E1에서 n이 커질수록 BLAST식이 느려진 원인은 우연한 씨앗이 만든 HSP까지 상위 3개에 들어가
    창 정렬을 한 것이었다. theory.random_hsps로 보면 n = 100,000에서 그런 HSP는 질의당 3.4개지만
    16점 이상은 0.03개다. SW 없이 휴리스틱 결과와 정답 근처 씨앗 유무만 센다.
    """
    ns = [2000, 10000] if quick else [10000, 100000]
    ps = [0.1, 0.3] if quick else [0.1, 0.2, 0.3]
    ts = [0, 16] if quick else [0, 13, 16, 20, 25]
    nq, tq = (5, 2) if quick else (50, 10)
    rows = []
    for n in ns:
        ref = random_dna(n, rng_for("e6", n))
        for p in ps:
            queries = sample_queries(ref, M, p, nq, rng_for("e6", n, p))
            variants = [(f"t{t}", "blast", {"min_hsp": t or None}) for t in ts]
            r = Runner(ref, queries, variants)
            idx = r.index(11)
            acc = []
            for name, method, params in variants:
                for qd in queries:
                    c = Counter()
                    hit = run(method, qd["seq"], ref, index=idx, counter=c, **params)
                    acc.append({"exp": "e6", "n": n, "p": p, "variant": name, "min_hsp": params["min_hsp"] or 0,
                                "qid": qd["qid"], "success": int(overlap_frac(hit, qd["start"], qd["end"]) >= 0.5),
                                "seed_in_truth": int(seed_in_truth(qd["seq"], idx, 11, qd["start"], qd["end"])),
                                "score": hit.score if hit else 0, "best_hsp": c.extra.get("best_hsp", ""),
                                "candidates": c.candidates, "dp_cells": c.dp_cells, "seed_hits": c.seed_hits,
                                "work": c.work()})
            rows += attach_timing(acc, r.timing(tq, 5))
            log(f"e6 n={n} p={p} done")
    return rows


def index_time(quick):
    """인덱스 생성 시간만 7회씩 다시 잰다. E1 안의 3회 측정은 메모리 할당 때문에 흔들렸다."""
    ns = [1000, 10000] if quick else [200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000]
    rows = []
    for n in ns:
        ref = random_dna(n, rng_for("e1", n))
        for k in (6, 11):
            med, lo, hi = median_time(lambda: build_index(ref, k), 7)
            rows.append({"exp": "index", "n": n, "k": k, "ms": round(med * 1000, 4),
                         "min_ms": round(lo * 1000, 4), "max_ms": round(hi * 1000, 4)})
    log("index done")
    return rows


def kmer_stats(quick):
    """람다와 무작위 서열의 k-mer 분포 (인덱스 크기, 가장 흔한 k-mer의 등장 수)."""
    real = read_fasta(LAMBDA)
    if quick:
        real = real[:5000]
    rand = random_dna(len(real), rng_for("e5", "random"))
    rows = []
    for name, ref in (("lambda", real), ("random", rand)):
        for k in range(4, 15):
            idx = build_index(ref, k)
            st = index_stats(idx)
            # 서열에서 k-mer 하나를 뽑아 조회했을 때 돌아오는 위치 수의 기대값 = Σc² / N
            self_hits = sum(len(v) ** 2 for v in idx.values()) / st["positions"]
            rows.append({"exp": "kmer", "ref": name, "n": len(ref), "k": k, **st,
                         "mean_occ": round(st["positions"] / st["distinct"], 3),
                         "self_hits": round(self_hits, 4)})
    return rows


def noise_floor(quick):
    """참조와 무관한 무작위 질의의 SW 최고점. 이론 ln(mn)/λ 와 비교한다."""
    ns = [1000, 3000] if quick else [1000, 3000, 10000, 30000, 100000]
    nq = 5 if quick else 30
    rows = []
    for n in ns:
        rng = rng_for("noise", n)
        ref = random_dna(n, rng)
        for qi in range(nq):
            q = random_dna(M, rng)
            rows.append({"exp": "noise", "n": n, "qid": qi, "score": run("sw", q, ref).score})
        log(f"noise n={n} done")
    return rows


def memory(quick):
    """방식별 최대 추가 메모리. 시간 측정과 따로 tracemalloc으로 잰다."""
    ns = [1000, 10000] if quick else [1000, 10000, 100000]
    rows = []
    for n in ns:
        rng = rng_for("mem", n)
        ref = random_dna(n, rng)
        q = sample_queries(ref, M, 0.1, 1, rng)[0]["seq"]
        for method, params in DEFAULTS.items():
            k = params.get("k")
            idx_bytes = peak_memory(lambda: build_index(ref, k)) if k else 0
            idx = build_index(ref, k) if k else None
            q_bytes = peak_memory(lambda: run(method, q, ref, index=idx))
            rows.append({"exp": "mem", "n": n, "method": method, "index_bytes": idx_bytes,
                         "query_bytes": q_bytes})
        log(f"mem n={n} done")
    return rows


EXPERIMENTS = {
    "e1": e1_length, "e2": e2_mutation, "e2b": e2b_noise_vs_length, "e3": e3_seed_length,
    "e4": e4_repeats, "e4b": e4b_low_complexity, "e4c": e4c_worst_case, "e4d": e4d_homopolymer,
    "e5": e5_lambda, "e5more": e5_more, "e6": e6_hsp_threshold, "index": index_time,
    "kmer": kmer_stats, "noise": noise_floor, "mem": memory,
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("names", nargs="+", help="실험 이름 또는 all: " + " ".join(EXPERIMENTS))
    ap.add_argument("--quick", action="store_true", help="작은 크기로 빠르게 확인")
    ap.add_argument("--out", default=RESULTS)
    args = ap.parse_args()
    names = list(EXPERIMENTS) if "all" in args.names else args.names
    os.makedirs(args.out, exist_ok=True)
    for name in names:
        t0 = time.time()
        rows = EXPERIMENTS[name](args.quick)
        seconds = time.time() - t0
        write_csv(os.path.join(args.out, f"{name}.csv"), rows)
        write_env(os.path.join(args.out, f"{name}.env.json"), seconds)
        log(f"{name}: {len(rows)} rows, {seconds:.0f}s")


if __name__ == "__main__":
    main()
