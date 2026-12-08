"""측정 도구. 정렬 코드는 자기가 측정당하는 줄 모른다.

- 정확도와 카운터: 질의마다 한 번 실행 (결과가 결정적이라 반복할 필요가 없다)
- 시간: 질의 일부를 여러 번 실행해 중앙값. 측정하는 동안 GC를 멈추고,
  반복마다 방식의 실행 순서를 돌린다
- 메모리: tracemalloc을 켜면 느려지므로 시간 측정과 따로 실행한다
"""

import csv
import gc
import json
import os
import platform
import statistics
import subprocess
import time
import tracemalloc

from align import Counter, build_index, index_k, run


def overlap_frac(hit, start, end):
    """찾은 구간과 정답 구간이 겹치는 길이 ÷ 정답 길이."""
    if hit is None:
        return 0.0
    return max(0, min(hit.r_end, end) - max(hit.r_start, start)) / (end - start)


def seed_in_truth(q, index, k, start, end, slack=30):
    """정답 구간(앞뒤 slack 포함) 안에 질의와 같은 k-mer가 하나라도 있는가."""
    lo, hi = start - slack, end + slack
    for i in range(len(q) - k + 1):
        for j in index.get(q[i:i + k], ()):
            if lo <= j <= hi:
                return True
    return False


def median_time(fn, reps):
    gc_was = gc.isenabled()
    gc.disable()
    try:
        times = []
        for _ in range(reps):
            t0 = time.perf_counter()
            fn()
            times.append(time.perf_counter() - t0)
    finally:
        if gc_was:
            gc.enable()
    return statistics.median(times), min(times), max(times)


class Runner:
    """참조 하나와 질의 목록에 대해 여러 방식을 같은 조건으로 실행한다.

    variants: [(이름, 방식, 파라미터 dict)]  예) ("blast_k8", "blast", {"k": 8})
    """

    def __init__(self, ref, queries, variants, sw_cache=None):
        self.ref = ref
        self.queries = queries
        self.variants = variants
        self.indexes = {}
        self.index_ms = {}
        self.sw = sw_cache if sw_cache is not None else {}

    def index(self, k):
        if k not in self.indexes:
            t, _, _ = median_time(lambda: build_index(self.ref, k), 3)
            self.indexes[k] = build_index(self.ref, k)
            self.index_ms[k] = t * 1000
        return self.indexes[k]

    def sw_result(self, qd):
        key = qd["qid"]
        if key not in self.sw:
            self.sw[key] = run("sw", qd["seq"], self.ref)
        return self.sw[key]

    def accuracy_rows(self, base):
        rows = []
        for name, method, params in self.variants:
            k = index_k(method, **params)
            idx = self.index(k) if k else None
            for qd in self.queries:
                c = Counter()
                hit = run(method, qd["seq"], self.ref, index=idx, counter=c, **params)
                swh = self.sw_result(qd) if method != "sw" else hit
                ov = overlap_frac(hit, qd["start"], qd["end"])
                sw_ok = overlap_frac(swh, qd["start"], qd["end"]) >= 0.5
                score = hit.score if hit else 0
                seeded = seed_in_truth(qd["seq"], idx, k, qd["start"], qd["end"]) if k else None
                if ov >= 0.5:
                    reason = "ok"
                elif not sw_ok:
                    reason = "noise"       # 최적 정렬조차 다른 곳이 더 높다
                elif k and not seeded:
                    reason = "no_seed"     # 정답 근처에 씨앗이 하나도 없다
                else:
                    reason = "lost"        # 씨앗은 있었지만 후보에서 밀렸다
                row = dict(base)
                row.update({
                    "variant": name, "method": method, "k": k or "",
                    "qid": qd["qid"], "start": qd["start"], "end": qd["end"], "qlen": len(qd["seq"]),
                    "score": score, "sw_score": swh.score if swh else 0,
                    "ratio": round(score / swh.score, 4) if swh and swh.score else "",
                    "overlap": round(ov, 3), "success": int(ov >= 0.5), "reason": reason,
                    "seed_in_truth": "" if seeded is None else int(seeded),
                    "r_start": hit.r_start if hit else "", "r_end": hit.r_end if hit else "",
                    "dp_cells": c.dp_cells, "kmer_lookups": c.kmer_lookups, "seed_hits": c.seed_hits,
                    "masked": c.masked, "extensions": c.extensions, "ext_steps": c.ext_steps,
                    "candidates": c.candidates, "work": c.work(),
                    "index_ms": round(self.index_ms.get(k, 0.0), 3) if k else 0.0,
                })
                for key in ("top_diag_count", "best_hsp"):
                    row[key] = c.extra.get(key, "")
                rows.append(row)
        return rows

    def timing(self, n_queries, reps):
        """{(variant, qid): (중앙값 ms, 최소, 최대)}. 반복마다 방식 순서를 돌린다."""
        out = {}
        tq = self.queries[:n_queries]
        order = list(self.variants)
        for rep in range(reps):
            rot = order[rep % len(order):] + order[:rep % len(order)]
            for name, method, params in rot:
                k = index_k(method, **params)
                idx = self.index(k) if k else None
                for qd in tq:
                    gc.disable()
                    t0 = time.perf_counter()
                    run(method, qd["seq"], self.ref, index=idx, **params)
                    dt = (time.perf_counter() - t0) * 1000
                    gc.enable()
                    out.setdefault((name, qd["qid"]), []).append(dt)
        return {key: (statistics.median(v), min(v), max(v)) for key, v in out.items()}


def attach_timing(rows, timing):
    for row in rows:
        t = timing.get((row["variant"], row["qid"]))
        row["time_ms"] = round(t[0], 4) if t else ""
        row["time_min_ms"] = round(t[1], 4) if t else ""
        row["time_max_ms"] = round(t[2], 4) if t else ""
    return rows


def peak_memory(fn):
    """fn 실행 중 Python 객체가 추가로 잡은 최대 바이트."""
    gc.collect()
    tracemalloc.start()
    try:
        fn()
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    return peak


def write_csv(path, rows):
    if not rows:
        return
    fields = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def environment():
    cpu = platform.processor()
    try:
        with open("/proc/cpuinfo") as f:
            for line in f:
                if line.startswith("model name"):
                    cpu = line.split(":", 1)[1].strip()
                    break
    except OSError:
        pass
    try:
        commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True,
                                text=True, check=False).stdout.strip()
    except OSError:
        commit = ""
    return {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "cpu": cpu,
        "cores": os.cpu_count(),
        "commit": commit,
        "time": time.strftime("%Y-%m-%d %H:%M:%S"),
    }


def write_env(path, seconds=None):
    env = environment()
    if seconds is not None:
        env["seconds"] = round(seconds)
    with open(path, "w") as f:
        json.dump(env, f, ensure_ascii=False, indent=2)
