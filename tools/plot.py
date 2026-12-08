"""results/*.csv → figures/*.png 그래프와 results/summary.md 요약 수치.

    python3 tools/plot.py
    python3 tools/plot.py --results /tmp/quick --figures /tmp/quick/figures

matplotlib만 쓴다 (Dockerfile에 python3-matplotlib을 넣었다). 측정을 다시 하지
않고 CSV만 읽으므로 몇 초면 끝난다. 방식마다 색과 모양을 고정했다.
"""

import argparse
import csv
import math
import os
import statistics
import sys
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "src"))

from theory import ka_lambda, noise_floor, random_hsps, seed_prob, seed_prob_indel  # noqa: E402

RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")

STYLE = {  # 방식 → (이름, 색, 마커)
    "sw": ("Smith-Waterman", "#257de0", "o"),
    "fasta": ("FASTA-like (k=6)", "#f47230", "s"),
    "blast": ("BLAST-like (k=11)", "#00b894", "^"),
}
INK, MUTED, GRID = "#191919", "#666666", "#e3e3e3"
REASON = {  # 실패 원인 → (이름, 색)
    "ok": ("found", "#d0d0d0"),
    "lost": ("seed but lost", "#ee7fac"),
    "no_seed": ("no seed near truth", "#f2a600"),
    "noise": ("optimum elsewhere", "#6a4ce2"),
}

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "axes.edgecolor": "#999999",
    "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "legend.fontsize": 8, "lines.linewidth": 1.8, "lines.markersize": 5,
    "savefig.dpi": 200, "savefig.bbox": "tight",
})

SUMMARY = []


def note(line=""):
    SUMMARY.append(line)


def load(name):
    path = os.path.join(RES, f"{name}.csv")
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return list(csv.DictReader(f))


def num(x):
    return float(x) if x not in ("", None) else None


def wilson(k, n, z=1.96):
    if n == 0:
        return 0.0, 0.0, 0.0
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return p, max(0.0, c - h), min(1.0, c + h)


def slope(xs, ys):
    if len(xs) < 2:  # 축소판(--quick)은 점이 하나뿐일 수 있다
        return float("nan")
    a, _ = np.polyfit(np.log10(xs), np.log10(ys), 1)
    return a


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, f"{name}.png"))
    plt.close(fig)


def group(rows, *keys):
    out = defaultdict(list)
    for r in rows:
        out[tuple(r[k] for k in keys)].append(r)
    return out


# ---------------------------------------------------------------- E1
def fig_e1():
    rows = load("e1")
    if not rows:
        return
    g = group(rows, "method", "n")
    ns = sorted({int(r["n"]) for r in rows})
    stat = {}
    for (method, n), rs in g.items():
        t = [num(r["time_ms"]) for r in rs if r["time_ms"] != ""]
        stat[(method, int(n))] = {
            "time": statistics.median(t),
            "index": num(rs[0]["index_ms"]) or 0.0,
            "work": statistics.median(num(r["work"]) for r in rs),
            "cells": statistics.median(num(r["dp_cells"]) for r in rs),
            "seeds": statistics.median(num(r["seed_hits"]) for r in rs),
            "succ": sum(int(r["success"]) for r in rs) / len(rs),
        }

    idx_rows = load("index")
    if idx_rows:  # 인덱스 시간은 7회씩 따로 잰 값으로 바꾼다
        idx_ms = {(int(r["k"]), int(r["n"])): float(r["ms"]) for r in idx_rows}
        for (method, n), st in stat.items():
            k = {"fasta": 6, "blast": 11}.get(method)
            if k and (k, n) in idx_ms:
                st["index"] = idx_ms[(k, n)]

    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.0))
    note("## E1 참조 길이")
    note("| n | " + " | ".join(f"{m} 질의 ms" for m in STYLE) + " | fasta 인덱스 ms | blast 인덱스 ms |")
    note("|" + "---|" * 6)
    for n in ns:
        note(f"| {n} | " + " | ".join(f"{stat[(m, n)]['time']:.3f}" for m in STYLE) +
             f" | {stat[('fasta', n)]['index']:.3f} | {stat[('blast', n)]['index']:.3f} |")
    for m, (label, color, mk) in STYLE.items():
        t = [stat[(m, n)]["time"] for n in ns]
        big = [n for n in ns if n >= 5000]
        s = slope(big, [stat[(m, n)]["time"] for n in big])
        axes[0].plot(ns, t, marker=mk, color=color, label=f"{label}  slope {s:.2f}")
        if m != "sw":
            tot = [stat[(m, n)]["time"] + stat[(m, n)]["index"] for n in ns]
            s2 = slope(big, [stat[(m, n)]["time"] + stat[(m, n)]["index"] for n in big])
            axes[0].plot(ns, tot, ls="--", color=color, lw=1.2, label=f"  + index build  slope {s2:.2f}")
            note(f"- {m} 질의 기울기(n≥5k) {s:.2f}, 인덱스 포함 {s2:.2f}")
        else:
            note(f"- sw 기울기(n≥5k) {s:.2f}")
        w = [stat[(m, n)]["work"] for n in ns]
        sw_ = slope(big, [stat[(m, n)]["work"] for n in big])
        axes[1].plot(ns, w, marker=mk, color=color, label=f"{label}  slope {sw_:.2f}")
        note(f"- {m} 작업량 기울기(n≥5k) {sw_:.2f}, 정확도 " +
             ", ".join(f"{n}:{stat[(m, n)]['succ']:.2f}" for n in ns))
    for ax in axes:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("reference length n (log)")
    axes[0].set_ylabel("time per query, median (ms, log)")
    axes[0].set_title("Query time vs n (m = 200, p = 0.1)")
    axes[1].set_ylabel("work units per query (log)")
    axes[1].set_title("Machine-independent work vs n")
    axes[0].legend(loc="upper left")
    axes[1].legend(loc="upper left")
    save(fig, "e1_scaling")

    # 작은 n: SW 대비 비율 (같은 질의끼리 짝지어 비교)
    small = [n for n in ns if n <= 2000]
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 2.8))
    note("")
    note("작은 n, 같은 질의끼리 SW 대비 비율 (총시간 = 질의 + 인덱스):")
    for m in ("fasta", "blast"):
        label, color, mk = STYLE[m]
        med_t, lo_t, hi_t, cell_r = [], [], [], []
        for n in small:
            sw_t = {r["qid"]: num(r["time_ms"]) for r in rows
                    if r["method"] == "sw" and int(r["n"]) == n and r["time_ms"] != ""}
            sw_c = {r["qid"]: num(r["dp_cells"]) for r in rows if r["method"] == "sw" and int(r["n"]) == n}
            mine = [r for r in rows if r["method"] == m and int(r["n"]) == n]
            ratios = [(num(r["time_ms"]) + stat[(m, n)]["index"]) / sw_t[r["qid"]]
                      for r in mine if r["time_ms"] != ""]
            med = statistics.median(ratios)
            med_t.append(med)
            lo_t.append(med - min(ratios))
            hi_t.append(max(ratios) - med)
            cell_r.append(statistics.median(num(r["dp_cells"]) / sw_c[r["qid"]] for r in mine))
            note(f"- {m} n={n}: 시간비 중앙값 {med:.3f} (최소 {min(ratios):.3f}, 최대 {max(ratios):.3f}, "
                 f"SW보다 느린 질의 {sum(x > 1 for x in ratios)}/{len(ratios)}), DP칸 비 {cell_r[-1]:.3f}")
        axes[0].errorbar(small, med_t, yerr=[lo_t, hi_t], marker=mk, color=color, capsize=2, label=label)
        axes[1].plot(small, cell_r, marker=mk, color=color, label=label)
    for ax in axes:
        ax.axhline(1.0, color=STYLE["sw"][1], lw=1.2, ls="--")
        ax.text(2000, 1.03, "Smith-Waterman = 1", color=STYLE["sw"][1], ha="right", va="bottom", fontsize=8)
        ax.set_xlabel("reference length n")
        ax.set_ylim(0, 1.25)
        ax.legend(loc="center right")
    axes[0].set_ylabel("time ÷ SW time (same query)")
    axes[0].set_title("Small n: total time relative to SW (median, min–max of 10)")
    axes[1].set_ylabel("DP cells ÷ SW cells")
    axes[1].set_title("Small n: DP cells relative to SW")
    save(fig, "e1_small_n")
    note("")


# ---------------------------------------------------------------- E2 + 잡음 바닥
def fig_e2():
    rows = load("e2")
    if not rows:
        return
    ps = sorted({float(r["p"]) for r in rows})
    fig, ax = plt.subplots(figsize=(6.0, 3.0))
    note("## E2 변이율")
    note("| p | sw | fasta | blast | blast 씨앗 있음 | 이론(치환만) | fasta 점수비 | blast 점수비 |")
    note("|" + "---|" * 8)
    table = {}
    for m, (label, color, mk) in STYLE.items():
        ys, lo, hi = [], [], []
        for p in ps:
            rs = [r for r in rows if r["method"] == m and float(r["p"]) == p]
            k = sum(int(r["success"]) for r in rs)
            c, a, b = wilson(k, len(rs))
            ys.append(c)
            lo.append(max(0.0, c - a))   # 반올림 오차로 아주 작은 음수가 나오지 않게
            hi.append(max(0.0, b - c))
            table.setdefault(p, {})[m] = c
            if m != "sw":
                ratios = [num(r["ratio"]) or 0.0 for r in rs]
                table[p][m + "_ratio"] = statistics.mean(ratios)
            if m == "blast":
                table[p]["seed"] = sum(int(r["seed_in_truth"]) for r in rs) / len(rs)
        ax.errorbar(ps, ys, yerr=[lo, hi], marker=mk, color=color, capsize=2, label=label)
    theo = [seed_prob(200, 11, 1 - p) for p in ps]
    seed = [table[p]["seed"] for p in ps]
    ax.plot(ps, seed, ls=":", color=STYLE["blast"][1], lw=1.4, label="seed present near truth (k=11, measured)")
    ax.plot(ps, theo, ls="--", color=MUTED, lw=1.2, label="seed probability, substitutions only (theory)")
    theo2 = [seed_prob_indel(200, 11, p) for p in ps]
    ax.plot(ps, theo2, ls="-.", color="#999999", lw=1.2, label="seed probability with indel correction (theory)")
    note("보정 이론(삽입·삭제 포함): " + ", ".join(f"{p:.2f}:{t:.3f}" for p, t in zip(ps, theo2)))
    for p, t in zip(ps, theo):
        note(f"| {p:.2f} | {table[p]['sw']:.2f} | {table[p]['fasta']:.2f} | {table[p]['blast']:.2f} | "
             f"{table[p]['seed']:.2f} | {t:.3f} | {table[p]['fasta_ratio']:.3f} | {table[p]['blast_ratio']:.3f} |")
    ax.set_xlabel("substitution rate p (indels p/10 each)")
    ax.set_ylabel("detection rate (≥50% overlap), 95% CI")
    ax.set_title("Detection vs mutation rate (n = 10,000, 100 queries per p)")
    ax.set_ylim(-0.03, 1.05)
    ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5))
    save(fig, "e2_detection")

    # 실패 원인
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 2.8), sharey=True)
    note("")
    note("실패 원인 (질의 수):")
    for ax, m in zip(axes, ("fasta", "blast")):
        bottom = np.zeros(len(ps))
        per_p = np.array([sum(1 for r in rows if r["method"] == m and float(r["p"]) == p) for p in ps])
        for reason, (label, color) in REASON.items():
            vals = np.array([sum(1 for r in rows if r["method"] == m and float(r["p"]) == p
                                 and r["reason"] == reason) for p in ps], dtype=float)
            vals /= per_p
            ax.bar(ps, vals, width=0.04, bottom=bottom, color=color, label=label,
                   edgecolor="white", linewidth=0.8)
            bottom += vals
        ax.set_title(f"{STYLE[m][0]}: why queries were missed")
        ax.set_xlabel("substitution rate p")
        for p in ps:
            note(f"- {m} p={p:.2f}: " + ", ".join(
                f"{reason} {sum(1 for r in rows if r['method'] == m and float(r['p']) == p and r['reason'] == reason)}"
                for reason in REASON))
    axes[0].set_ylabel("share of queries")
    handles, labels = axes[1].get_legend_handles_labels()
    fig.subplots_adjust(bottom=0.27)
    fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=8, bbox_to_anchor=(0.5, 0.0))
    save(fig, "e2_reasons")

    # SW 정답 점수와 무작위 최고점
    noise = load("noise")
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 2.9))
    if noise:
        nn = sorted({int(r["n"]) for r in noise})
        mean = [statistics.mean(float(r["score"]) for r in noise if int(r["n"]) == n) for n in nn]
        mx = [max(float(r["score"]) for r in noise if int(r["n"]) == n) for n in nn]
        mn = [min(float(r["score"]) for r in noise if int(r["n"]) == n) for n in nn]
        lam = ka_lambda()
        theory = [noise_floor(200, n, lam) for n in nn]
        a, b = np.polyfit(np.log(nn), mean, 1)
        axes[0].fill_between(nn, mn, mx, color=STYLE["sw"][1], alpha=0.15, lw=0, label="min–max of 30 queries")
        axes[0].plot(nn, mean, marker="o", color=STYLE["sw"][1], label=f"mean (fit slope {a:.2f} per ln n)")
        axes[0].plot(nn, theory, ls="--", color=MUTED, label=f"ln(mn)/λ, λ = ln 3 (slope {1 / lam:.2f})")
        axes[0].set_xscale("log")
        axes[0].set_xlabel("reference length n (log)")
        axes[0].set_ylabel("best local score of a random query")
        axes[0].set_title("Noise floor: unrelated 200-bp query")
        axes[0].legend(loc="upper left")
        note("")
        note("## 잡음 바닥")
        for n, me, lo_, hi_, th in zip(nn, mean, mn, mx, theory):
            note(f"- n={n}: 평균 {me:.1f}, 최소 {lo_:.0f}, 최대 {hi_:.0f}, 이론 {th:.1f}")
        note(f"- 평균 ~ a·ln n + b: a = {a:.3f} (이론 1/λ = {1 / lam:.3f})")
    sw = [r for r in rows if r["method"] == "sw"]
    sc_mean = [statistics.mean(float(r["sw_score"]) for r in sw if float(r["p"]) == p) for p in ps]
    sc_sd = [statistics.pstdev(float(r["sw_score"]) for r in sw if float(r["p"]) == p) for p in ps]
    axes[1].errorbar(ps, sc_mean, yerr=sc_sd, marker="o", color=STYLE["sw"][1], capsize=2,
                     label="SW score, true queries (mean ± sd)")
    if noise:
        n10 = [float(r["score"]) for r in noise if int(r["n"]) == 10000]
        if n10:
            axes[1].axhspan(min(n10), max(n10), color=MUTED, alpha=0.18, lw=0,
                            label="random best score, n = 10,000")
    axes[1].set_xlabel("substitution rate p")
    axes[1].set_ylabel("local alignment score")
    axes[1].set_title("True signal meets the noise floor")
    axes[1].legend(loc="upper right")
    save(fig, "e2_noise")
    note("")
    note("SW 점수 평균(p): " + ", ".join(f"{p:.2f}:{s:.1f}" for p, s in zip(ps, sc_mean)))
    note("")


# ---------------------------------------------------------------- E3
def fig_e3():
    rows = load("e3")
    if not rows:
        return
    ks = sorted({int(r["k"]) for r in rows})
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 2.9))
    note("## E3 씨앗 길이")
    for m in ("fasta", "blast"):
        label, color, mk = STYLE[m]
        label = label.split(" (")[0]
        for p, ls in ((0.1, "-"), (0.3, "--")):
            det, tm = [], []
            for k in ks:
                rs = [r for r in rows if r["method"] == m and int(r["k"]) == k and float(r["p"]) == p]
                det.append(sum(int(r["success"]) for r in rs) / len(rs))
                tm.append(statistics.median(num(r["time_ms"]) for r in rs if r["time_ms"] != ""))
                note(f"- {m} p={p} k={k}: 검출 {det[-1]:.2f}, 시간 {tm[-1]:.2f}ms, "
                     f"씨앗 {statistics.median(num(r['seed_hits']) for r in rs):.0f}, "
                     f"DP칸 {statistics.median(num(r['dp_cells']) for r in rs):.0f}, "
                     f"작업 {statistics.median(num(r['work']) for r in rs):.0f}")
            axes[0].plot(ks, det, marker=mk, ls=ls, color=color, label=f"{label}, p = {p}")
            axes[1].plot(ks, tm, marker=mk, ls=ls, color=color, label=f"{label}, p = {p}")
    axes[0].set_ylabel("detection rate (50 queries)")
    axes[0].set_title("Shorter seeds find more ...")
    axes[1].set_ylabel("time per query, median (ms, log)")
    axes[1].set_yscale("log")
    axes[1].set_title("... but cost more")
    for ax in axes:
        ax.set_xlabel("seed length k")
        ax.set_xticks(ks)
        ax.legend(fontsize=7.5)
    save(fig, "e3_seed_length")
    note("")


# ---------------------------------------------------------------- E4 / E4b
def fig_e4():
    rows = load("e4")
    if rows:
        fr = sorted({float(r["repeat_frac"]) for r in rows})
        fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.2))
        note("## E4 반복 서열")
        for m, (label, color, mk) in STYLE.items():
            seeds, strict, loose, tm = [], [], [], []
            for f in fr:
                rs = [r for r in rows if r["method"] == m and float(r["repeat_frac"]) == f]
                seeds.append(statistics.median(num(r["seed_hits"]) for r in rs))
                strict.append(sum(int(r["success"]) for r in rs) / len(rs))
                loose.append(sum(int(r["success_any_copy"]) for r in rs) / len(rs))
                tm.append(statistics.median(num(r["time_ms"]) for r in rs if r["time_ms"] != ""))
                note(f"- {m} f={f} (사본 {rs[0]['copies']}): 씨앗 {seeds[-1]:.0f}, 원래 사본 {strict[-1]:.2f}, "
                     f"아무 사본 {loose[-1]:.2f}, 시간 {tm[-1]:.2f}ms, 후보 "
                     f"{statistics.mean(num(r['candidates']) for r in rs):.1f}, "
                     f"작업 {statistics.median(num(r['work']) for r in rs):.0f}")
            if m != "sw":
                axes[0].plot(fr, seeds, marker=mk, color=color, label=label)
            axes[1].plot(fr, strict, marker=mk, color=color, label=label)
            axes[2].plot(fr, tm, marker=mk, color=color, label=label)
        axes[0].set_ylabel("seed hits per query")
        axes[0].set_title("Seeds hit every copy")
        axes[1].set_ylabel("found the original copy")
        axes[1].set_title("Detection (strict)")
        axes[1].set_ylim(-0.03, 1.05)
        axes[2].set_ylabel("time per query (ms, log)")
        axes[2].set_yscale("log")
        axes[2].set_title("Time")
        for ax in axes:
            ax.set_xlabel("repeat fraction of reference")
        axes[1].legend(fontsize=7.5)
        save(fig, "e4_repeats")
        note("")

    for name, key, xlabel, title in (
            ("e4b", "lc_frac", "(AC)n fraction of reference (query has a 40-bp (AC)20)", "E4b"),
            ("e4c", "lc_len", "length of (AC)n inside the 200-bp query (reference 50% (AC)n)", "E4c")):
        rows = load(name)
        if not rows:
            continue
        xs = sorted({float(r[key]) for r in rows})
        variants = [("sw", "sw", "-"), ("fasta", "fasta", "-"), ("blast", "blast", "-"),
                    ("fasta_mask", "fasta", "--"), ("blast_mask", "blast", "--")]
        fig, axes = plt.subplots(1, 2, figsize=(9.2, 2.9))
        note(f"## {title} 저복잡도")
        for v, m, ls in variants:
            label, color, mk = STYLE[m]
            label = label.split(" (")[0] + (" + mask (max_occ 50)" if "mask" in v else "")
            seeds, tm = [], []
            for x in xs:
                rs = [r for r in rows if r["variant"] == v and float(r[key]) == x]
                seeds.append(statistics.median(num(r["seed_hits"]) for r in rs))
                tm.append(statistics.median(num(r["time_ms"]) for r in rs if r["time_ms"] != ""))
                note(f"- {v} {key}={x:g}: 씨앗 {seeds[-1]:.0f}, 시간 {tm[-1]:.2f}ms, "
                     f"검출 {sum(int(r['success']) for r in rs) / len(rs):.2f}, "
                     f"작업 {statistics.median(num(r['work']) for r in rs):.0f}, "
                     f"DP칸 {statistics.median(num(r['dp_cells']) for r in rs):.0f}, "
                     f"확장 {statistics.median(num(r['extensions']) for r in rs):.0f}, "
                     f"확장비교 {statistics.median(num(r['ext_steps']) for r in rs):.0f}, "
                     f"후보 {statistics.median(num(r['candidates']) for r in rs):.0f}, "
                     f"건너뛴 k-mer {statistics.median(num(r['masked']) for r in rs):.0f}")
            if m != "sw":
                axes[0].plot(xs, [max(sd, 0.8) for sd in seeds], marker=mk, ls=ls, color=color, label=label)
            axes[1].plot(xs, tm, marker=mk, ls=ls, color=color, label=label)
        axes[0].set_yscale("log")
        axes[0].set_ylabel("seed hits per query (log)")
        axes[0].set_title(f"{title}: seed hits")
        axes[1].set_yscale("log")
        axes[1].set_ylabel("time per query, median (ms, log)")
        axes[1].set_title(f"{title}: time")
        for ax in axes:
            ax.set_xlabel(xlabel, fontsize=8)
        handles, labels = axes[1].get_legend_handles_labels()
        fig.subplots_adjust(bottom=0.33)
        fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=7.5, bbox_to_anchor=(0.5, 0.0))
        save(fig, "e4b_low_complexity" if name == "e4b" else "e4c_worst_case")
        note("")


def table_e4d():
    rows = load("e4d")
    if not rows:
        return
    note("## E4d poly-A 최악 입력 (시간 중앙값 ms / 씨앗 / 작업량)")
    note("| n | p | sw | fasta | blast | blast + mask | blast ÷ sw |")
    note("|" + "---|" * 7)
    for n in sorted({int(r["n"]) for r in rows}):
        for p in sorted({float(r["p"]) for r in rows}):
            cell, t = [], {}
            for v in ("sw", "fasta", "blast", "blast_mask"):
                rs = [r for r in rows if int(r["n"]) == n and float(r["p"]) == p and r["variant"] == v]
                t[v] = statistics.median(num(r["time_ms"]) for r in rs if r["time_ms"] != "")
                cell.append(f"{t[v]:.1f} / {statistics.median(num(r['seed_hits']) for r in rs):.0f} / "
                            f"{statistics.median(num(r['work']) for r in rs):.0f}")
            note(f"| {n} | {p} | " + " | ".join(cell) + f" | {t['blast'] / t['sw']:.2f} |")
    note("")


def e2b_summary():
    rows = load("e2b")
    if not rows:
        return
    note("## E2b SW 검출률과 참조 길이 (질의 50개)")
    for n in sorted({int(r["n"]) for r in rows}):
        for p in sorted({float(r["p"]) for r in rows}):
            rs = [r for r in rows if int(r["n"]) == n and float(r["p"]) == p]
            note(f"- n={n} p={p}: 검출 {sum(int(r['success']) for r in rs) / len(rs):.2f}, "
                 f"평균 점수 {statistics.mean(float(r['score']) for r in rs):.1f}")
    note("")


def e5_more_summary():
    rows = load("e5more")
    if not rows:
        return
    note("## E5 보충 (p = 0.25, 질의 300개, SW 없이)")
    for m in ("fasta", "blast"):
        res = {}
        for ref in ("lambda", "random"):
            rs = [r for r in rows if r["method"] == m and r["ref"] == ref]
            res[ref] = (sum(int(r["success"]) for r in rs), len(rs))
            note(f"- {m} {ref}: 검출 {res[ref][0]}/{res[ref][1]} = {res[ref][0] / res[ref][1]:.3f}, "
                 f"씨앗 있음 {sum(int(r['seed_in_truth']) for r in rs) / len(rs):.3f}")
        (k1, n1), (k2, n2) = res["lambda"], res["random"]
        pp = (k1 + k2) / (n1 + n2)
        se = math.sqrt(pp * (1 - pp) * (1 / n1 + 1 / n2))
        note(f"- {m} 차이 z = {(k1 / n1 - k2 / n2) / se:.2f}")
    note("")


# ---------------------------------------------------------------- E5, k-mer, 메모리
def fig_e5():
    rows = load("e5")
    km = load("kmer")
    if rows:
        note("## E5 람다 파지 vs 같은 길이 무작위")
        note("| 참조 | p | 방식 | 검출 | 시간 ms | 씨앗 | 작업 | 점수비 |")
        note("|" + "---|" * 8)
        for ref in ("lambda", "random"):
            for p in (0.1, 0.25):
                for m in STYLE:
                    rs = [r for r in rows if r["ref"] == ref and float(r["p"]) == p and r["method"] == m]
                    if not rs:
                        continue
                    note(f"| {ref} | {p} | {m} | {sum(int(r['success']) for r in rs) / len(rs):.2f} | "
                         f"{statistics.median(num(r['time_ms']) for r in rs if r['time_ms'] != ''):.2f} | "
                         f"{statistics.median(num(r['seed_hits']) for r in rs):.0f} | "
                         f"{statistics.median(num(r['work']) for r in rs):.0f} | "
                         f"{statistics.mean(num(r['ratio']) or 0 for r in rs):.3f} |")
        note("")
    if km:
        fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.2))
        ks = sorted({int(r["k"]) for r in km})
        note("k-mer 분포 (lambda / random):")
        for ref, ls, color in (("lambda", "-", "#257de0"), ("random", "--", MUTED)):
            mo = [int(next(r for r in km if r["ref"] == ref and int(r["k"]) == k)["max_occ"]) for k in ks]
            dist = [int(next(r for r in km if r["ref"] == ref and int(r["k"]) == k)["distinct"]) for k in ks]
            sh = [float(next(r for r in km if r["ref"] == ref and int(r["k"]) == k)["self_hits"]) for k in ks]
            axes[0].plot(ks, mo, marker="o", ls=ls, color=color, label=ref)
            axes[1].plot(ks, sh, marker="o", ls=ls, color=color, label=ref)
            note(f"- {ref}: max_occ " + ", ".join(f"k{k}:{v}" for k, v in zip(ks, mo)))
            note(f"- {ref}: distinct " + ", ".join(f"k{k}:{v}" for k, v in zip(ks, dist)))
            note(f"- {ref}: Σc²/N " + ", ".join(f"k{k}:{v:.3f}" for k, v in zip(ks, sh)))
        axes[0].set_yscale("log")
        axes[0].set_ylabel("occurrences of the most common k-mer (log)")
        axes[0].set_title("Most common k-mer")
        axes[1].set_yscale("log")
        axes[1].set_ylabel("expected hits per looked-up k-mer, Σc²/N (log)")
        axes[1].set_title("Hits returned by one index lookup")
        for ax in axes:
            ax.set_xlabel("k")
            ax.legend()
        save(fig, "e5_kmer")
        note("")


# ---------------------------------------------------------------- E6
def fig_e6():
    rows = load("e6")
    if not rows:
        return
    ns = sorted({int(r["n"]) for r in rows})
    ps = sorted({float(r["p"]) for r in rows})
    ts = sorted({int(r["min_hsp"]) for r in rows})
    xs = range(len(ts))
    labels = ["off" if t == 0 else str(t) for t in ts]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 2.9))
    note("## E6 BLAST식 HSP 점수 임계값 (min_hsp)")
    for n, color in zip(ns, ("#9aa7b8", "#2b6cb0")):
        rs = [r for r in rows if int(r["n"]) == n and float(r["p"]) == ps[0]]
        cand = [statistics.mean(num(r["candidates"]) for r in rs if int(r["min_hsp"]) == t) for t in ts]
        tm = [statistics.median(num(r["time_ms"]) for r in rs if int(r["min_hsp"]) == t and r["time_ms"] != "")
              for t in ts]
        # 정답 HSP 1개 + 우연한 HSP(포아송, 많아야 top-1 = 2개)
        lam = [random_hsps(200, n, 11, t) for t in ts]
        pred = [1 + sum(min(2, j) * math.exp(-x) * x ** j / math.factorial(j) for j in range(30)) for x in lam]
        axes[0].plot(xs, cand, marker="o", color=color, label=f"n = {n:,}")
        axes[0].plot(xs, pred, ls=":", color=color, label=f"theory, n = {n:,}")
        axes[1].plot(xs, tm, marker="o", color=color, label=f"n = {n:,}")
        for t, c, pr, x in zip(ts, cand, pred, tm):
            note(f"- n={n} p={ps[0]} T={t}: 창 정렬 후보 {c:.2f} (이론 {pr:.2f}), 시간 {x:.2f}ms")
    big = ns[-1]
    for p, ls in zip(ps, ("-", "--", ":")):
        rs = [r for r in rows if int(r["n"]) == big and float(r["p"]) == p]
        det = [sum(int(r["success"]) for r in rs if int(r["min_hsp"]) == t) /
               sum(1 for r in rs if int(r["min_hsp"]) == t) for t in ts]
        axes[2].plot(xs, det, marker="o", ls=ls, color="#2b6cb0", label=f"p = {p}")
        note(f"- n={big} p={p} 검출률: " + ", ".join(f"T={t} {d:.2f}" for t, d in zip(ts, det)))
    axes[0].set_ylabel("windows aligned per query (mean)")
    axes[0].set_title("Fewer chance HSPs ...")
    axes[1].set_ylabel("time per query, median (ms)")
    axes[1].set_title("... so n = 100,000 costs like 10,000")
    axes[2].set_ylabel(f"detection rate (n = {big:,})")
    axes[2].set_ylim(0, 1.05)
    axes[2].set_title("Detection barely changes")
    for ax in axes:
        ax.set_xticks(list(xs))
        ax.set_xticklabels(labels)
        ax.set_xlabel("HSP score threshold T")
        ax.legend(fontsize=7)
    save(fig, "e6_hsp_threshold")
    note("")


def fig_mem():
    rows = load("mem")
    if not rows:
        return
    ns = sorted({int(r["n"]) for r in rows})
    fig, ax = plt.subplots(figsize=(5.6, 3.4))
    note("## 메모리 (MB)")
    for m, (label, color, mk) in STYLE.items():
        q = [int(next(r for r in rows if r["method"] == m and int(r["n"]) == n)["query_bytes"]) / 1e6 for n in ns]
        ax.plot(ns, q, marker=mk, color=color, label=f"{label}: query")
        if m != "sw":
            ix = [int(next(r for r in rows if r["method"] == m and int(r["n"]) == n)["index_bytes"]) / 1e6
                  for n in ns]
            ax.plot(ns, ix, marker=mk, ls="--", color=color, label=f"{label}: index")
            note(f"- {m} 인덱스 " + ", ".join(f"{n}:{v:.2f}" for n, v in zip(ns, ix)))
        note(f"- {m} 질의 " + ", ".join(f"{n}:{v:.2f}" for n, v in zip(ns, q)))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("reference length n (log)")
    ax.set_ylabel("peak extra memory (MB, log)")
    ax.set_title("Memory (tracemalloc, separate run)")
    ax.legend(fontsize=7.5)
    save(fig, "memory")
    note("")


def fig_dotplot():
    """한 질의의 k=6 일치를 점으로 찍은 dot plot. 정답 대각선과 우연한 일치가 보인다."""
    from seqdata import mutate, random_dna, rng_for
    rng = rng_for("dotplot")
    ref = random_dna(1200, rng)
    s = 600
    q = mutate(ref[s:s + 200], 0.15, rng)
    k = 6
    idx = defaultdict(list)
    for j in range(len(ref) - k + 1):
        idx[ref[j:j + k]].append(j)
    pts = [(j, i) for i in range(len(q) - k + 1) for j in idx.get(q[i:i + k], [])]
    on = [(j, i) for j, i in pts if abs((j - i) - s) <= 16]
    off = [(j, i) for j, i in pts if abs((j - i) - s) > 16]
    fig, ax = plt.subplots(figsize=(6.4, 2.6))
    xs = np.array([s - 16, s + 216])
    ax.fill_between(xs, xs - s - 16, xs - s + 16, color=STYLE["fasta"][1], alpha=0.15, lw=0,
                    label="band searched by FASTA-like (±16)")
    ax.scatter([p[0] for p in off], [p[1] for p in off], s=6, color="#9c9c9c", label=f"chance hits ({len(off)})")
    ax.scatter([p[0] for p in on], [p[1] for p in on], s=8, color=STYLE["fasta"][1],
               label=f"hits on the true diagonal ({len(on)})")
    ax.set_xlim(0, len(ref))
    ax.set_ylim(len(q), 0)
    ax.set_xlabel("reference position j")
    ax.set_ylabel("query position i")
    ax.set_title("Dot plot of shared 6-mers (n = 1,200, p = 0.15)")
    ax.legend(loc="lower left", fontsize=7.5, markerscale=1.5)
    ax.grid(False)
    save(fig, "dotplot")
    note(f"dot plot: 정답 대각선 {len(on)}개, 우연 {len(off)}개")


def main():
    global RES, FIG
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=RES, help="CSV를 읽을 폴더 (summary.md도 여기에 쓴다)")
    ap.add_argument("--figures", default=FIG, help="그래프를 저장할 폴더")
    args = ap.parse_args()
    RES, FIG = args.results, args.figures
    for fn in (fig_e1, fig_e2, e2b_summary, fig_e3, fig_e4, table_e4d, fig_e5, e5_more_summary, fig_e6, fig_mem,
               fig_dotplot):
        fn()
    with open(os.path.join(RES, "summary.md"), "w") as f:
        f.write("# 결과 요약 (tools/plot.py가 CSV에서 계산)\n\n" + "\n".join(SUMMARY) + "\n")
    print(f"{os.path.relpath(FIG)}/ 와 {os.path.relpath(RES)}/summary.md 를 다시 만들었다")


if __name__ == "__main__":
    main()
