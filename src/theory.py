"""실험 전에 계산할 수 있는 이론값. 측정과 나란히 놓고 비교한다.

- seed_prob: 길이 L에서 연속 k개 일치가 한 번이라도 나올 확률 (치환만 고려, 정확한 DP)
- random_hits: 무작위 서열에서 우연히 같은 k-mer가 나오는 쌍의 기대 개수
- ka_lambda: Karlin-Altschul λ. 무작위 최고 지역 점수는 약 ln(mn)/λ 근처에 모인다
"""

import math


def seed_prob(L, k, q):
    """각 위치가 독립적으로 확률 q로 일치할 때, 길이 k 이상 연속 일치가 있을 확률.

    상태 = 지금 이어지고 있는 일치 길이(0..k-1). k에 닿으면 흡수된다.
    """
    if k > L:
        return 0.0
    dp = [0.0] * k
    dp[0] = 1.0
    for _ in range(L):
        nxt = [0.0] * k
        for run_len, pr in enumerate(dp):
            if pr == 0.0:
                continue
            nxt[0] += pr * (1 - q)
            if run_len + 1 < k:
                nxt[run_len + 1] += pr * q
        dp = nxt
    return 1.0 - sum(dp)


def seed_prob_indel(L, k, p, indel_ratio=0.1):
    """삽입·삭제까지 고려한 근사. 위치마다 '일치하면서 그 뒤에서 끊기지 않을' 확률을 쓴다.

    삭제와 삽입이 각각 p·ratio로 일어나면 연속 일치가 이어질 확률은 약 (1-p)(1-2·ratio·p).
    """
    return seed_prob(L, k, (1 - p) * (1 - 2 * indel_ratio * p))


def random_hsp_tail(t, k=11):
    """무관한 위치에서 생긴 씨앗을 갭 없이 늘렸을 때 점수가 t 이상일 확률.

    한쪽으로 늘릴 때 점수는 +1(확률 1/4), -1(3/4)씩 움직여 최고점이 a 이상 오를 확률이 (1/3)^a 이다.
    BLAST식은 같은 대각선의 연속 일치 중 맨 왼쪽 씨앗만 늘리므로 왼쪽 첫 칸은 반드시 불일치이고,
    그래서 왼쪽은 (1/3)^(a+1), 오른쪽은 (1/3)^a 이다. 둘을 합치면
    P(점수 = k + s) = (16 + 4s)/27 · (1/3)^s.
    """
    x = t - k
    if x <= 0:
        return 1.0
    return 1.0 - sum((16 + 4 * s) / 27 * 3.0 ** -s for s in range(x))


def random_hsps(m, n, k, t=0):
    """질의 하나에서 우연히 생기는 HSP 중 점수가 t 이상인 것의 기대 개수.

    연속 일치 하나는 HSP 하나가 되고, 그 시작은 바로 앞이 불일치여야 하므로 random_hits에 3/4를 곱한다.
    """
    return random_hits(m, n, k) * 0.75 * random_hsp_tail(t, k)


def random_hits(m, n, k):
    """서로 무관한 무작위 DNA 두 개 (길이 m, n) 사이에서 같은 k-mer 쌍의 기대 개수."""
    return max(0, m - k + 1) * max(0, n - k + 1) / 4 ** k


def ka_lambda(match=1, mismatch=-1, p_match=0.25, lo=1e-6, hi=10.0):
    """sum p_i p_j exp(λ s_ij) = 1 의 양의 해 (갭 없는 점수 기준). 이분법으로 푼다.

    +1/-1, 균일 염기이면 0.25 e^λ + 0.75 e^-λ = 1 → λ = ln 3.
    """
    def f(lam):
        return p_match * math.exp(lam * match) + (1 - p_match) * math.exp(lam * mismatch) - 1

    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def noise_floor(m, n, lam=None):
    """무작위 질의의 최고 지역 점수 근사 ln(mn)/λ (상수 K는 빼고 주된 항만)."""
    if lam is None:
        lam = ka_lambda()
    return math.log(m * n) / lam


def expected_path_score(m, p, indel_ratio=0.1, gap=-2):
    """정답 경로를 그대로 따라간 정렬의 기대 점수 (대략). 치환 m(1-2p) + 갭 2·m·p·ratio·gap."""
    return m * (1 - 2 * p) + 2 * m * p * indel_ratio * gap
