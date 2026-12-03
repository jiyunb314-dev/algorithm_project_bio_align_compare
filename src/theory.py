"""실험 전에 계산할 수 있는 이론값. 측정과 나란히 놓고 비교한다.

- seed_prob: 길이 L에서 연속 k개 일치가 한 번이라도 나올 확률 (치환만 고려, 정확한 DP)
"""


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
