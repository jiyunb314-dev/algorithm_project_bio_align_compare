"""세 방식이 함께 쓰는 점수 기준.

일치 +1, 불일치 -1, 갭 -2 (선형 갭). 중간 제출에서 정한 값 그대로다.
"""

MATCH = 1
MISMATCH = -1
GAP = -2


def sub(a, b):
    """두 염기를 맞붙였을 때의 점수."""
    return MATCH if a == b else MISMATCH


def score_alignment(aq, ar):
    """정렬된 두 문자열(갭은 '-')을 처음부터 끝까지 다시 채점한다.

    정렬 함수가 보고한 점수와 실제 정렬이 맞는지 확인하는 데 쓴다.
    """
    if len(aq) != len(ar):
        raise ValueError("aligned strings must have the same length")
    total = 0
    for a, b in zip(aq, ar):
        if a == "-" or b == "-":
            total += GAP
        else:
            total += sub(a, b)
    return total
