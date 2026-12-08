"""정렬 결과와 작업량 카운터.

세 방식은 모두 같은 Hit을 돌려주고 같은 Counter에 작업량을 쌓는다.
그래서 벤치와 테스트는 방식 이름을 몰라도 셋을 똑같이 다룰 수 있다.
"""

from dataclasses import dataclass, field


@dataclass
class Hit:
    score: int
    q_start: int  # 질의에서 정렬이 시작하는 위치 (0부터, 포함)
    q_end: int    # 끝 위치 (포함하지 않음)
    r_start: int  # 참조에서의 시작 위치
    r_end: int
    aq: str = ""  # 정렬된 질의 (갭은 '-')
    ar: str = ""  # 정렬된 참조


@dataclass
class Counter:
    """실행 시간과 달리 컴퓨터가 바뀌어도 같은 값이 나오는 작업량."""

    dp_cells: int = 0      # 채운 DP 칸 수 (전체·띠·창 정렬 모두)
    kmer_lookups: int = 0  # 해시 테이블 조회 횟수 (질의의 k-mer 수)
    seed_hits: int = 0     # 조회로 얻은 (질의 위치, 참조 위치) 쌍의 수
    masked: int = 0        # 너무 흔해서 건너뛴 k-mer 수
    extensions: int = 0    # X-drop 확장 횟수 (BLAST식)
    ext_steps: int = 0     # 확장하며 비교한 염기 수
    candidates: int = 0    # 마지막에 다시 정렬한 후보 구간 수
    extra: dict = field(default_factory=dict)

    def work(self):
        """한 단위로 합친 총 작업량 (DP 칸 + 조회 + 씨앗 + 확장 비교)."""
        return self.dp_cells + self.kmer_lookups + self.seed_hits + self.ext_steps
