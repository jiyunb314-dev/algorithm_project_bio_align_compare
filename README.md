# DNA 서열 지역 정렬 비교: Smith-Waterman · FASTA식 · BLAST식

2026-2 고급알고리즘 개인프로젝트. 짧은 질의 서열 Q(약 200bp)가 긴 참조 서열 R의
어디와 가장 비슷한지 찾는 문제를 세 방식으로 풀고, 같은 조건에서 속도·메모리·
정확도를 비교한다.

| 방식 | 하는 일 |
| --- | --- |
| Smith-Waterman | (m+1)×(n+1) 표를 전부 채운다. 항상 최적 |
| FASTA식 | k-mer 일치를 대각선별로 세고, 많이 쌓인 대각선 주변 띠만 정렬 |
| BLAST식 | k-mer 씨앗을 늘려 보고, 점수 높은 후보 주변만 정렬 |

점수 기준은 셋 모두 일치 +1, 불일치 −1, 갭 −2다.

## 실행

GitHub Codespaces에서 저장소를 열면 터미널이 곧 실습 컨테이너다
([algorithm-env](https://github.com/lec-algorithm/algorithm-env) 템플릿과 같은 환경).

```sh
make test      # 유닛 테스트
make demo      # 세 방식으로 질의 하나를 정렬해 결과와 작업량을 나란히 보여 준다
make quick     # 모든 실험을 작은 크기로 돌리고 그래프까지 (결과는 /tmp/quick)
make results   # 모든 실험 → results/*.csv
make figures   # results/*.csv → figures/*.png 와 results/summary.md
```

참조 길이나 변이율을 바꿔 보려면 `PYTHONPATH=src python3 tools/demo.py --n 20000 --p 0.2`처럼
실행한다. 실험 일부만 돌리려면 `make results EXP="e1 e2"`처럼 이름을 준다.

## 실험

| 이름 | 바꾸는 값 | 고정 |
| --- | --- | --- |
| e1 | 참조 길이 n = 200 ~ 100,000 | p = 0.1, 질의 50개 |
| e2 | 변이율 p = 0 ~ 0.5 | n = 10,000, 질의 100개 |
| e3 | 씨앗 길이 k = 4 ~ 14 | n = 10,000, p = 0.1·0.3 |
| noise | 참조와 무관한 무작위 질의의 최고 점수 | n = 1,000 ~ 100,000, 질의 30개 |
| mem | 최대 추가 메모리 (tracemalloc, 시간 측정과 따로) | n = 1,000 ~ 100,000 |

질의는 참조에서 200bp를 잘라 치환(비율 p)과 삽입·삭제(각 p/10)를 넣어 만든다.
잘라낸 위치가 정답이다. 찾은 구간이 정답 구간의 50% 이상을 덮으면 성공으로 센다.
모든 입력은 시드로 만들어지므로(`seqdata.rng_for`) 다시 실행해도 같은 입력이 나온다.
DP 칸 수·씨앗 수 같은 카운터는 컴퓨터가 달라도 같은 값이고, 시간만 달라진다.
