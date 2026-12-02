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
```

참조 길이나 변이율을 바꿔 보려면 `PYTHONPATH=src python3 tools/demo.py --n 20000 --p 0.2`처럼
실행한다.
