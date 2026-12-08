# 컨테이너 안에서 실행한다 (Codespaces 터미널 또는 docker compose exec lab bash).
#
#   make test      유닛 테스트
#   make quick     모든 실험을 작은 크기로 돌리고 그래프까지 (결과는 /tmp/quick)
#   make results   모든 실험 → results/*.csv. 일부만: make results EXP="e1 e2"
#   make figures   results/*.csv → figures/*.png, results/summary.md
#   make demo      세 방식으로 질의 하나를 정렬해 보여 준다
#   make mutants   구현을 일부러 틀리게 바꿔 테스트가 실패하는지 본다

PY ?= python3
EXP ?= all
export PYTHONPATH := src

.PHONY: all test quick results figures demo mutants clean

all: test

test:
	$(PY) -m unittest discover -s tests -v

quick:
	$(PY) bench/experiments.py all --quick --out /tmp/quick
	$(PY) tools/plot.py --results /tmp/quick --figures /tmp/quick/figures

results:
	$(PY) bench/experiments.py $(EXP)

figures:
	$(PY) tools/plot.py

demo:
	$(PY) tools/demo.py

mutants:
	$(PY) tools/mutants.py

clean:
	rm -rf src/__pycache__ src/align/__pycache__ tests/__pycache__ bench/__pycache__ tools/__pycache__
