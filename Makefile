# 컨테이너 안에서 실행한다 (Codespaces 터미널 또는 docker compose exec lab bash).
#
#   make test      유닛 테스트
#   make quick     실험을 작은 크기로 빠르게 (결과는 /tmp/quick)
#   make results   실험 → results/*.csv
#   make demo      세 방식으로 질의 하나를 정렬해 보여 준다

PY ?= python3
export PYTHONPATH := src

.PHONY: all test quick results demo clean

all: test

test:
	$(PY) -m unittest discover -s tests -v

quick:
	$(PY) bench/experiments.py all --quick --out /tmp/quick

results:
	$(PY) bench/experiments.py all

demo:
	$(PY) tools/demo.py

clean:
	rm -rf src/__pycache__ src/align/__pycache__ tests/__pycache__ bench/__pycache__ tools/__pycache__
