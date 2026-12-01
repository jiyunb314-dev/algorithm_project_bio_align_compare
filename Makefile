# 컨테이너 안에서 실행한다 (Codespaces 터미널 또는 docker compose exec lab bash).
#
#   make test   유닛 테스트

PY ?= python3
export PYTHONPATH := src

.PHONY: all test clean

all: test

test:
	$(PY) -m unittest discover -s tests -v

clean:
	rm -rf src/__pycache__ src/align/__pycache__ tests/__pycache__
