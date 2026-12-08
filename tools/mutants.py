"""변이 테스트: 구현을 한 군데씩 일부러 틀리게 바꾸고, 테스트가 실패하는지 확인한다.

    PYTHONPATH=src python3 tools/mutants.py

src/와 tests/를 임시 폴더에 복사한 뒤 바꾸므로 원본 파일은 그대로 남는다.
"""

import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

# (설명, 파일, 바꿀 문자열, 바꿀 내용)
MUTANTS = [
    ("SW: 음수를 0으로 바꾸지 않음 (지역 → 전역에 가까워짐)",
     "src/align/sw.py", "            if h < 0:\n                h = 0\n            append(h)",
     "            append(h)"),
    ("SW: 갭 점수를 -1로 계산", "src/align/sw.py", "            up += GAP", "            up += GAP + 1"),
    ("SW: 역추적에서 대각선 대신 위쪽을 먼저 봄", "src/align/sw.py",
     "        if h == rows[i - 1][j - 1] + sub(q[i - 1], r[j - 1]):",
     "        if h == rows[i - 1][j] + GAP:\n            aq.append(q[i - 1]); ar.append('-'); i -= 1\n"
     "        elif h == rows[i - 1][j - 1] + sub(q[i - 1], r[j - 1]):"),
    ("띠 정렬: 위쪽 이웃을 idx로 잘못 읽음", "src/align/sw.py",
     "            u = prev[idx + 1] + GAP", "            u = prev[idx] + GAP"),
    ("FASTA식: 대각선을 i - j로 셈", "src/align/fasta_like.py", "            d = j - i\n            diag_count",
     "            d = i - j\n            diag_count"),
    ("BLAST식: X-drop 조건을 반대로", "src/align/blast_like.py",
     "        elif s < best - xdrop:\n            break\n        qi += 1",
     "        elif s > best - xdrop:\n            break\n        qi += 1"),
    ("BLAST식: 창의 여유(margin)를 0으로", "src/align/blast_like.py",
     "hit = sw_window(q, r, d - margin, d + m + margin, counter)", "hit = sw_window(q, r, d, d + m, counter)"),
    ("이론: 씨앗 확률에서 불일치 전이를 빠뜨림", "src/theory.py",
     "            nxt[0] += pr * (1 - q)\n", ""),
]


def run_tests(root):
    env = dict(os.environ, PYTHONPATH=os.path.join(root, "src"))
    out = subprocess.run([sys.executable, "-m", "unittest", "discover", "-s", "tests"],
                         cwd=root, env=env, capture_output=True, text=True, timeout=600)
    text = out.stdout + out.stderr
    m = re.search(r"FAILED \((.*)\)", text)
    if out.returncode == 0:
        return 0, "통과 (잡지 못함)"
    fails = sum(int(x) for x in re.findall(r"(?:failures|errors)=(\d+)", m.group(1))) if m else -1
    return fails, f"실패 {fails}개"


def main():
    base, _ = run_tests(ROOT)
    print(f"원본: 실패 {base}개\n")
    for desc, rel, old, new in MUTANTS:
        tmp = tempfile.mkdtemp()
        try:
            for d in ("src", "tests"):
                shutil.copytree(os.path.join(ROOT, d), os.path.join(tmp, d))
            path = os.path.join(tmp, rel)
            with open(path) as f:
                src = f.read()
            assert src.count(old) == 1, desc
            with open(path, "w") as f:
                f.write(src.replace(old, new))
            _, msg = run_tests(tmp)
            print(f"- {desc}: {msg}")
        finally:
            shutil.rmtree(tmp)


if __name__ == "__main__":
    main()
