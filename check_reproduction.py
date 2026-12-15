"""
Run both simulations and compare the results with the reference copies in expected/.

    python check_reproduction.py

Exit code 0 means every comparison passed. Works the same on Linux, macOS and Windows.
Figures (PNG) are not compared byte-for-byte because font rendering can differ between
operating systems; the plotted numbers are checked through malus_curves.csv instead.
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ENV = {**os.environ, "MPLBACKEND": "Agg", "PYTHONIOENCODING": "utf-8"}


def run(script, *args):
    proc = subprocess.run(
        [sys.executable, str(ROOT / "src" / script), *args],
        capture_output=True, text=True, encoding="utf-8", env=ENV, cwd=ROOT,
    )
    if proc.returncode != 0:
        print(proc.stderr)
        sys.exit(f"{script} failed (exit code {proc.returncode})")
    return proc.stdout


def lines(text):
    return [ln.rstrip() for ln in text.splitlines()]


def read(path):
    return path.read_text(encoding="utf-8")


def main():
    checks = []

    got = run("dj_qiskit.py")
    checks.append(("Qiskit circuit output",
                   lines(got) == lines(read(ROOT / "expected" / "qiskit_output.txt"))))

    got = run("dj_optical.py", "--no-show")
    checks.append(("Optical simulation summary",
                   lines(got) == lines(read(ROOT / "expected" / "optical_output.txt"))))

    checks.append(("Optical simulation data (malus_curves.csv)",
                   lines(read(ROOT / "output" / "malus_curves.csv"))
                   == lines(read(ROOT / "expected" / "malus_curves.csv"))))

    for name, ok in checks:
        print(f"[{'PASS' if ok else 'FAIL'}] {name}")
    sys.exit(0 if all(ok for _, ok in checks) else 1)


if __name__ == "__main__":
    main()
