"""End-to-end orchestrator for Color #25 (c025_dr4_compact_companions v1.0)."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parent


def _run(script: str) -> None:
    cmd = [sys.executable, "-u", str(SRC_DIR / script)]
    print(f"\n>>> Running {script}", flush=True)
    res = subprocess.run(cmd, check=False)
    if res.returncode != 0:
        raise SystemExit(res.returncode)


def main() -> None:
    for s in (
        "step1_fetch_and_sweep.py",
        "step2_classify_and_vet.py",
        "step3_report_and_figures.py",
        "step4_build_zenodo_release.py",
    ):
        _run(s)


if __name__ == "__main__":
    main()
