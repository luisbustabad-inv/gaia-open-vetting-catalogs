"""Orchestrator for Color #27 (c027_dr4_cepheid_vetting): runs Steps 1 -> 4 sequentially."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parent


def main() -> None:
    for script in (
        "step1_fetch_and_sweep.py",
        "step2_classify_and_vet.py",
        "step3_report_and_figures.py",
        "step4_build_zenodo_release.py",
    ):
        print(f"\n=== Running {script} ===", flush=True)
        res = subprocess.run([sys.executable, str(SRC_DIR / script)], check=False)
        if res.returncode != 0:
            raise SystemExit(res.returncode)
    print("\n=== Color #27 full pipeline finished cleanly ===", flush=True)


if __name__ == "__main__":
    main()
