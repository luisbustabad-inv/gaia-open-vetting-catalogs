"""Orchestrator running Color #23 Phases 1 -> 2 -> 3 -> 4 sequentially with live progress logging."""

from __future__ import annotations

import subprocess
import sys
import time
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parent
PROC_DIR = SRC_DIR.parent / "data" / "processed"
LOG_PATH = PROC_DIR / "sweep_progress.log"


def _log(msg: str) -> None:
    stamp = time.strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{stamp}] {msg}"
    print(line, flush=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    with LOG_PATH.open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def main() -> None:
    steps = (
        "step1_fetch_and_sweep.py",
        "step2_classify_and_vet.py",
        "step3_report_and_figures.py",
        "step4_build_zenodo_release.py",
    )
    t0 = time.monotonic()
    for st in steps:
        _log(f"--- Launching {st} ---")
        rc = subprocess.call([sys.executable, str(SRC_DIR / st)])
        if rc != 0:
            _log(f"!!! {st} FAILED with exit code {rc} !!!")
            sys.exit(rc)
        _log(f"--- Completed {st} OK ---")
    _log(f"=== Color #23 FULL PIPELINE COMPLETE ({time.monotonic()-t0:.1f}s) ===")


if __name__ == "__main__":
    main()
