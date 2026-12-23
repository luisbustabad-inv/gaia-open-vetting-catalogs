"""Autonomous sequential runner for Color #12: step1 -> step2 -> step3 -> step4.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

from pathlib import Path
import subprocess
import sys

SRC_DIR = Path(__file__).resolve().parent


def main() -> None:
    """Execute all four Color #12 pipeline stages sequentially, halting on first error."""
    steps = [
        "step1_prepare_parent_index.py",
        "step2_parallel_bls_sweep.py",
        "step3_report_and_figures.py",
        "step4_build_zenodo_release.py",
    ]
    for name in steps:
        script = SRC_DIR / name
        print(f"\n========== START {name} ==========", flush=True)
        proc = subprocess.run([sys.executable, "-u", str(script)], check=False)
        if proc.returncode != 0:
            print(f"Step {name} failed with exit code {proc.returncode}", flush=True)
            raise SystemExit(proc.returncode)
    print("\n========== C012 ALL DONE ==========", flush=True)


if __name__ == "__main__":
    main()
