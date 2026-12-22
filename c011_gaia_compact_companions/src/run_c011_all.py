"""Autonomous end-to-end runner for Color #11 (steps 1 through 4 sequentially).

Executes Phase 1 catalog fetch, Phase 2 12-thread ZTF DR sweep + multi-core Fourier vetting,
Phase 3 figures + bilingual report + README, and Phase 4 SHA-256 Zenodo v1.0 packaging with
zero intermediate manual intervention.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

from pathlib import Path
import subprocess
import sys
import time

C11_DIR = Path(__file__).resolve().parents[1]
SRC_DIR = C11_DIR / "src"


def _run_step(script_name: str, extra_args: list[str] | None = None) -> None:
    """Run one pipeline step script in the active Python interpreter and assert exit code 0."""
    cmd = [sys.executable, "-u", str(SRC_DIR / script_name)] + (extra_args or [])
    print(f"\n========== START {script_name} ==========", flush=True)
    t0 = time.time()
    proc = subprocess.run(cmd, check=False)
    if proc.returncode != 0:
        raise SystemExit(f"Step {script_name} failed with exit code {proc.returncode}")
    print(f"========== DONE {script_name} ({(time.time() - t0)/60.0:.1f} min) ==========", flush=True)


def main() -> None:
    """Run Color #11 steps 1-4 sequentially end-to-end."""
    t_all = time.time()
    _run_step("step1_fetch_catalogs.py")
    _run_step("step2_ztf_sweep.py", ["--workers", "12"])
    _run_step("step3_report_and_figures.py")
    _run_step("step4_build_zenodo_release.py")
    print(f"\nALL COLOR #11 STEPS COMPLETE in {(time.time() - t_all)/60.0:.1f} min!", flush=True)


if __name__ == "__main__":
    main()
