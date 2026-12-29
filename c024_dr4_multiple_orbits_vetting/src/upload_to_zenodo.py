"""Upload Color #24 (v1.0) ZIP & metadata to Zenodo (draft only, never auto-publishes)."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import requests

API_BASE = "https://zenodo.org/api/deposit/depositions"
REL_DIR = Path(__file__).resolve().parents[1] / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr4_multiple_orbits_vetting_v1.0.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.0.json"


def _md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _req(method: str, url: str, headers: dict[str, str], **kwargs) -> requests.Response:
    for attempt in range(1, 9):
        try:
            r = requests.request(method, url, headers=headers, timeout=180, **kwargs)
            if r.status_code in (429, 500, 502, 503, 504):
                wait = min(60, 4 * attempt)
                print(f"Attempt {attempt}/8 failed (HTTP {r.status_code}); retrying in {wait}s...", flush=True)
                time.sleep(wait)
                continue
            r.raise_for_status()
            return r
        except Exception as exc:
            if attempt >= 8:
                raise
            wait = min(60, 4 * attempt)
            print(f"Attempt {attempt}/8 failed ({exc}); retrying in {wait}s...", flush=True)
            time.sleep(wait)
    raise RuntimeError("Retries exhausted")


def main() -> None:
    ap = argparse.ArgumentParser()
    grp = ap.add_mutually_exclusive_group(required=True)
    grp.add_argument("--new-draft", action="store_true")
    grp.add_argument("--draft-id", type=str)
    grp.add_argument("--new-version", type=str)
    args = ap.parse_args()

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        print("ERROR: ZENODO_TOKEN environment variable not set.", file=sys.stderr)
        sys.exit(2)
    headers = {"Authorization": f"Bearer {token}"}
    local_md5 = _md5(ZIP_PATH)
    meta = json.loads(META_PATH.read_text(encoding="utf-8"))
    print(f"Archivo local verificado: {ZIP_PATH.name} ({ZIP_PATH.stat().st_size/(1024*1024):.2f} MB, md5={local_md5})", flush=True)

    if args.new_draft:
        dep = _req("POST", API_BASE, headers, json={}).json()
    elif args.draft_id:
        dep = _req("GET", f"{API_BASE}/{args.draft_id}", headers).json()
    else:
        rv = _req("POST", f"{API_BASE}/{args.new_version}/actions/newversion", headers).json()
        dep = _req("GET", rv["links"]["latest_draft"], headers).json()

    dep_id = dep["id"]
    print(f"Borrador activo: ID={dep_id}", flush=True)
    dep = _req("PUT", f"{API_BASE}/{dep_id}", headers, json=meta).json()
    doi = dep.get("metadata", {}).get("prereserve_doi", {}).get("doi", "")
    print(f"Metadatos guardados OK (DOI reservado: {doi}).", flush=True)

    for f in dep.get("files", []):
        print(f"  Limpiando archivo previo {f['filename']} ({f['id']})...", flush=True)
        _req("DELETE", f"{API_BASE}/{dep_id}/files/{f['id']}", headers)

    bucket_url = dep["links"]["bucket"]
    print(f"Subiendo {ZIP_PATH.name} al bucket de Zenodo...", flush=True)
    with ZIP_PATH.open("rb") as fh:
        up = _req("PUT", f"{bucket_url}/{ZIP_PATH.name}", headers, data=fh).json()
    remote_md5 = up.get("checksum", "").replace("md5:", "")
    if remote_md5 != local_md5:
        raise RuntimeError(f"MD5 mismatch: local={local_md5} vs remote={remote_md5}")
    print(f"Subida verificada OK (md5={remote_md5}).", flush=True)
    print(f"Revisa y pulsa Publish aquí: https://zenodo.org/uploads/{dep_id}", flush=True)


if __name__ == "__main__":
    main()
