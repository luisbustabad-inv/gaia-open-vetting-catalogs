"""Draft-only Zenodo uploader for Color #27 (c027_dr4_cepheid_vetting v1.0).

Reads ``ZENODO_TOKEN`` strictly from environment variable (never prints or logs it)
and NEVER auto-publishes. Always verify and click Publish manually on Zenodo.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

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
C27_ROOT = Path(__file__).resolve().parents[1]
REL_DIR = C27_ROOT / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr4_cepheid_vetting_v1.0.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.0.json"


def _md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _req(method: str, url: str, max_attempts: int = 8, **kwargs):
    for att in range(1, max_attempts + 1):
        try:
            r = requests.request(method, url, timeout=kwargs.pop("timeout", 180), **kwargs)
            if r.status_code in (429, 500, 502, 503, 504):
                wait = min(60, 4 * (2 ** (att - 1)))
                print(f"Attempt {att}/{max_attempts} failed (HTTP {r.status_code}); retrying in {wait}s...")
                time.sleep(wait)
                continue
            r.raise_for_status()
            return r
        except requests.RequestException as exc:
            if att >= max_attempts:
                raise
            wait = min(60, 4 * (2 ** (att - 1)))
            print(f"Attempt {att}/{max_attempts} failed ({type(exc).__name__}: {exc}); retrying in {wait}s...")
            time.sleep(wait)
    raise RuntimeError("Exhausted retries")


def main() -> None:
    ap = argparse.ArgumentParser()
    grp = ap.add_mutually_exclusive_group(required=True)
    grp.add_argument("--new-draft", action="store_true")
    grp.add_argument("--draft-id", type=int)
    grp.add_argument("--new-version", type=int)
    args = ap.parse_args()

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        print("ERROR: ZENODO_TOKEN environment variable is not set.", file=sys.stderr)
        sys.exit(1)
    headers = {"Authorization": f"Bearer {token}"}

    if not ZIP_PATH.exists():
        raise FileNotFoundError(ZIP_PATH)
    md5_local = _md5_file(ZIP_PATH)
    print(f"Archivo local verificado: {ZIP_PATH.name} ({ZIP_PATH.stat().st_size/1e6:.2f} MB, md5={md5_local})")
    meta = json.loads(META_PATH.read_text(encoding="utf-8"))
    print(f"Metadatos JSON válidos ({META_PATH.stat().st_size} bytes) desde {META_PATH.name}.")

    if args.new_draft:
        print("Creando borrador nuevo en Zenodo...")
        dep = _req("POST", API_BASE, headers=headers, json={}).json()
    elif args.draft_id:
        print(f"Obteniendo borrador existente {args.draft_id}...")
        dep = _req("GET", f"{API_BASE}/{args.draft_id}", headers=headers).json()
    else:
        print(f"Creando nueva versión a partir de {args.new_version}...")
        nv = _req("POST", f"{API_BASE}/{args.new_version}/actions/newversion", headers=headers).json()
        draft_url = nv["links"]["latest_draft"]
        dep = _req("GET", draft_url, headers=headers).json()

    dep_id = dep["id"]
    print(f"Borrador activo: ID={dep_id}")
    print("Actualizando metadatos del borrador...")
    dep = _req("PUT", f"{API_BASE}/{dep_id}", headers=headers, json=meta).json()
    doi_res = dep.get("metadata", {}).get("prereserve_doi", {}).get("doi", "N/A")
    print(f"Metadatos guardados OK (DOI reservado: {doi_res}).")

    for old_f in dep.get("files", []):
        fid = old_f.get("id")
        if fid:
            print(f"  Limpiando archivo previo {old_f.get('filename')} ({fid})...")
            _req("DELETE", f"{API_BASE}/{dep_id}/files/{fid}", headers=headers)

    bucket_url = dep["links"]["bucket"]
    print(f"Subiendo {ZIP_PATH.name} al bucket de Zenodo...")
    with ZIP_PATH.open("rb") as fh:
        up = _req("PUT", f"{bucket_url}/{ZIP_PATH.name}", headers=headers, data=fh, timeout=600).json()
    remote_md5 = str(up.get("checksum", "")).replace("md5:", "").strip()
    if remote_md5 != md5_local:
        raise RuntimeError(f"MD5 mismatch after upload: local={md5_local}, remote={remote_md5}")
    print(f"Subida verificada OK (md5={remote_md5}).")
    print("\nBorrador guardado correctamente (SIN publicar aún):")
    print(f"  DOI reservado: {doi_res}")
    print(f"  Revisa y pulsa Publish aquí: https://zenodo.org/uploads/{dep_id}")


if __name__ == "__main__":
    main()
