"""Upload Color #16 release ZIP to Zenodo (draft-only; token strictly from ZENODO_TOKEN env).

Usage:
    .venv\\Scripts\\python.exe c016_hotsd_compact_binaries\\src\\upload_to_zenodo.py --new-draft
    .venv\\Scripts\\python.exe c016_hotsd_compact_binaries\\src\\upload_to_zenodo.py --draft-id <ID>
    .venv\\Scripts\\python.exe c016_hotsd_compact_binaries\\src\\upload_to_zenodo.py --new-version <PUBLISHED_ID>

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

REL_DIR = Path(__file__).resolve().parents[1] / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr3_hotsd_compact_binaries_v1.1.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.1.json"
API = "https://zenodo.org/api/deposit/depositions"


def _md5_file(path: Path) -> str:
    """Return hex MD5 checksum of a local file."""
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _req(method: str, url: str, headers: dict[str, str], **kwargs) -> requests.Response:
    """Execute HTTP request with exponential backoff on transient Zenodo/network errors."""
    last_exc: Exception | None = None
    for attempt in range(1, 7):
        try:
            r = requests.request(method, url, headers=headers, timeout=180, **kwargs)
            if r.status_code in (429, 500, 502, 503, 504):
                raise RuntimeError(f"HTTP {r.status_code}: {r.text[:300]}")
            return r
        except Exception as exc:
            last_exc = exc
            if attempt < 6:
                wait_s = min(60, 2 ** (attempt + 1))
                print(f"Attempt {attempt}/6 failed ({exc}); retrying in {wait_s}s...", flush=True)
                time.sleep(wait_s)
    raise RuntimeError(f"Zenodo request {method} {url} failed after 6 attempts: {last_exc}") from last_exc


def main() -> None:
    """Create or update a private Zenodo draft deposition with MD5 verification."""
    parser = argparse.ArgumentParser(description="Upload Color #16 v1.1 release ZIP to Zenodo draft.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--new-draft", action="store_true", help="Create a brand-new draft.")
    group.add_argument("--draft-id", type=str, help="Update an existing unpublished draft ID.")
    group.add_argument("--new-version", type=str, help="Create a new v1.1 draft version of a published record ID.")
    args = parser.parse_args()

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        print("ERROR: Set ZENODO_TOKEN in your environment first.", file=sys.stderr)
        sys.exit(1)
    if not ZIP_PATH.exists():
        print(f"ERROR: Missing ZIP {ZIP_PATH}. Run step4_build_zenodo_release.py first.", file=sys.stderr)
        sys.exit(1)

    local_md5 = _md5_file(ZIP_PATH)
    size_mb = ZIP_PATH.stat().st_size / (1024 * 1024)
    print(f"Archivo local verificado: {ZIP_PATH.name} ({size_mb:.2f} MB, md5={local_md5})", flush=True)

    meta_raw = META_PATH.read_text(encoding="utf-8")
    meta_obj = json.loads(meta_raw)
    print(f"Metadatos JSON válidos ({len(meta_raw.encode('utf-8'))} bytes) desde {META_PATH.name}.", flush=True)

    headers = {"Authorization": f"Bearer {token}"}
    if args.new_draft:
        print("Creando borrador nuevo en Zenodo...", flush=True)
        r = _req("POST", API, headers=headers, json={})
        r.raise_for_status()
        dep = r.json()
    elif args.new_version:
        print(f"Creando nueva versión (v1.1) a partir de la publicación {args.new_version}...", flush=True)
        rv = _req("POST", f"{API}/{args.new_version}/actions/newversion", headers=headers)
        rv.raise_for_status()
        draft_url = rv.json()["links"]["latest_draft"]
        r = _req("GET", draft_url, headers=headers)
        r.raise_for_status()
        dep = r.json()
    else:
        print(f"Obteniendo borrador existente {args.draft_id}...", flush=True)
        r = _req("GET", f"{API}/{args.draft_id}", headers=headers)
        r.raise_for_status()
        dep = r.json()

    dep_id = dep["id"]
    print(f"Borrador activo: ID={dep_id}", flush=True)
    print("Actualizando metadatos del borrador...", flush=True)
    r_m = _req("PUT", f"{API}/{dep_id}", headers=headers, json=meta_obj)
    r_m.raise_for_status()
    dep = r_m.json()
    doi_res = dep.get("metadata", {}).get("prereserve_doi", {}).get("doi", f"10.5281/zenodo.{dep_id}")
    print(f"Metadatos guardados OK (DOI reservado: {doi_res}).", flush=True)

    for fobj in dep.get("files", []):
        fid = fobj.get("id")
        fname = fobj.get("filename")
        if fid:
            print(f"  Limpiando archivo previo {fname} ({fid})...", flush=True)
            _req("DELETE", f"{API}/{dep_id}/files/{fid}", headers=headers).raise_for_status()

    bucket = dep["links"]["bucket"]
    print(f"Subiendo {ZIP_PATH.name} al bucket de Zenodo...", flush=True)
    zip_bytes = ZIP_PATH.read_bytes()
    r_up = _req("PUT", f"{bucket}/{ZIP_PATH.name}", headers=headers, data=zip_bytes)
    r_up.raise_for_status()
    remote_cs = r_up.json().get("checksum", "").replace("md5:", "")
    if remote_cs != local_md5:
        raise RuntimeError(f"MD5 mismatch! local={local_md5} remote={remote_cs}")
    print(f"Subida verificada OK (md5={local_md5}).", flush=True)
    print("\nBorrador guardado correctamente (SIN publicar aún):")
    print(f"  DOI reservado: {doi_res}")
    print(f"  Revisa y pulsa Publish aquí: https://zenodo.org/uploads/{dep_id}")


if __name__ == "__main__":
    main()
