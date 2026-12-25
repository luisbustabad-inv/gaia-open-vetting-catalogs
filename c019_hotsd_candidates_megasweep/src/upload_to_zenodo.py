"""Upload Color #19 Zenodo release ZIP safely (re-reads bytes in memory on retries).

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
from typing import Any

import requests

C19_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C19_DIR / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr3_hotsd_candidates_megasweep_v1.0.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.0.json"
ZENODO_API = "https://zenodo.org/api/deposit/depositions"


def _req(method: str, url: str, headers: dict[str, str], **kwargs: Any) -> requests.Response:
    """Execute HTTP request with exponential backoff for transient 5xx/connection drops."""
    last_exc: Exception | None = None
    for attempt in range(1, 7):
        try:
            resp = requests.request(method, url, headers=headers, timeout=300, **kwargs)
            if resp.status_code in (429, 500, 502, 503, 504):
                raise RuntimeError(f"HTTP {resp.status_code}: {resp.text[:250]}")
            return resp
        except Exception as exc:
            last_exc = exc
            if attempt < 6:
                wait_s = 4 * (2 ** (attempt - 1))
                print(f"Attempt {attempt}/6 failed ({exc}); retrying in {wait_s}s...", flush=True)
                time.sleep(wait_s)
    raise RuntimeError(f"Request failed after 6 attempts: {last_exc}")


def main() -> None:
    """Create or update a Zenodo draft (never publishes automatically)."""
    parser = argparse.ArgumentParser(description="Upload Color #19 release to Zenodo draft.")
    grp = parser.add_mutually_exclusive_group(required=True)
    grp.add_argument("--new-draft", action="store_true", help="Create a new Zenodo draft.")
    grp.add_argument("--draft-id", type=int, help="Update an existing Zenodo draft ID.")
    args = parser.parse_args()

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        sys.exit("ERROR: Set ZENODO_TOKEN environment variable first.")
    if not ZIP_PATH.exists():
        sys.exit(f"ERROR: Missing ZIP: {ZIP_PATH}")

    zip_bytes = ZIP_PATH.read_bytes()
    local_md5 = hashlib.md5(zip_bytes).hexdigest()
    print(f"Archivo local verificado: {ZIP_PATH.name} ({len(zip_bytes)/(1024*1024):.2f} MB, md5={local_md5})")

    meta_raw = META_PATH.read_bytes()
    meta_obj = json.loads(meta_raw.decode("utf-8"))
    print(f"Metadatos JSON válidos ({len(meta_raw)} bytes) desde {META_PATH.name}.")

    headers = {"Authorization": f"Bearer {token}"}
    if args.new_draft:
        print("Creando borrador nuevo en Zenodo...")
        r = _req("POST", ZENODO_API, headers={**headers, "Content-Type": "application/json"}, json={})
        r.raise_for_status()
        dep = r.json()
    else:
        print(f"Obteniendo borrador existente {args.draft_id}...")
        r = _req("GET", f"{ZENODO_API}/{args.draft_id}", headers=headers)
        r.raise_for_status()
        dep = r.json()

    dep_id = dep["id"]
    print(f"Borrador activo: ID={dep_id}")

    print("Actualizando metadatos del borrador...")
    r = _req("PUT", f"{ZENODO_API}/{dep_id}", headers={**headers, "Content-Type": "application/json"}, json=meta_obj)
    r.raise_for_status()
    dep = r.json()
    preres = dep.get("metadata", {}).get("prereserve_doi", {}).get("doi", f"10.5281/zenodo.{dep_id}")
    print(f"Metadatos guardados OK (DOI reservado: {preres}).")

    for fobj in dep.get("files", []):
        if fobj.get("filename") == ZIP_PATH.name:
            print(f"  Limpiando archivo previo {fobj['filename']} ({fobj['id']})...")
            _req("DELETE", f"{ZENODO_API}/{dep_id}/files/{fobj['id']}", headers=headers).raise_for_status()

    bucket_url = dep["links"]["bucket"]
    print(f"Subiendo {ZIP_PATH.name} al bucket de Zenodo...")
    r_up = _req("PUT", f"{bucket_url}/{ZIP_PATH.name}", headers=headers, data=zip_bytes)
    r_up.raise_for_status()
    remote_cs = r_up.json().get("checksum", "").replace("md5:", "")
    if remote_cs != local_md5:
        raise RuntimeError(f"MD5 mismatch! local={local_md5} remote={remote_cs}")
    print(f"Subida verificada OK (md5={remote_cs}).\n")
    print("Borrador guardado correctamente (SIN publicar aún):")
    print(f"  DOI reservado: {preres}")
    print(f"  Revisa y pulsa Publish aquí: https://zenodo.org/uploads/{dep_id}")


if __name__ == "__main__":
    main()
