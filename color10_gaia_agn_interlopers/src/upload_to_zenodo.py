"""Upload Color #10 Zenodo v1.0 release archive using a temporary ZENODO_TOKEN.

Never stores credentials on disk. Reads ``ZENODO_TOKEN`` from the environment only.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import time

import requests

C10_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C10_DIR / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr3_agn_galactic_interlopers_v1.0.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.0.json"
API_BASE = "https://zenodo.org/api/deposit/depositions"


def md5_file(path: Path) -> str:
    """Compute the streaming MD5 hex digest of a local file."""
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _request_with_retry(method: str, url: str, retries: int = 6, **kwargs: object) -> requests.Response:
    """Execute an HTTP request with exponential backoff for transient Zenodo errors."""
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            resp = requests.request(method, url, timeout=120, **kwargs)
            if resp.status_code >= 500 or resp.status_code == 429:
                raise RuntimeError(f"HTTP {resp.status_code}: {resp.text[:200]}")
            return resp
        except Exception as exc:
            last_err = exc
            if attempt == retries:
                break
            wait = 2 ** (attempt + 1)
            print(f"Attempt {attempt}/{retries} failed ({type(exc).__name__}: {exc}); retrying in {wait}s...")
            time.sleep(wait)
    raise RuntimeError(f"Zenodo request failed after {retries} attempts: {last_err}") from last_err


def main() -> None:
    """Create or update a Zenodo draft deposit for Color #10 without publishing."""
    parser = argparse.ArgumentParser(description="Upload Color #10 v1.0 release ZIP to Zenodo.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--new-draft", action="store_true", help="Create a new Zenodo draft.")
    group.add_argument("--draft-id", type=int, help="Update an existing Zenodo draft ID.")
    args = parser.parse_args()

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        raise RuntimeError("Missing ZENODO_TOKEN environment variable.")
    if not ZIP_PATH.exists():
        raise FileNotFoundError(f"Missing release ZIP: {ZIP_PATH.name}")

    local_md5 = md5_file(ZIP_PATH)
    size_mb = ZIP_PATH.stat().st_size / (1024 * 1024)
    meta_bytes = META_PATH.read_bytes()
    meta_obj = json.loads(meta_bytes.decode("utf-8"))
    print(f"Archivo local verificado: {ZIP_PATH.name} ({size_mb:.2f} MB, md5={local_md5})")
    print(f"Metadatos JSON válidos ({len(meta_bytes)} bytes) desde {META_PATH.name}.")

    headers = {"Authorization": f"Bearer {token}"}
    if args.new_draft:
        print("Creando borrador nuevo en Zenodo...")
        r = _request_with_retry("POST", API_BASE, headers=headers, json={})
        r.raise_for_status()
        dep = r.json()
        draft_id = int(dep["id"])
    else:
        draft_id = args.draft_id
        print(f"Obteniendo borrador existente {draft_id}...")
        r = _request_with_retry("GET", f"{API_BASE}/{draft_id}", headers=headers)
        r.raise_for_status()
        dep = r.json()

    print(f"Borrador activo: ID={draft_id}")
    print("Actualizando metadatos del borrador...")
    rm = _request_with_retry("PUT", f"{API_BASE}/{draft_id}", headers=headers, json=meta_obj)
    rm.raise_for_status()
    doi_res = rm.json().get("metadata", {}).get("prereserve_doi", {}).get("doi", f"10.5281/zenodo.{draft_id}")
    print(f"Metadatos guardados OK (DOI reservado: {doi_res}).")

    bucket_url = dep["links"]["bucket"]
    for existing in dep.get("files", []):
        if existing.get("filename") == ZIP_PATH.name:
            fid = existing["id"]
            print(f"  Limpiando archivo previo {ZIP_PATH.name} ({fid})...")
            _request_with_retry("DELETE", f"{API_BASE}/{draft_id}/files/{fid}", headers=headers)

    print(f"Subiendo {ZIP_PATH.name} al bucket de Zenodo...")
    with ZIP_PATH.open("rb") as fh:
        data = fh.read()
    ru = _request_with_retry("PUT", f"{bucket_url}/{ZIP_PATH.name}", headers=headers, data=data)
    ru.raise_for_status()
    remote_checksum = ru.json().get("checksum", "").replace("md5:", "")
    if remote_checksum != local_md5:
        raise RuntimeError(f"Checksum mismatch! local={local_md5} != remote={remote_checksum}")
    print(f"Subida verificada OK (md5={local_md5}).")
    print("\nBorrador guardado correctamente (SIN publicar aún):")
    print(f"  DOI reservado: {doi_res}")
    print(f"  Revisa y pulsa Publish aquí: https://zenodo.org/uploads/{draft_id}")


if __name__ == "__main__":
    main()
