"""Upload Color #15 Zenodo release ZIP as a draft using env-only ``ZENODO_TOKEN``.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
from pathlib import Path

import requests

C15_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C15_DIR / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr3_200pc_wd_exoplanet_longp_v1.1.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.1.json"
API_BASE = "https://zenodo.org/api/deposit/depositions"


def _md5_file(path: Path) -> str:
    """Compute MD5 hex digest of a local file for Zenodo checksum verification."""
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    """Create/update a Zenodo draft (or new version of a published record) and upload the release ZIP."""
    parser = argparse.ArgumentParser(description="Upload Color #15 v1.1 package to Zenodo as a draft.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--new-draft", action="store_true", help="Create a brand-new Zenodo draft.")
    group.add_argument("--draft-id", type=int, help="Update an existing Zenodo draft ID.")
    group.add_argument("--new-version", type=int, help="Create a new v1.1 draft version of a published record ID.")
    args = parser.parse_args()

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        raise SystemExit("ERROR: Set ZENODO_TOKEN environment variable before running.")
    if not ZIP_PATH.exists():
        raise SystemExit(f"ERROR: Missing release archive {ZIP_PATH}")

    local_md5 = _md5_file(ZIP_PATH)
    meta_bytes = META_PATH.read_bytes()
    meta_obj = json.loads(meta_bytes.decode("utf-8"))
    print(f"Archivo local verificado: {ZIP_PATH.name} ({ZIP_PATH.stat().st_size / (1024*1024):.2f} MB, md5={local_md5})")
    print(f"Metadatos JSON válidos ({len(meta_bytes)} bytes) desde {META_PATH.name}.")

    headers = {"Authorization": f"Bearer {token}"}
    if args.new_draft:
        print("Creando borrador nuevo en Zenodo...")
        r = requests.post(API_BASE, json={}, headers=headers, timeout=60)
        r.raise_for_status()
        dep = r.json()
    elif args.new_version:
        print(f"Creando nueva versión (v1.1) a partir de la publicación {args.new_version}...")
        rv = requests.post(f"{API_BASE}/{args.new_version}/actions/newversion", headers=headers, timeout=60)
        rv.raise_for_status()
        draft_url = rv.json()["links"]["latest_draft"]
        r = requests.get(draft_url, headers=headers, timeout=60)
        r.raise_for_status()
        dep = r.json()
    else:
        print(f"Obteniendo borrador existente {args.draft_id}...")
        r = requests.get(f"{API_BASE}/{args.draft_id}", headers=headers, timeout=60)
        r.raise_for_status()
        dep = r.json()

    dep_id = dep["id"]
    print(f"Borrador activo: ID={dep_id}")
    print("Actualizando metadatos del borrador...")
    rm = requests.put(f"{API_BASE}/{dep_id}", json=meta_obj, headers=headers, timeout=60)
    rm.raise_for_status()
    doi = rm.json().get("metadata", {}).get("prereserve_doi", {}).get("doi", "")
    print(f"Metadatos guardados OK (DOI reservado: {doi}).")

    for fobj in dep.get("files", []):
        print(f"  Limpiando archivo previo {fobj['filename']} ({fobj['id']})...")
        requests.delete(f"{API_BASE}/{dep_id}/files/{fobj['id']}", headers=headers, timeout=60).raise_for_status()

    bucket_url = rm.json()["links"]["bucket"]
    print(f"Subiendo {ZIP_PATH.name} al bucket de Zenodo...")
    last_err: Exception | None = None
    for attempt in range(1, 7):
        try:
            with ZIP_PATH.open("rb") as fh:
                ru = requests.put(f"{bucket_url}/{ZIP_PATH.name}", data=fh, headers=headers, timeout=300)
            if ru.status_code not in (200, 201):
                raise RuntimeError(f"HTTP {ru.status_code}: {ru.text[:300]}")
            remote_cs = str(ru.json().get("checksum", "")).replace("md5:", "")
            if remote_cs != local_md5:
                raise RuntimeError(f"Checksum mismatch! local={local_md5} != remote={remote_cs}")
            print(f"Subida verificada OK (md5={local_md5}).")
            print("\nBorrador guardado correctamente (SIN publicar aún):")
            print(f"  DOI reservado: {doi}")
            print(f"  Revisa y pulsa Publish aquí: https://zenodo.org/uploads/{dep_id}")
            return
        except Exception as exc:
            last_err = exc
            wait = min(32, 2 ** (attempt + 1))
            print(f"Attempt {attempt}/6 failed ({exc}); retrying in {wait}s...")
            time.sleep(wait)
    raise RuntimeError(f"Upload failed after 6 attempts: {last_err}") from last_err


if __name__ == "__main__":
    main()
