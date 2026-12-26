"""Upload Color #15 Zenodo release ZIP as a draft using env-only ``ZENODO_TOKEN``.

Includes exponential backoff retries and idempotent ``--new-version`` draft detection so
that client-side read timeouts during ``/actions/newversion`` never leave duplicate or
broken drafts.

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

C15_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C15_DIR / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr3_200pc_wd_exoplanet_longp_v1.1.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.1.json"
API_BASE = "https://zenodo.org/api/deposit/depositions"


def _req(
    method: str,
    url: str,
    headers: dict[str, str],
    *,
    timeout: int = 240,
    max_attempts: int = 6,
    **kwargs: Any,
) -> requests.Response:
    """Execute HTTP request with exponential backoff on transient 429/5xx/timeouts."""
    last_exc: Exception | None = None
    for attempt in range(1, max_attempts + 1):
        try:
            r = requests.request(method, url, headers=headers, timeout=timeout, **kwargs)
            if r.status_code in (429, 500, 502, 503, 504):
                raise RuntimeError(f"HTTP {r.status_code}: {r.text[:300]}")
            return r
        except Exception as exc:
            last_exc = exc
            if attempt < max_attempts:
                wait_s = min(60, 2 ** (attempt + 1))
                print(f"Attempt {attempt}/{max_attempts} failed ({exc}); retrying in {wait_s}s...", flush=True)
                time.sleep(wait_s)
    raise RuntimeError(f"Zenodo request {method} {url} failed after {max_attempts} attempts: {last_exc}") from last_exc


def _find_existing_draft(rec_obj: dict[str, Any], headers: dict[str, str]) -> dict[str, Any] | None:
    """Check whether Zenodo already holds an unpublished draft for ``rec_obj``'s concept."""
    draft_url = str(rec_obj.get("links", {}).get("latest_draft", "") or "").strip()
    if draft_url:
        try:
            rd = requests.get(draft_url, headers=headers, timeout=60)
            if rd.status_code == 200:
                d_obj = rd.json()
                if d_obj.get("submitted") is False:
                    return d_obj
        except Exception:
            pass

    conceptrecid = str(rec_obj.get("conceptrecid", "") or "").strip()
    if conceptrecid:
        try:
            rl = requests.get(f"{API_BASE}?status=draft&size=50", headers=headers, timeout=60)
            if rl.status_code == 200:
                items = rl.json()
                if isinstance(items, list):
                    for item in items:
                        if item.get("submitted") is False and str(item.get("conceptrecid", "")).strip() == conceptrecid:
                            rd2 = _req("GET", f"{API_BASE}/{item['id']}", headers=headers, timeout=120)
                            if rd2.status_code == 200:
                                return rd2.json()
        except Exception:
            pass
    return None


def _resolve_new_version_draft(pub_id: str | int, headers: dict[str, str]) -> dict[str, Any]:
    """Create or safely resume an unpublished ``newversion`` draft for ``pub_id``."""
    r0 = _req("GET", f"{API_BASE}/{pub_id}", headers=headers, timeout=120)
    r0.raise_for_status()
    rec = r0.json()
    if rec.get("submitted") is False:
        return rec

    existing = _find_existing_draft(rec, headers)
    if existing is not None:
        print(f"  Borrador v1.1 previo detectado en Zenodo (ID={existing['id']}); reutilizándolo...", flush=True)
        return existing

    last_exc: Exception | None = None
    for attempt in range(1, 5):
        try:
            rv = requests.post(f"{API_BASE}/{pub_id}/actions/newversion", headers=headers, timeout=240)
            if rv.status_code in (200, 201):
                body = rv.json()
                if body.get("submitted") is False:
                    return body
                draft_url = str(body.get("links", {}).get("latest_draft", "") or "").strip()
                if draft_url:
                    rd = _req("GET", draft_url, headers=headers, timeout=120)
                    rd.raise_for_status()
                    return rd.json()
                raise RuntimeError(f"newversion returned HTTP {rv.status_code} without latest_draft link.")
            if rv.status_code in (400, 403, 429, 500, 502, 503, 504):
                raise RuntimeError(f"HTTP {rv.status_code}: {rv.text[:300]}")
            rv.raise_for_status()
        except Exception as exc:
            last_exc = exc
            wait_s = 4 * attempt
            print(f"  newversion attempt {attempt}/4 failed ({exc}); checking for created draft in {wait_s}s...", flush=True)
            time.sleep(wait_s)
            try:
                rec2 = _req("GET", f"{API_BASE}/{pub_id}", headers=headers, timeout=120).json()
                existing2 = _find_existing_draft(rec2, headers)
                if existing2 is not None:
                    print(f"  Borrador v1.1 detectado tras timeout (ID={existing2['id']}); reutilizándolo...", flush=True)
                    return existing2
            except Exception:
                pass
    raise RuntimeError(f"Could not create/locate newversion draft for {pub_id}: {last_exc}") from last_exc


def main() -> None:
    """Create/update a Zenodo draft (or new version of a published record) and upload the release ZIP."""
    parser = argparse.ArgumentParser(description="Upload Color #15 v1.1 package to Zenodo as a draft.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--new-draft", action="store_true", help="Create a brand-new Zenodo draft.")
    group.add_argument("--draft-id", type=int, help="Update an existing Zenodo draft ID.")
    group.add_argument("--new-version", type=int, help="Create/resume a new v1.1 draft version of a published record ID.")
    args = parser.parse_args()

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        print("ERROR: Set ZENODO_TOKEN environment variable before running.", file=sys.stderr)
        sys.exit(1)
    if not ZIP_PATH.exists():
        print(f"ERROR: Missing release archive {ZIP_PATH}", file=sys.stderr)
        sys.exit(1)

    zip_bytes = ZIP_PATH.read_bytes()
    local_md5 = hashlib.md5(zip_bytes).hexdigest()
    meta_bytes = META_PATH.read_bytes()
    meta_obj = json.loads(meta_bytes.decode("utf-8"))
    print(f"Archivo local verificado: {ZIP_PATH.name} ({len(zip_bytes) / (1024*1024):.2f} MB, md5={local_md5})", flush=True)
    print(f"Metadatos JSON válidos ({len(meta_bytes)} bytes) desde {META_PATH.name}.", flush=True)

    headers = {"Authorization": f"Bearer {token}"}
    if args.new_draft:
        print("Creando borrador nuevo en Zenodo...", flush=True)
        r = _req("POST", API_BASE, headers=headers, json={}, timeout=120)
        r.raise_for_status()
        dep = r.json()
    elif args.new_version:
        print(f"Creando/recuperando nueva versión (v1.1) a partir de la publicación {args.new_version}...", flush=True)
        dep = _resolve_new_version_draft(args.new_version, headers)
    else:
        print(f"Obteniendo borrador existente {args.draft_id}...", flush=True)
        r = _req("GET", f"{API_BASE}/{args.draft_id}", headers=headers, timeout=120)
        r.raise_for_status()
        dep = r.json()

    dep_id = dep["id"]
    print(f"Borrador activo: ID={dep_id}", flush=True)
    print("Actualizando metadatos del borrador...", flush=True)
    rm = _req("PUT", f"{API_BASE}/{dep_id}", headers=headers, json=meta_obj, timeout=120)
    rm.raise_for_status()
    doi = rm.json().get("metadata", {}).get("prereserve_doi", {}).get("doi", f"10.5281/zenodo.{dep_id}")
    print(f"Metadatos guardados OK (DOI reservado: {doi}).", flush=True)

    dep_live = _req("GET", f"{API_BASE}/{dep_id}", headers=headers, timeout=120).json()
    for fobj in dep_live.get("files", []):
        fid = fobj.get("id")
        fname = fobj.get("filename")
        if fid:
            print(f"  Limpiando archivo previo {fname} ({fid})...", flush=True)
            rd = _req("DELETE", f"{API_BASE}/{dep_id}/files/{fid}", headers=headers, timeout=120)
            if rd.status_code not in (200, 204, 404):
                rd.raise_for_status()

    bucket_url = dep_live["links"]["bucket"]
    print(f"Subiendo {ZIP_PATH.name} al bucket de Zenodo...", flush=True)
    ru = _req("PUT", f"{bucket_url}/{ZIP_PATH.name}", headers=headers, data=zip_bytes, timeout=300)
    if ru.status_code not in (200, 201):
        raise RuntimeError(f"HTTP {ru.status_code}: {ru.text[:300]}")
    remote_cs = str(ru.json().get("checksum", "")).replace("md5:", "")
    if remote_cs != local_md5:
        raise RuntimeError(f"Checksum mismatch! local={local_md5} != remote={remote_cs}")
    print(f"Subida verificada OK (md5={local_md5}).", flush=True)
    print("\nBorrador guardado correctamente (SIN publicar aún):")
    print(f"  DOI reservado: {doi}")
    print(f"  Revisa y pulsa Publish aquí: https://zenodo.org/uploads/{dep_id}")


if __name__ == "__main__":
    main()
