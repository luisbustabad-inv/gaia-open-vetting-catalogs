"""Upload Color #3 v1.1 Zenodo release ZIP as a draft using env-only ``ZENODO_TOKEN``."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import time
from typing import Any

import requests

C3_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C3_DIR / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr3_200pc_eb_ztf_vetting_v1.1.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.1.json"
API_BASE = "https://zenodo.org/api/deposit/depositions"


def _req(method: str, url: str, headers: dict[str, str], *, timeout: int = 240, max_attempts: int = 6, **kwargs: Any) -> requests.Response:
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
                time.sleep(min(60, 2 ** (attempt + 1)))
    raise RuntimeError(f"Zenodo request failed after {max_attempts} attempts: {last_exc}") from last_exc


def _find_existing_draft(rec_obj: dict[str, Any], headers: dict[str, str]) -> dict[str, Any] | None:
    """Return an existing unpublished draft for ``rec_obj``'s concept if present."""
    draft_url = str(rec_obj.get("links", {}).get("latest_draft", "") or "").strip()
    if draft_url:
        try:
            rd = requests.get(draft_url, headers=headers, timeout=60)
            if rd.status_code == 200 and rd.json().get("submitted") is False:
                return rd.json()
        except Exception:
            pass
    cid = str(rec_obj.get("conceptrecid", "") or "").strip()
    if cid:
        try:
            rl = requests.get(f"{API_BASE}?status=draft&size=50", headers=headers, timeout=60)
            if rl.status_code == 200 and isinstance(rl.json(), list):
                for item in rl.json():
                    if item.get("submitted") is False and str(item.get("conceptrecid", "")).strip() == cid:
                        return _req("GET", f"{API_BASE}/{item['id']}", headers=headers, timeout=120).json()
        except Exception:
            pass
    return None


def _resolve_new_version_draft(pub_id: int, headers: dict[str, str]) -> dict[str, Any]:
    """Create or safely resume a newversion draft for ``pub_id``."""
    rec = _req("GET", f"{API_BASE}/{pub_id}", headers=headers, timeout=120).json()
    if rec.get("submitted") is False:
        return rec
    existing = _find_existing_draft(rec, headers)
    if existing is not None:
        return existing
    last_exc: Exception | None = None
    for attempt in range(1, 5):
        try:
            rv = requests.post(f"{API_BASE}/{pub_id}/actions/newversion", headers=headers, timeout=240)
            if rv.status_code in (200, 201):
                body = rv.json()
                if body.get("submitted") is False:
                    return body
                du = str(body.get("links", {}).get("latest_draft", "") or "").strip()
                if du:
                    return _req("GET", du, headers=headers, timeout=120).json()
            raise RuntimeError(f"HTTP {rv.status_code}: {rv.text[:250]}")
        except Exception as exc:
            last_exc = exc
            time.sleep(4 * attempt)
            rec2 = _req("GET", f"{API_BASE}/{pub_id}", headers=headers, timeout=120).json()
            ex2 = _find_existing_draft(rec2, headers)
            if ex2 is not None:
                return ex2
    raise RuntimeError(f"Could not create/locate newversion draft for {pub_id}: {last_exc}") from last_exc


def main() -> None:
    parser = argparse.ArgumentParser(description="Upload Color #3 v1.1 package to Zenodo as a draft.")
    grp = parser.add_mutually_exclusive_group(required=True)
    grp.add_argument("--new-draft", action="store_true")
    grp.add_argument("--draft-id", type=int)
    grp.add_argument("--new-version", type=int)
    args = parser.parse_args()
    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        print("ERROR: Set ZENODO_TOKEN environment variable before running.", file=sys.stderr)
        sys.exit(1)
    zip_bytes = ZIP_PATH.read_bytes()
    local_md5 = hashlib.md5(zip_bytes).hexdigest()
    meta_obj = json.loads(META_PATH.read_text(encoding="utf-8"))
    headers = {"Authorization": f"Bearer {token}"}
    if args.new_draft:
        dep = _req("POST", API_BASE, headers=headers, json={}, timeout=120).json()
    elif args.new_version:
        dep = _resolve_new_version_draft(args.new_version, headers)
    else:
        dep = _req("GET", f"{API_BASE}/{args.draft_id}", headers=headers, timeout=120).json()
    dep_id = dep["id"]
    rm = _req("PUT", f"{API_BASE}/{dep_id}", headers=headers, json=meta_obj, timeout=120)
    rm.raise_for_status()
    doi = rm.json().get("metadata", {}).get("prereserve_doi", {}).get("doi", f"10.5281/zenodo.{dep_id}")
    dep_live = _req("GET", f"{API_BASE}/{dep_id}", headers=headers, timeout=120).json()
    for fobj in dep_live.get("files", []):
        if fobj.get("id"):
            _req("DELETE", f"{API_BASE}/{dep_id}/files/{fobj['id']}", headers=headers, timeout=120)
    ru = _req("PUT", f"{dep_live['links']['bucket']}/{ZIP_PATH.name}", headers=headers, data=zip_bytes, timeout=300)
    if ru.status_code not in (200, 201):
        raise RuntimeError(f"HTTP {ru.status_code}: {ru.text[:300]}")
    assert str(ru.json().get("checksum", "")).replace("md5:", "") == local_md5
    print(f"OK draft ID={dep_id} DOI={doi} md5={local_md5} https://zenodo.org/uploads/{dep_id}")


if __name__ == "__main__":
    main()
