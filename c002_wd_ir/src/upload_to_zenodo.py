"""Upload the verified Color #2 Zenodo release ZIP to a clean draft via the official Zenodo Deposit API.

Reads the API token exclusively from the ZENODO_TOKEN environment variable (never stores or prints it).
Leaves the deposition in DRAFT state so the user can review and publish manually.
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

C2_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C2_DIR / "zenodo_release"
DEFAULT_ZIP = REL_DIR / "gaia_100pc_wd_ir_excess_v1.1.zip"
DEFAULT_META = REL_DIR / "zenodo_metadata_v1.1.json"
ZENODO_DEPOSITIONS_URL = "https://zenodo.org/api/deposit/depositions"


def md5_file(path: Path) -> str:
    """Compute exact lowercase hex MD5 checksum of a local file."""
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def load_and_validate_metadata(meta_path: Path) -> tuple[dict[str, Any], str]:
    """Load metadata JSON and verify required Zenodo fields and serializability."""
    if not meta_path.exists():
        raise SystemExit(f"ERROR: No se encuentra el archivo de metadatos en {meta_path}")
    payload = json.loads(meta_path.read_text(encoding="utf-8"))
    md = payload.get("metadata")
    if not isinstance(md, dict):
        raise ValueError(f"El archivo {meta_path} debe contener una clave objeto 'metadata'.")
    for req in ("title", "creators", "description"):
        if not md.get(req):
            raise ValueError(f"Falta el campo obligatorio metadata.{req} en {meta_path}.")
    json_str = json.dumps(payload, ensure_ascii=False)
    json.loads(json_str)
    return payload, json_str


def request_with_retries(
    method: str,
    url: str,
    headers: dict[str, str],
    max_retries: int = 6,
    timeout: int = 60,
    **kwargs,
) -> requests.Response:
    """Execute HTTP request with exponential backoff on transient 5xx/Timeout/ConnectionError."""
    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            resp = requests.request(method, url, headers=headers, timeout=timeout, **kwargs)
            if resp.status_code in (500, 502, 503, 504):
                raise RuntimeError(f"HTTP {resp.status_code}: {resp.text[:200]}")
            return resp
        except (requests.exceptions.Timeout, requests.exceptions.ConnectionError, RuntimeError) as exc:
            last_err = exc
            if attempt < max_retries:
                wait_s = min(4 * (2 ** (attempt - 1)), 60)
                print(f"Attempt {attempt}/{max_retries} failed ({type(exc).__name__}: {exc}); retrying in {wait_s}s...")
                time.sleep(wait_s)
    raise RuntimeError(f"Zenodo API request failed after {max_retries} attempts: {last_err}") from last_err


def _clean_draft_files(dep: dict[str, Any], dep_url: str, headers_auth: dict[str, str]) -> None:
    """Delete any previously uploaded files inside an existing Zenodo draft deposition."""
    for fobj in dep.get("files", []):
        fid = fobj.get("id")
        if fid:
            print(f"  Limpiando archivo previo {fobj.get('filename')} ({fid})...")
            d = request_with_retries("DELETE", f"{dep_url}/files/{fid}", headers=headers_auth)
            if d.status_code not in (200, 204):
                print(f"  Aviso borrando archivo {fid}: HTTP {d.status_code}")


def main() -> None:
    """Validate the Color #2 ZIP and metadata JSON and upload them to a Zenodo draft."""
    parser = argparse.ArgumentParser(description="Upload Color #2 release ZIP to a Zenodo draft via official API.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--new-draft", action="store_true", help="Create a fresh Zenodo draft (default).")
    group.add_argument("--draft-id", type=int, default=None, help="Reuse and clean an existing draft deposition ID.")
    group.add_argument(
        "--new-version-of",
        "--new-version",
        dest="new_version_of",
        type=int,
        default=None,
        help="Create or reuse a new version draft from a published Zenodo record ID.",
    )
    parser.add_argument("--dry-run", action="store_true", help="Validate local ZIP, MD5, and JSON metadata only.")
    parser.add_argument("--metadata-only", action="store_true", help="Update draft metadata only and skip ZIP upload.")
    parser.add_argument("--zip-path", type=Path, default=None, help="Optional custom path to the release ZIP.")
    parser.add_argument("--meta-path", type=Path, default=None, help="Optional custom path to metadata JSON.")
    args = parser.parse_args()

    zip_path = args.zip_path if args.zip_path is not None else DEFAULT_ZIP
    meta_path = args.meta_path if args.meta_path is not None else DEFAULT_META

    if not zip_path.exists():
        raise SystemExit(f"ERROR: No se encuentra el archivo ZIP en {zip_path}")

    local_md5 = md5_file(zip_path)
    size_mb = zip_path.stat().st_size / (1024.0 * 1024.0)
    metadata_payload, json_str = load_and_validate_metadata(meta_path)

    print(f"Archivo local verificado: {zip_path.name} ({size_mb:.2f} MB, md5={local_md5})")
    print(f"Metadatos JSON válidos ({len(json_str)} bytes) desde {meta_path.name}.")

    if args.dry_run:
        print("Dry-run completado con éxito. No se realizó ninguna conexión a Zenodo.")
        return

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        print(
            "\nFalta la variable de entorno ZENODO_TOKEN.\n"
            "Pasos en PowerShell:\n"
            "  1. Crea un Personal Access Token en Zenodo (Profile -> Applications -> Personal access tokens)\n"
            "     con permiso 'deposit:write'.\n"
            "  2. Ejecuta en tu terminal:\n"
            '     $env:ZENODO_TOKEN = "TU_TOKEN_TEMPORAL"\n'
            "     .venv\\Scripts\\python.exe c002_wd_ir\\src\\upload_to_zenodo.py --new-draft\n"
            "  3. Revoca el token en Zenodo cuando termines.",
            file=sys.stderr,
        )
        raise SystemExit(2)

    headers_json = {"Authorization": f"Bearer {token}", "Content-Type": "application/json"}
    headers_auth = {"Authorization": f"Bearer {token}"}

    if args.new_version_of is not None:
        nv_url = f"{ZENODO_DEPOSITIONS_URL}/{args.new_version_of}/actions/newversion"
        print(f"Creando borrador de nueva versión a partir del registro {args.new_version_of}...")
        r = request_with_retries("POST", nv_url, headers=headers_auth)
        r.raise_for_status()
        nv_data = r.json()
        latest_draft_url = nv_data.get("links", {}).get("latest_draft")
        if not latest_draft_url:
            raise RuntimeError(f"Zenodo no devolvió links.latest_draft en newversion: {nv_data.get('links')}")
        r_draft = request_with_retries("GET", latest_draft_url, headers=headers_auth)
        r_draft.raise_for_status()
        dep = r_draft.json()
        _clean_draft_files(dep, f"{ZENODO_DEPOSITIONS_URL}/{dep['id']}", headers_auth)
    elif args.draft_id is not None:
        dep_url = f"{ZENODO_DEPOSITIONS_URL}/{args.draft_id}"
        print(f"Obteniendo borrador existente {args.draft_id}...")
        r = request_with_retries("GET", dep_url, headers=headers_auth)
        r.raise_for_status()
        dep = r.json()
        _clean_draft_files(dep, dep_url, headers_auth)
    else:
        print("Creando borrador nuevo en Zenodo...")
        r = request_with_retries("POST", ZENODO_DEPOSITIONS_URL, headers=headers_json, json={})
        r.raise_for_status()
        dep = r.json()

    dep_id = dep["id"]
    bucket_url = dep["links"]["bucket"]
    print(f"Borrador activo: ID={dep_id}")

    print("Actualizando metadatos del borrador...")
    meta_resp = request_with_retries(
        "PUT",
        f"{ZENODO_DEPOSITIONS_URL}/{dep_id}",
        headers=headers_json,
        json=metadata_payload,
    )
    if meta_resp.status_code >= 400:
        print(f"Error de validación Zenodo (HTTP {meta_resp.status_code}): {meta_resp.text[:800]}", file=sys.stderr)
    meta_resp.raise_for_status()
    final_dep = meta_resp.json()
    reserved_doi = final_dep.get("metadata", {}).get("prereserve_doi", {}).get("doi", "pendiente")
    print(f"Metadatos guardados OK (DOI reservado: {reserved_doi}).")

    if args.metadata_only:
        print("\nMetadatos actualizados (--metadata-only; archivo ZIP omitido):")
        print(f"  DOI reservado: {reserved_doi}")
        print(f"  Sube {zip_path.name} manualmente o revisa aquí: https://zenodo.org/uploads/{dep_id}")
        return

    print(f"Subiendo {zip_path.name} al bucket de Zenodo...")
    zip_bytes = zip_path.read_bytes()
    put_resp = request_with_retries(
        "PUT",
        f"{bucket_url}/{zip_path.name}",
        headers=headers_auth,
        data=zip_bytes,
        timeout=180,
    )
    put_resp.raise_for_status()
    put_data = put_resp.json()
    remote_checksum = str(put_data.get("checksum", "")).replace("md5:", "").strip()
    if remote_checksum != local_md5:
        raise RuntimeError(
            f"Checksum mismatch! local={local_md5} != remote={remote_checksum}. "
            f"Reintenta limpiamente sobre el mismo borrador con: "
            f".venv\\Scripts\\python.exe c002_wd_ir\\src\\upload_to_zenodo.py --draft-id {dep_id}"
        )
    print(f"Subida verificada OK (md5={remote_checksum}).")

    print("\nBorrador guardado correctamente (SIN publicar aún):")
    print(f"  DOI reservado: {reserved_doi}")
    print(f"  Revisa y pulsa Publish aquí: https://zenodo.org/uploads/{dep_id}")


if __name__ == "__main__":
    main()
