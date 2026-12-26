"""Upload the verified Color #8 Zenodo release ZIP to a clean draft via the official Zenodo Deposit API.

Usage examples (PowerShell):
  $env:ZENODO_TOKEN = "YOUR_TEMP_TOKEN"
  .venv\\Scripts\\python.exe c008_100pc_wd_eclipse_sweep\\src\\upload_to_zenodo.py --new-draft

Reads the API token exclusively from the ZENODO_TOKEN environment variable (never stores or prints it).
Saves metadata FIRST so a transient file-bucket error never leaves a 'No title' draft.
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

C8_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C8_DIR / "zenodo_release"
DEFAULT_ZIP = REL_DIR / "gaia_dr3_100pc_wd_eclipse_sweep_v1.1.zip"
DEFAULT_META = REL_DIR / "zenodo_metadata_v1.1.json"
ZENODO_DEPOSITIONS_URL = "https://zenodo.org/api/deposit/depositions"


def md5_file(path: Path) -> str:
    """Compute the MD5 hex digest of a local file to compare against Zenodo's uploaded checksum."""
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def load_and_validate_metadata(meta_path: Path) -> tuple[dict[str, Any], str]:
    """Read and validate required Zenodo metadata fields (`title`, `creators`, `description`)."""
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
    """Send an HTTP request to Zenodo with exponential backoff on timeouts, resets, and HTTP 5xx."""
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
    """Delete any previously attached files on an existing draft before uploading a fresh ZIP."""
    for fobj in dep.get("files", []):
        fid = fobj.get("id")
        if fid:
            print(f"  Limpiando archivo previo {fobj.get('filename')} ({fid})...")
            d = request_with_retries("DELETE", f"{dep_url}/files/{fid}", headers=headers_auth)
            if d.status_code not in (200, 204):
                raise RuntimeError(f"No se pudo borrar archivo previo ({d.status_code}): {d.text}")


def main() -> None:
    """CLI entry point: validate local package, save metadata first, upload ZIP, and verify MD5."""
    parser = argparse.ArgumentParser(
        description="Sube gaia_dr3_100pc_wd_eclipse_sweep_v1.0.zip y sus metadatos a un borrador de Zenodo."
    )
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--new-draft", action="store_true", help="Crea un borrador nuevo.")
    group.add_argument("--draft-id", type=int, help="Actualiza un borrador existente (sin publicar).")
    group.add_argument("--new-version", type=int, help="Crea o reutiliza una nueva versión (v1.1) a partir de un ID publicado.")
    parser.add_argument("--metadata-only", action="store_true", help="Actualiza solo los metadatos.")
    parser.add_argument("--zip", type=Path, default=DEFAULT_ZIP, help="Ruta al archivo ZIP a subir.")
    parser.add_argument("--metadata", type=Path, default=DEFAULT_META, help="Ruta al JSON de metadatos.")
    args = parser.parse_args()

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        print(
            "ERROR: Falta la variable de entorno ZENODO_TOKEN.\n"
            "En PowerShell:\n"
            '  $env:ZENODO_TOKEN = "tu_token_aqui"\n'
            "  .venv\\Scripts\\python.exe c008_100pc_wd_eclipse_sweep\\src\\upload_to_zenodo.py --new-draft",
            file=sys.stderr,
        )
        raise SystemExit(1)

    zip_path: Path = args.zip
    if not args.metadata_only:
        if not zip_path.exists():
            raise SystemExit(f"ERROR: No se encuentra el ZIP en {zip_path}")
        local_md5 = md5_file(zip_path)
        size_mb = zip_path.stat().st_size / (1024 * 1024)
        print(f"Archivo local verificado: {zip_path.name} ({size_mb:.2f} MB, md5={local_md5})")
    else:
        local_md5 = ""

    meta_payload, meta_json_str = load_and_validate_metadata(args.metadata)
    print(f"Metadatos JSON válidos ({len(meta_json_str.encode('utf-8'))} bytes) desde {args.metadata.name}.")

    headers_auth = {"Authorization": f"Bearer {token}"}
    headers_json = {**headers_auth, "Content-Type": "application/json"}

    if args.new_draft:
        print("Creando borrador nuevo en Zenodo...")
        r = request_with_retries("POST", ZENODO_DEPOSITIONS_URL, headers=headers_json, data="{}")
        if r.status_code not in (200, 201):
            raise RuntimeError(f"Error creando borrador ({r.status_code}): {r.text}")
        dep = r.json()
    elif args.new_version is not None:
        print(f"Creando/recuperando nueva versión (v1.1) a partir de la publicación {args.new_version}...")
        rv = request_with_retries("POST", f"{ZENODO_DEPOSITIONS_URL}/{args.new_version}/actions/newversion", headers=headers_auth)
        if rv.status_code in (200, 201):
            latest_draft = rv.json().get("links", {}).get("latest_draft")
            if not latest_draft:
                raise RuntimeError("Zenodo no devolvió links.latest_draft tras newversion.")
            rg = request_with_retries("GET", latest_draft, headers=headers_auth)
            if rg.status_code != 200:
                raise RuntimeError(f"Error leyendo borrador v1.1 ({rg.status_code}): {rg.text}")
            dep = rg.json()
        else:
            rg0 = request_with_retries("GET", f"{ZENODO_DEPOSITIONS_URL}/{args.new_version}", headers=headers_auth)
            if rg0.status_code != 200:
                raise RuntimeError(f"Error creando nueva versión ({rv.status_code}): {rv.text}")
            latest_draft = rg0.json().get("links", {}).get("latest_draft")
            if not latest_draft:
                raise RuntimeError(f"Error creando nueva versión ({rv.status_code}): {rv.text}")
            rg = request_with_retries("GET", latest_draft, headers=headers_auth)
            if rg.status_code != 200:
                raise RuntimeError(f"Error reutilizando borrador v1.1 ({rg.status_code}): {rg.text}")
            dep = rg.json()
            print(f"  Borrador v1.1 previo detectado en Zenodo (ID={dep['id']}); reutilizándolo...")
    else:
        dep_url = f"{ZENODO_DEPOSITIONS_URL}/{args.draft_id}"
        print(f"Obteniendo borrador existente {args.draft_id}...")
        r = request_with_retries("GET", dep_url, headers=headers_auth)
        if r.status_code != 200:
            raise RuntimeError(f"Error leyendo borrador {args.draft_id} ({r.status_code}): {r.text}")
        dep = r.json()
        if dep.get("submitted"):
            raise SystemExit(
                f"ERROR: El depósito {args.draft_id} ya está PUBLICADO y no se puede sobrescribir."
            )

    dep_id = dep["id"]
    dep_url = f"{ZENODO_DEPOSITIONS_URL}/{dep_id}"
    print(f"Borrador activo: ID={dep_id}")

    print("Actualizando metadatos del borrador...")
    r_meta = request_with_retries(
        "PUT",
        dep_url,
        headers=headers_json,
        data=json.dumps(meta_payload, ensure_ascii=False).encode("utf-8"),
    )
    if r_meta.status_code != 200:
        raise RuntimeError(f"Error actualizando metadatos ({r_meta.status_code}): {r_meta.text}")
    dep = r_meta.json()
    prereserved_doi = dep.get("metadata", {}).get("prereserve_doi", {}).get("doi", "N/A")
    print(f"Metadatos guardados OK (DOI reservado: {prereserved_doi}).")

    if not args.metadata_only:
        _clean_draft_files(dep, dep_url, headers_auth)
        bucket_url = dep["links"]["bucket"]
        upload_url = f"{bucket_url}/{zip_path.name}"
        print(f"Subiendo {zip_path.name} al bucket de Zenodo...")

        def _put_file() -> requests.Response:
            """Stream-upload the ZIP to Zenodo's bucket with exponential backoff retries."""
            last_exc: Exception | None = None
            for attempt in range(1, 7):
                try:
                    with open(zip_path, "rb") as fh:
                        resp = requests.put(upload_url, headers=headers_auth, data=fh, timeout=180)
                    if resp.status_code in (500, 502, 503, 504):
                        raise RuntimeError(f"HTTP {resp.status_code}: {resp.text[:200]}")
                    return resp
                except (requests.exceptions.Timeout, requests.exceptions.ConnectionError, RuntimeError) as exc:
                    last_exc = exc
                    if attempt < 6:
                        wait_s = min(4 * (2 ** (attempt - 1)), 60)
                        print(f"Attempt {attempt}/6 failed ({type(exc).__name__}: {exc}); retrying in {wait_s}s...")
                        time.sleep(wait_s)
            raise RuntimeError(f"File upload failed after 6 attempts: {last_exc}") from last_exc

        r_up = _put_file()
        if r_up.status_code not in (200, 201):
            raise RuntimeError(f"Error subiendo archivo ({r_up.status_code}): {r_up.text}")
        up_json = r_up.json()
        remote_checksum = up_json.get("checksum", "").removeprefix("md5:")
        if remote_checksum != local_md5:
            raise RuntimeError(f"Checksum mismatch! local={local_md5} != remote={remote_checksum}")
        print(f"Subida verificada OK (md5={remote_checksum}).")

    print("\nBorrador guardado correctamente (SIN publicar aún):")
    print(f"  DOI reservado: {prereserved_doi}")
    print(f"  Revisa y pulsa Publish aquí: https://zenodo.org/uploads/{dep_id}")


if __name__ == "__main__":
    main()
