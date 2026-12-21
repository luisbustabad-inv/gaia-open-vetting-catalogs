"""Upload the verified Zenodo release ZIP to a clean draft via the official Zenodo Deposit API.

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

import requests

PROJECT_ROOT = Path(__file__).resolve().parents[1]
REL_DIR = PROJECT_ROOT / "zenodo_release"
DEFAULT_ZIPS = [
    REL_DIR / "gaia_hr_valley_eclipsers_v1.1.zip",
]
ZENODO_DEPOSITIONS_URL = "https://zenodo.org/api/deposit/depositions"

METADATA_PAYLOAD = {
    "metadata": {
        "title": (
            "Clean Census of the Gaia DR3 H-R Diagram Valley and Six Confirmed "
            "Deep-Valley Eclipsing Binaries from ZTF"
        ),
        "version": "1.1",
        "upload_type": "dataset",
        "publication_date": "2026-12-17",
        "creators": [{"name": "Bustabad Alonso, Luis"}],
        "description": (
            "<p><strong>Español (v1.1):</strong> Catálogo reproducible con datos abiertos que aísla "
            "<strong>312 estrellas</strong> fotométrica y astrométricamente limpias dentro del valle empírico "
            "entre la secuencia principal y la secuencia de enanas blancas en Gaia DR3 "
            "(<i>d</i> &le; 250 pc, paralaje/error &ge; 15, dec &gt; &minus;28&deg;, |<i>b</i>| &gt; 20&deg;, "
            "<i>G</i><sub>BP</sub> &minus; <i>G</i><sub>RP</sub> &isin; [0.225, 1.575]). Analizando curvas de luz "
            "de archivo ZTF DR (<code>catflags == 0</code>, sin recortar caídas débiles) en 157 objetivos con "
            "&ge; 30 épocas mediante Lomb-Scargle, Box Least Squares e intervalos de consistencia sin línea base "
            "en BJD<sub>TDB</sub> (punto medio de exposición), confirmamos <strong>6 binarias eclipsantes separadas</strong> "
            "del valle profundo ausentes de AAVSO VSX (compatibles con pares enana blanca + enana roja con "
            "&Delta;<i>g</i> &gt; &Delta;<i>r</i> cuando ambas bandas muestrean la totalidad; en dos sistemas débiles "
            "<code>zg</code> cae bajo el límite de detección durante la totalidad). Ninguna figura en AAVSO VSX, "
            "Gaia DR3 <code>vari_eclipsing_binary</code>, Chen et al. (2020) ZTF, ASAS-SN, ATLAS, Keller et al. (2022), "
            "Brown et al. (2023) ni Kosakowski et al. (2022); tres (<code>Gaia DR3 2370288276231298432</code>, "
            "<code>3575967986576126976</code>, <code>3752663151587305728</code>) carecen de entrada en SIMBAD, mientras "
            "que las 6 coinciden con detecciones del catálogo ZTF de van Roestel (2026, "
            "<code>10.5281/zenodo.15007293</code>) y <code>2564954125578601472</code> corresponde a la binaria "
            "de fondo de K2 <code>EPIC 220448185</code>.</p>"
            "<p><strong>English (v1.1 errata &amp; upgrade over v1):</strong> Reproducible open-data catalog and vetting "
            "package isolating <strong>312 stars</strong> inside the empirical Gaia DR3 H-R valley and confirming "
            "<strong>6 detached deep-valley eclipsing binaries</strong> in ZTF DR absent from AAVSO VSX. Release "
            "<code>v1.1</code> corrects a &minus;15 s start- vs. mid-exposure BJD<sub>TDB</sub> offset in <code>T0</code>, "
            "upgrades periods and uncertainties via 0-baseline consistency intervals (0 baseline contaminants in all 6 "
            "discoveries and positive control SDSS J1548+4057), reports cadence-preserving 500-trial Monte Carlo FAPs, "
            "cleans in-eclipse chromatic depths and schema paths, and cites van Roestel (2026) and K2 "
            "<code>EPIC 220448185</code>.</p>"
        ),
        "access_right": "open",
        "license": "cc-by-4.0",
        "keywords": [
            "astronomy",
            "Gaia DR3",
            "ZTF",
            "eclipsing binaries",
            "white dwarfs",
            "post-common-envelope binaries",
            "H-R diagram",
            "open data",
        ],
        "prereserve_doi": True,
    }
}


def md5_file(path: Path) -> str:
    """Compute exact lowercase hex MD5 checksum of a local file."""
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def request_with_retries(
    method: str,
    url: str,
    headers: dict[str, str],
    max_retries: int = 6,
    timeout: int = 60,
    **kwargs,
) -> requests.Response:
    """Execute HTTP request with exponential backoff on 500/502/503/504 or ReadTimeout."""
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


def main() -> None:
    """Parse CLI arguments, validate the release package, and upload it to a Zenodo draft."""
    parser = argparse.ArgumentParser(description="Upload release ZIP to a Zenodo draft via official API.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--new-draft", action="store_true", help="Create a fresh Zenodo draft (default).")
    group.add_argument("--draft-id", type=int, default=None, help="Reuse and clean an existing draft deposition ID.")
    group.add_argument(
        "--new-version-of",
        type=int,
        default=None,
        help="Create a new version draft (e.g., v1.1) from a published Zenodo record ID (e.g., 25327087).",
    )
    parser.add_argument("--dry-run", action="store_true", help="Validate local ZIP, MD5, and JSON metadata only.")
    parser.add_argument("--zip-path", type=Path, default=None, help="Optional custom path to the release ZIP.")
    args = parser.parse_args()

    if args.zip_path is not None:
        zip_path = args.zip_path
    else:
        zip_path = next((p for p in DEFAULT_ZIPS if p.exists()), DEFAULT_ZIPS[0])

    if not zip_path.exists():
        raise SystemExit(f"ERROR: No se encuentra el archivo ZIP en {REL_DIR}")

    local_md5 = md5_file(zip_path)
    size_mb = zip_path.stat().st_size / (1024.0 * 1024.0)
    # Validate JSON serializability
    json_str = json.dumps(METADATA_PAYLOAD, ensure_ascii=False)
    json.loads(json_str)

    print(f"Archivo local verificado: {zip_path.name} ({size_mb:.2f} MB, md5={local_md5})")
    print(f"Metadatos JSON válidos ({len(json_str)} bytes).")

    if args.dry_run:
        print("Dry-run completado con éxito. No se realizó ninguna conexión a Zenodo.")
        return

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        print(
            "\nFalta la variable de entorno ZENODO_TOKEN.\n"
            "Pasos en PowerShell:\n"
            "  1. Crea un Personal Access Token en Zenodo (Profile -> Applications -> Personal access tokens)\n"
            "     con permiso 'deposit:write' (y 'deposit:actions' solo si luego publicas por API).\n"
            "  2. Ejecuta en tu terminal:\n"
            '     $env:ZENODO_TOKEN = "TU_TOKEN_TEMPORAL"\n'
            "     .venv\\Scripts\\python.exe src\\upload_to_zenodo.py --new-draft\n"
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
        dep_url = f"{ZENODO_DEPOSITIONS_URL}/{dep['id']}"
        for fobj in dep.get("files", []):
            fid = fobj.get("id")
            if fid:
                print(f"  Limpiando archivo heredado {fobj.get('filename')} ({fid})...")
                d = request_with_retries("DELETE", f"{dep_url}/files/{fid}", headers=headers_auth)
                if d.status_code not in (200, 204):
                    print(f"  Aviso borrando archivo {fid}: HTTP {d.status_code}")
    elif args.draft_id is not None:
        dep_url = f"{ZENODO_DEPOSITIONS_URL}/{args.draft_id}"
        print(f"Obteniendo borrador existente {args.draft_id}...")
        r = request_with_retries("GET", dep_url, headers=headers_auth)
        r.raise_for_status()
        dep = r.json()
        # Clean incomplete/stale files on existing draft
        for fobj in dep.get("files", []):
            fid = fobj.get("id")
            if fid:
                print(f"  Limpiando archivo previo {fobj.get('filename')} ({fid})...")
                d = request_with_retries("DELETE", f"{dep_url}/files/{fid}", headers=headers_auth)
                if d.status_code not in (200, 204):
                    print(f"  Aviso borrando archivo {fid}: HTTP {d.status_code}")
    else:
        print("Creando borrador nuevo en Zenodo...")
        r = request_with_retries("POST", ZENODO_DEPOSITIONS_URL, headers=headers_json, json={})
        r.raise_for_status()
        dep = r.json()

    dep_id = dep["id"]
    bucket_url = dep["links"]["bucket"]
    print(f"Borrador activo: ID={dep_id}")

    print(f"Subiendo {zip_path.name} al bucket de Zenodo...")
    zip_bytes = zip_path.read_bytes()
    put_resp = request_with_retries(
        "PUT",
        f"{bucket_url}/{zip_path.name}",
        headers=headers_auth,
        data=zip_bytes,
        timeout=120,
    )
    put_resp.raise_for_status()
    put_data = put_resp.json()
    remote_checksum = str(put_data.get("checksum", "")).replace("md5:", "").strip()
    if remote_checksum != local_md5:
        raise RuntimeError(f"Checksum mismatch! local={local_md5} != remote={remote_checksum}")
    print(f"Subida verificada OK (md5={remote_checksum}).")

    print("Actualizando metadatos del borrador...")
    meta_resp = request_with_retries(
        "PUT",
        f"{ZENODO_DEPOSITIONS_URL}/{dep_id}",
        headers=headers_json,
        json=METADATA_PAYLOAD,
    )
    meta_resp.raise_for_status()
    final_dep = meta_resp.json()
    reserved_doi = final_dep.get("metadata", {}).get("prereserve_doi", {}).get("doi", "pendiente")

    print("\nBorrador guardado correctamente (SIN publicar aún):")
    print(f"  DOI reservado: {reserved_doi}")
    print(f"  Revisa y pulsa Publish aquí: https://zenodo.org/uploads/{dep_id}")


if __name__ == "__main__":
    main()
