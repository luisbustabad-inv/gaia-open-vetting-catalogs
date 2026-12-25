# Contributing

Thank you for your interest in **Gaia DR3 Open-Data Multi-Survey Vetting Catalogs**. Contributions, spectroscopic updates, bug reports, and catalog proposals are welcome in **English or Spanish**.

## Ways to Contribute

1. **Propose a new catalog / Color:** Open an Issue using the **Propose a Catalog / Color** template (`.github/ISSUE_TEMPLATE/catalog_request.md`, label `catalog-request`).
2. **Report spectroscopy or classification feedback:** Open an Issue using the **Object Feedback / Spectroscopy Update** template (`.github/ISSUE_TEMPLATE/object_feedback.md`, label `object-feedback`).
3. **Code, documentation, or test improvements:** Open a Pull Request targeting `main`.

## Local Setup & Offline Unit Tests

All **348 mathematical and classification unit tests** across Colors #1–#19 run completely offline:

```bash
python -m venv .venv
# Linux/macOS: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1

pip install -e ".[test]"
pytest -q
```

To re-run data-fetching or figure-generation pipelines, install the optional pipeline dependencies:

```bash
pip install -e ".[dev]"
```

*(A pinned Windows environment snapshot is also kept in [`requirements.txt`](requirements.txt) for archival reproducibility.)*

## Repository Rules

- **No raw caches, archives, or secrets:** Never commit `data/raw/`, `.zip` release bundles, `.env` files, or API tokens. Each `upload_to_zenodo.py` script reads `ZENODO_TOKEN` solely from the environment.
- **Freeze Zenodo-published catalogs:** Do not silently alter already published catalogs (`c001`–`c016`) that are archived under Zenodo DOIs. Any scientific correction should be versioned clearly (with updated tests, checksums, and release notes).
- **Avoid recurring cross-survey traps:** Review [`SURVEY_TRAPS_GUIDE.md`](SURVEY_TRAPS_GUIDE.md) before modifying ingestion or vetting code. In particular:
  - Always parse 19-digit Gaia DR3 `source_id` values as integers (`int64` / Python `int`), never via `float64` or numeric `iterrows()` (Trap #11).
  - Always pass `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]` when reading AAVSO VSX CSV files so Fast Classical Novae (`Type = "NA"`) are not turned into `NaN` (Trap #13).
- **Keep tests green:** Every change to `src/` logic should pass `pytest -q` (verified automatically by GitHub Actions).

## Licensing

By contributing to this repository, you agree that:

- **Source code** (`src/`, `tests/`, scripts) is licensed under the **MIT License** ([`LICENSE`](LICENSE)).
- **Catalogs, tables, reports, and figures** are licensed under **CC BY 4.0** ([`LICENSE-DATA`](LICENSE-DATA)).

---

## Resumen en Español

Puedes colaborar en **español o inglés**:

- **Proponer un catálogo nuevo:** abre un Issue con la plantilla *Propose a Catalog / Color* (etiqueta `catalog-request`).
- **Enviar espectroscopia o correcciones sobre un objeto:** usa la plantilla *Object Feedback / Spectroscopy Update* (etiqueta `object-feedback`).
- **Tests offline:** instala `pip install -e ".[test]"` y ejecuta `pytest -q` antes de abrir un Pull Request.
- **Reglas clave:** no subas `data/raw/`, archivos `.zip`, `.env` ni tokens; no modifiques sin versionar catálogos ya publicados en Zenodo (`c001`–`c016`); y respeta las trampas documentadas en [`SURVEY_TRAPS_GUIDE.md`](SURVEY_TRAPS_GUIDE.md) (p. ej. `source_id` como `int64` y `keep_default_na=False` en tablas VSX).
- **Licencia dual:** código bajo **MIT** ([`LICENSE`](LICENSE)) y datos, tablas, informes y figuras bajo **CC BY 4.0** ([`LICENSE-DATA`](LICENSE-DATA)).
