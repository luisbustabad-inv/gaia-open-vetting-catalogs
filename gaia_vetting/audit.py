"""Strictly read-only forensic self-auditor for vetting catalogs (``vetting-audit``).

Automates the exact checks performed by independent auditors across Colors #1–#22:
- 64-bit integer ID hygiene & ``float64`` divisibility-by-64 detection (Trap #11).
- Zero ``-1.0`` sentinel probabilities in ``*_prob`` columns.
- Zero ``< 0.05"`` neighbor self-matches (Trap #11).
- Unmasked IEEE-754 ``1-ULP`` (``0 < err < 1e-8``) uncertainties (Trap #22).
- Exact ``0.0`` Monte Carlo permutation p-values (recommends Phipson & Smyth).
- Strict RFC-8259 JSON validation (no ``NaN``/``Infinity`` tokens).
- Markdown hygiene (no ``| nan |`` cells, no escaping ``](../`` in release READMEs,
  valid relative file links, two on-disk README copies compared).
- Standalone Zenodo release ZIP CRC + 100% ``MANIFEST_SHA256.txt`` verification.
- Clean-clone ``git ls-files`` check for cross-catalog CSV string literals.
"""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
import zipfile
from collections.abc import Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Literal

import pandas as pd

from .ids_and_io import SAFE_NA_VALUES, validate_gaia_source_ids

_LINK_RE = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")
_CROSS_CAT_RE = re.compile(r"""["'](c0\d\d_[a-z0-9_]+/data/processed/[^"']+)["']""")
_PRIMARY_ID_COLS = ("source_id", "dr3_source_id")
_SECONDARY_ID_COLS = ("brightest_halo_sid", "matched_dr3_sid", "desi_targetid", "ls_id", "ref_id")
_SEP_COLS = ("nearest_nbr_arcsec", "halo_nb_sep_arcsec", "nearest_gaia_sep_arcsec")
_META_REQUIRED_KEYS = ("title", "version", "description", "creators", "license")


@dataclass(frozen=True)
class AuditFinding:
    """Single finding emitted by the read-only forensic self-auditor."""

    severity: Literal["ERROR", "WARN"]
    code: str
    target: str
    message: str


@dataclass
class CatalogAuditReport:
    """Aggregated read-only audit report for one catalog directory."""

    catalog_id: str
    directory: str
    errors: list[AuditFinding] = field(default_factory=list)
    warnings: list[AuditFinding] = field(default_factory=list)
    stats: dict[str, Any] = field(default_factory=dict)

    @property
    def passed(self) -> bool:
        return len(self.errors) == 0

    def to_dict(self) -> dict[str, Any]:
        return {
            "catalog_id": self.catalog_id,
            "directory": self.directory,
            "passed": self.passed,
            "error_count": len(self.errors),
            "warning_count": len(self.warnings),
            "errors": [asdict(f) for f in self.errors],
            "warnings": [asdict(f) for f in self.warnings],
            "stats": self.stats,
        }


def audit_csv_file(csv_path: Path) -> tuple[list[AuditFinding], list[AuditFinding], dict[str, Any]]:
    """Run read-only forensic hygiene checks on a single processed CSV file."""
    errors: list[AuditFinding] = []
    warnings: list[AuditFinding] = []
    p = Path(csv_path)
    label = p.name
    try:
        hdr = pd.read_csv(p, nrows=0, encoding="utf-8").columns.tolist()
    except Exception as exc:
        errors.append(AuditFinding("ERROR", "CSV_READ_ERROR", label, f"Failed to read CSV header: {exc}"))
        return errors, warnings, {"rows": 0, "cols": 0}

    id_cols_here = [
        c for c in hdr
        if c.lower() in _PRIMARY_ID_COLS or c.lower() in _SECONDARY_ID_COLS or c.lower().endswith("_sid")
    ]
    dtype_map = {c: str for c in id_cols_here}
    try:
        df = pd.read_csv(
            p,
            dtype=dtype_map,
            keep_default_na=False,
            na_values=SAFE_NA_VALUES,
            encoding="utf-8",
            low_memory=False,
        )
    except Exception as exc:
        errors.append(AuditFinding("ERROR", "CSV_READ_ERROR", label, f"Failed to read CSV: {exc}"))
        return errors, warnings, {"rows": 0, "cols": len(hdr)}

    for col in id_cols_here:
        cl = col.lower()
        vals = df[col].tolist()
        if cl in _SECONDARY_ID_COLS or cl.endswith("_sid"):
            non_empty = [str(v).strip() for v in vals if not (v is None or pd.isna(v)) and str(v).strip()]
            bad = [
                x for x in non_empty
                if ("e+" in x.lower() or "e-" in x.lower() or x.endswith(".0") or not x.lstrip("-").isdigit())
            ]
            if bad:
                errors.append(AuditFinding("ERROR", "SECONDARY_ID_CORRUPT", f"{label}:{col}", f"{len(bad)} corrupt secondary ID(s), e.g. {bad[:2]}"))
            elif non_empty:
                sec_res = validate_gaia_source_ids(non_empty, allow_duplicates=True)
                if sec_res["suspected_float64_rounding"]:
                    errors.append(
                        AuditFinding(
                            "ERROR",
                            "SECONDARY_ID_CORRUPT",
                            f"{label}:{col}",
                            "suspected IEEE-754 float64 rounding in secondary 19-digit IDs",
                        )
                    )
        else:
            res = validate_gaia_source_ids(vals, allow_duplicates=True)
            if res["bad_examples"] or res["suspected_float64_rounding"]:
                errors.append(
                    AuditFinding(
                        "ERROR",
                        "PRIMARY_ID_CORRUPT",
                        f"{label}:{col}",
                        f"bad={res['bad_examples']}, float64_suspected={res['suspected_float64_rounding']}",
                    )
                )

    for col in hdr:
        cl = col.lower()
        if cl.endswith("_prob"):
            s = pd.to_numeric(df[col], errors="coerce")
            n_m1 = int((s == -1.0).sum())
            if n_m1 > 0:
                errors.append(AuditFinding("ERROR", "PROB_MINUS1_SENTINEL", f"{label}:{col}", f"{n_m1} sentinel -1.0 value(s) found"))
        if cl in _SEP_COLS:
            s = pd.to_numeric(df[col], errors="coerce").dropna()
            if len(s) and (s < 0.05).any():
                errors.append(AuditFinding("ERROR", "SELF_MATCH_SEP", f"{label}:{col}", f"min sep={float(s.min()):.4f}\" < 0.05\""))
        if "perm_fap" in cl or "mc_fap_est" in cl:
            s = pd.to_numeric(df[col], errors="coerce").dropna()
            n_zero = int((s == 0.0).sum())
            if n_zero > 0:
                warnings.append(
                    AuditFinding(
                        "WARN",
                        "EXACT_ZERO_MC_PVALUE",
                        f"{label}:{col}",
                        f"{n_zero} exact 0.0 MC p-value(s); prefer Phipson & Smyth (k+1)/(N+1)",
                    )
                )
        if "error" in cl and not cl.endswith("_over_error"):
            s = pd.to_numeric(df[col], errors="coerce").dropna()
            n_ulp = int(((s > 0.0) & (s < 1e-8)).sum())
            if n_ulp > 0:
                warnings.append(
                    AuditFinding(
                        "WARN",
                        "SUSPECTED_1ULP_ERROR",
                        f"{label}:{col}",
                        f"{n_ulp} value(s) in (0, 1e-8) — possible IEEE-754 1-ULP pinned error",
                    )
                )

    return errors, warnings, {"rows": int(len(df)), "cols": int(len(hdr))}


def _check_strict_json(jp: Path) -> AuditFinding | None:
    try:
        json.loads(
            jp.read_text(encoding="utf-8"),
            parse_constant=lambda x: (_ for _ in ()).throw(ValueError(f"Non-RFC-8259 constant {x}")),
        )
        return None
    except Exception as exc:
        return AuditFinding("ERROR", "INVALID_JSON", jp.name, str(exc))


def _check_zip_manifest(zp: Path, man_p: Path, report: CatalogAuditReport, stats: dict[str, Any]) -> None:
    """Check all regular files against a flat SHA256SUMS manifest, preserving spaces."""
    def error(code: str, message: str) -> None:
        report.errors.append(AuditFinding("ERROR", code, zp.name, message))

    try:
        raw = man_p.read_bytes()
        manifest: dict[str, str] = {}
        for number, line in enumerate(raw.decode("utf-8-sig").splitlines(), start=1):
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            match = re.fullmatch(r"([0-9a-fA-F]{64}) [ *](.+)", line)
            if not match:
                error("MANIFEST_FORMAT", f"Invalid line {number}")
                continue
            digest, name = match.groups()
            if name in manifest:
                error("MANIFEST_DUPLICATE", name)
            manifest[name] = digest.lower()
        stats["manifest_entries"] = len(manifest)
        if not manifest:
            error("MANIFEST_EMPTY", "No valid hashes")
        with zipfile.ZipFile(zp) as zf:
            paths = [info.filename for info in zf.infolist() if not info.is_dir()]
            names = set(paths)
            if len(paths) != len(names):
                error("ZIP_DUPLICATE", "Multiple entries for the same path")
            corrupt = zf.testzip()
            if corrupt is not None:
                error("ZIP_CRC_ERROR", corrupt)
                return
            embedded = names & {man_p.name, "zenodo_release/" + man_p.name}
            if len(embedded) > 1:
                error("MANIFEST_DUPLICATE", "Multiple embedded manifests")
            for name in embedded:
                if zf.read(name).splitlines() != raw.splitlines():
                    error("MANIFEST_DISAGREES", "Embedded and external manifests differ")
            for name in sorted(names - set(manifest) - embedded):
                error("ZIP_UNLISTED_MEMBER", name)
            for name, expected in manifest.items():
                if name not in names:
                    error("ZIP_MISSING_MEMBER", name)
                    continue
                actual = hashlib.sha256()
                with zf.open(name) as member:
                    for part in iter(lambda: member.read(1024 * 1024), b""):
                        actual.update(part)
                if actual.hexdigest() != expected:
                    error("ZIP_SHA256_MISMATCH", name)
    except (OSError, UnicodeError, zipfile.BadZipFile, RuntimeError, EOFError, ValueError) as exc:
        error("ZIP_OPEN_ERROR", str(exc))


def audit_catalog_dir(
    cat_dir: Path,
    *,
    repo_root: Path | None = None,
    check_zip: bool = True,
    strict: bool = False,
) -> CatalogAuditReport:
    """Audit one catalog directory strictly read-only."""
    d = Path(cat_dir).resolve()
    cid = d.name.split("_", 1)[0]
    report = CatalogAuditReport(catalog_id=cid, directory=d.name)
    stats: dict[str, Any] = {"csv_files": 0, "json_files": 0, "md_files": 0, "zip_checked": False}

    if not d.is_dir():
        report.errors.append(AuditFinding("ERROR", "CATALOG_DIR_MISSING", d.name, "Not a directory"))
        report.stats = stats
        return report
    if (d / "catalogs_index.json").is_file():
        report.errors.append(AuditFinding("ERROR", "USE_ALL", d.name, "Use --all to audit a monorepo"))
        report.stats = stats
        return report

    # 1. Processed CSVs
    rows = 0
    proc_dir = d / "data" / "processed"
    if proc_dir.exists():
        for cp in sorted(proc_dir.glob("*.csv")):
            errs, warns, file_stats = audit_csv_file(cp)
            rows += file_stats["rows"]
            report.errors.extend(errs)
            report.warnings.extend(warns)
            stats["csv_files"] += 1

    if not rows:
        report.errors.append(AuditFinding("ERROR", "NO_CATALOG_ROWS", d.name, "No data rows in data/processed/*.csv"))

    # 2. Strict RFC-8259 JSONs
    rel_dir = d / "zenodo_release"
    rep_dir = d / "reports"
    man_p = rel_dir / "MANIFEST_SHA256.txt"
    manifest_members: set[str] = set()
    if man_p.is_file():
        try:
            for ln in man_p.read_bytes().decode("utf-8-sig").splitlines():
                m_man = re.fullmatch(r"([0-9a-fA-F]{64}) [ *](.+)", ln)
                if m_man:
                    manifest_members.add(m_man.group(2).strip().lstrip("./"))
        except (OSError, UnicodeError):
            pass

    json_files: list[Path] = []
    for folder in (proc_dir, rep_dir, rel_dir):
        if folder.exists():
            json_files.extend(sorted(folder.glob("*.json")))
    for jp in json_files:
        finding = _check_strict_json(jp)
        if finding is not None:
            report.errors.append(finding)
        stats["json_files"] += 1

    # 3. Markdown hygiene & link resolution
    md_files: list[Path] = sorted(d.glob("*.md"))
    if rep_dir.exists():
        md_files.extend(sorted(rep_dir.glob("*.md")))
    if rel_dir.exists():
        md_files.extend(sorted(rel_dir.glob("*.md")))
    for mp in md_files:
        txt = mp.read_text(encoding="utf-8", errors="replace")
        rel_name = mp.relative_to(d).as_posix()
        stats["md_files"] += 1
        if "| nan |" in txt.lower():
            report.errors.append(AuditFinding("ERROR", "MD_NAN_CELL", rel_name, "Contains '| nan |' table cell"))
        is_release_md = rel_name.startswith("zenodo_release/")
        if is_release_md and "](../" in txt:
            report.errors.append(AuditFinding("ERROR", "RELEASE_README_ESCAPES_ZIP", rel_name, "Contains '../' link escaping standalone ZIP"))
        base_dir = d if is_release_md else mp.parent
        for m in _LINK_RE.finditer(txt):
            tgt = m.group(1).strip().split("#")[0].split("?")[0]
            if not tgt or "://" in tgt or tgt.startswith("mailto:"):
                continue
            if (base_dir / tgt).resolve().exists():
                continue
            if is_release_md:
                if (mp.parent / tgt).resolve().exists():
                    continue
                tgt_path = Path(tgt)
                norm_tgt = tgt_path.as_posix().lstrip("./")
                if not tgt_path.is_absolute() and ".." not in tgt_path.parts and norm_tgt in manifest_members:
                    continue
            report.errors.append(AuditFinding("ERROR", "BROKEN_MD_LINK", rel_name, f"Target not found: {tgt}"))

    main_rm = d / "README.md"
    rel_rm = rel_dir / "README.md"
    if main_rm.exists() and rel_rm.exists() and main_rm.read_bytes() != rel_rm.read_bytes():
        report.warnings.append(AuditFinding("WARN", "README_RELEASE_DIFFERS", "README.md", "README.md and zenodo_release/README.md differ"))

    # 4. Zenodo metadata & ZIP/SHA-256 parity
    if rel_dir.exists():
        for mp in sorted(rel_dir.glob("zenodo_metadata*.json")):
            try:
                obj = json.loads(mp.read_text(encoding="utf-8"))
                meta = obj.get("metadata", obj)
                missing = [k for k in _META_REQUIRED_KEYS if not meta.get(k)]
                if missing:
                    report.errors.append(AuditFinding("ERROR", "ZENODO_META_MISSING_KEYS", mp.name, f"Missing keys: {missing}"))
            except Exception as exc:
                report.errors.append(AuditFinding("ERROR", "ZENODO_META_INVALID", mp.name, str(exc)))

        man_p = rel_dir / "MANIFEST_SHA256.txt"
        zips = sorted(rel_dir.glob("*.zip"))
        if check_zip and zips:
            if len(zips) != 1:
                report.errors.append(AuditFinding("ERROR", "ZIP_AMBIGUOUS", rel_dir.name, "Expected one ZIP per manifest"))
            elif not man_p.is_file():
                report.errors.append(AuditFinding("ERROR", "MANIFEST_MISSING", zips[0].name, man_p.name))
            else:
                zp = zips[0]
                stats["zip_checked"] = True
                stats["zip_name"] = zp.name
                _check_zip_manifest(zp, man_p, report, stats)

    # 5. Clean-clone cross-catalog reference check
    if repo_root is not None and (repo_root / ".git").exists() and (d / "src").exists():
        try:
            tracked = set(
                subprocess.check_output(
                    ["git", "ls-files"],
                    cwd=str(repo_root),
                    text=True,
                ).splitlines()
            )
            for py in sorted((d / "src").glob("*.py")):
                txt = py.read_text(encoding="utf-8", errors="replace")
                for m in _CROSS_CAT_RE.finditer(txt):
                    pat = m.group(1)
                    if "{" in pat:
                        continue
                    matches = [p.as_posix() for p in repo_root.glob(pat) if p.relative_to(repo_root).as_posix() in tracked]
                    if len(matches) == 0:
                        report.warnings.append(
                            AuditFinding(
                                "WARN",
                                "UNTRACKED_CROSS_CAT_REF",
                                f"src/{py.name}",
                                f"Pattern matches 0 git-tracked files on clean clone: {pat}",
                            )
                        )
        except Exception:
            pass

    if strict and report.warnings:
        promoted = len(report.warnings)
        for w in report.warnings:
            report.errors.append(AuditFinding("ERROR", f"STRICT_{w.code}", w.target, w.message))
        report.warnings = []
        stats["strict_promoted_warnings"] = promoted
    else:
        stats["strict_promoted_warnings"] = 0

    report.stats = stats
    return report


def audit_monorepo(
    repo_root: Path,
    *,
    exclude_ids: Sequence[str] = (),
    check_zip: bool = True,
    strict: bool = False,
) -> dict[str, Any]:
    """Audit ``catalogs_index.json`` and every non-excluded catalog directory read-only."""
    root = Path(repo_root).resolve()
    excl = {e.strip().lower() for e in exclude_ids if e.strip()}
    idx_path = root / "catalogs_index.json"
    idx_errors: list[dict[str, str]] = []
    reports: list[CatalogAuditReport] = []

    def invalid(code: str, message: str) -> dict[str, Any]:
        return {
            "passed": False, "catalogs_audited": 0, "catalogs_passed": 0,
            "excluded": sorted(excl), "index_errors": [{"code": code, "message": message}],
            "total_errors": 1, "total_warnings": 0, "total_strict_promoted_warnings": 0, "catalogs": [],
        }

    if not idx_path.is_file():
        return invalid("INDEX_MISSING", "catalogs_index.json not found")
    finding = _check_strict_json(idx_path)
    if finding is not None:
        return invalid(finding.code, finding.message)
    idx = json.loads(idx_path.read_text(encoding="utf-8"))
    cats = idx.get("catalogs") if isinstance(idx, dict) else None
    if not isinstance(cats, list) or not cats:
        return invalid("INDEX_INVALID", "Expected a non-empty catalogs list")
    ids: set[str] = set()
    dirs: set[Path] = set()
    for entry in cats:
        if not isinstance(entry, dict):
            return invalid("INDEX_INVALID", "Each catalog must be an object")
        for key in ("id", "directory"):
            val = entry.get(key)
            if not isinstance(val, str) or not val.strip():
                return invalid("INDEX_INVALID", f"Required field: {key}")
        cid = entry["id"].strip().lower()
        if cid in ids:
            return invalid("INDEX_DUPLICATE", f"Repeated id: {cid}")
        ids.add(cid)
        for key in ("directory", "readme_path"):
            if key not in entry:
                continue
            val = entry[key]
            if not isinstance(val, str) or not val.strip() or Path(val).is_absolute():
                return invalid("INDEX_INVALID_PATH", f"{cid} {key}")
            resolved = (root / val).resolve()
            if root not in resolved.parents:
                return invalid("INDEX_INVALID_PATH", f"{cid} {key}")
            if key == "directory":
                if resolved in dirs:
                    return invalid("INDEX_DUPLICATE", f"Repeated directory: {val}")
                dirs.add(resolved)
    if not ids - excl:
        return invalid("NO_CATALOGS_SELECTED", "All catalogs were excluded")
    totals = [idx.get("library_unit_tests", 0), idx.get("total_unit_tests"), idx.get("total_catalogs")]
    if any(type(n) is not int or n < 0 for n in totals + [c.get("unit_tests", 0) for c in cats]):
        return invalid("INDEX_INVALID", "Counts must be non-negative integers")
    if idx.get("total_catalogs") != len(cats):
        idx_errors.append({"code": "TOTAL_CATALOGS_MISMATCH", "message": f"{idx.get('total_catalogs')} != {len(cats)}"})
    cat_ut = sum(int(c.get("unit_tests", 0)) for c in cats)
    lib_ut = int(idx.get("library_unit_tests", 0))
    if idx.get("total_unit_tests") != (cat_ut + lib_ut):
        idx_errors.append({
            "code": "TOTAL_TESTS_MISMATCH",
            "message": f"total_unit_tests={idx.get('total_unit_tests')} != catalog({cat_ut}) + library({lib_ut})",
        })

    for c in cats:
        cid = str(c.get("id", "")).strip()
        rm = c.get("readme_path", "")
        if rm and not (root / rm).exists():
            idx_errors.append({"code": "INDEX_BROKEN_README", "message": f"{cid}: {rm} missing"})
        if cid.lower() in excl:
            continue
        cdir = root / str(c.get("directory", ""))
        if not cdir.is_dir():
            idx_errors.append({"code": "CATALOG_DIR_MISSING", "message": f"{cid}: {cdir.name} missing"})
            continue
        reports.append(audit_catalog_dir(cdir, repo_root=root, check_zip=check_zip, strict=strict))

    n_pass = sum(1 for r in reports if r.passed)
    passed = (len(idx_errors) == 0) and (n_pass == len(reports))
    return {
        "passed": passed,
        "catalogs_audited": len(reports),
        "catalogs_passed": n_pass,
        "excluded": sorted(excl),
        "index_errors": idx_errors,
        "total_errors": len(idx_errors) + sum(len(r.errors) for r in reports),
        "total_warnings": sum(len(r.warnings) for r in reports),
        "total_strict_promoted_warnings": sum(int(r.stats.get("strict_promoted_warnings", 0)) for r in reports),
        "catalogs": [r.to_dict() for r in reports],
    }
