"""Command-line interface for ``gaia_vetting`` / ``vetting-audit`` (100% offline)."""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

from .audit import audit_catalog_dir, audit_csv_file, audit_monorepo
from .ids_and_io import dumps_strict_json
from .traps import list_traps


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="vetting-audit",
        description="Offline Gaia DR3/DR4 cross-survey trap registry & read-only catalog auditor.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_traps = sub.add_parser("traps", help="List empirically documented cross-survey traps (#1-#22).")
    p_traps.add_argument("--survey", default=None, help="Filter by survey substring (e.g. 'ZTF', 'DR4', 'WISE').")
    p_traps.add_argument("--json", action="store_true", help="Emit strict RFC-8259 JSON.")

    p_audit = sub.add_parser("audit", help="Run read-only forensic audit on a catalog or entire monorepo.")
    p_audit.add_argument("target", nargs="?", default=".", help="Catalog directory or monorepo root.")
    p_audit.add_argument("--all", action="store_true", help="Audit catalogs_index.json and all catalog folders.")
    p_audit.add_argument("--exclude", action="append", default=[], help="Catalog ID to skip (e.g. --exclude c022).")
    p_audit.add_argument("--no-zip", action="store_true", help="Skip ZIP CRC & SHA-256 manifest verification.")
    p_audit.add_argument("--strict", action="store_true", help="Promote warnings to errors.")
    p_audit.add_argument("--json", action="store_true", help="Emit strict RFC-8259 JSON.")

    p_csv = sub.add_parser("check-csv", help="Check one CSV for 64-bit IDs, -1 probs, self-matches & 1-ULP errors.")
    p_csv.add_argument("csv_path", help="Path to CSV file.")
    p_csv.add_argument("--json", action="store_true", help="Emit strict RFC-8259 JSON.")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _build_parser().parse_args(list(argv) if argv is not None else None)

    if args.command == "traps":
        items = list_traps(args.survey)
        if args.json:
            print(dumps_strict_json([t.__dict__ for t in items]))
        else:
            for t in items:
                sv = ", ".join(t.surveys)
                print(f"#{t.number:02d} [{t.first_catalog}] {t.name} ({sv})")
                print(f"    Fix: {t.fix_summary}")
                print(f"    API: {t.module_func}")
        return 0

    if args.command == "check-csv":
        errs, warns, stats = audit_csv_file(Path(args.csv_path))
        payload = {
            "csv": str(args.csv_path),
            "passed": len(errs) == 0,
            "stats": stats,
            "errors": [e.__dict__ for e in errs],
            "warnings": [w.__dict__ for w in warns],
        }
        if args.json:
            print(dumps_strict_json(payload))
        else:
            status = "PASS" if payload["passed"] else "FAIL"
            print(f"[{status}] {args.csv_path} (rows={stats['rows']}, errors={len(errs)}, warnings={len(warns)})")
            for f in errs + warns:
                print(f"  [{f.severity}] {f.code} ({f.target}): {f.message}")
        return 0 if payload["passed"] else 1

    if args.command == "audit":
        target = Path(args.target).resolve()
        if args.all:
            res = audit_monorepo(
                target,
                exclude_ids=args.exclude,
                check_zip=not args.no_zip,
                strict=args.strict,
            )
            if args.json:
                print(dumps_strict_json(res))
            else:
                state = "PASS" if res["passed"] else "FAIL"
                print(
                    f"[{state}] Audited {res['catalogs_passed']}/{res['catalogs_audited']} catalogs "
                    f"(errors={res['total_errors']}, warnings={res['total_warnings']}, excluded={res['excluded']})"
                )
                for ie in res["index_errors"]:
                    print(f"  [ERROR] {ie['code']}: {ie['message']}")
                for cat in res["catalogs"]:
                    cs = "PASS" if cat["passed"] else "FAIL"
                    print(
                        f"  [{cs}] {cat['catalog_id']} ({cat['directory']}): "
                        f"errors={cat['error_count']}, warnings={cat['warning_count']}"
                    )
                    for f in cat["errors"]:
                        print(f"      [ERROR] {f['code']} ({f['target']}): {f['message']}")
            return 0 if res["passed"] else 1

        repo_root = target.parent if (target.parent / ".git").exists() else None
        rep = audit_catalog_dir(target, repo_root=repo_root, check_zip=not args.no_zip, strict=args.strict)
        if args.json:
            print(dumps_strict_json(rep.to_dict()))
        else:
            cs = "PASS" if rep.passed else "FAIL"
            print(
                f"[{cs}] {rep.catalog_id} ({rep.directory}): "
                f"errors={len(rep.errors)}, warnings={len(rep.warnings)}"
            )
            for f in rep.errors + rep.warnings:
                print(f"  [{f.severity}] {f.code} ({f.target}): {f.message}")
        return 0 if rep.passed else 1

    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
