"""64-bit Gaia ID hygiene, AAVSO VSX ``"NA"``-safe I/O, UTF-8 repair & strict JSON helpers.

Covers empirical traps:
- **Trap #8**: Separate unvetted VSX ``"Gaia DR3 ..."`` auto-copies from independent entries.
- **Trap #10**: Guard numerical thresholds against PostgreSQL ``NaN >= threshold -> TRUE``.
- **Trap #11**: Prevent ``float64``/``iterrows()`` rounding of 19-digit Gaia ``source_id``s.
- **Trap #13**: Preserve legitimate AAVSO VSX ``"NA"`` Fast Classical Nova labels.
- **Trap #20**: Repair Latin-1-decoded UTF-8 mojibake and ESA TAP ``"Be or ³ Cas"`` strings.
"""

from __future__ import annotations

import json
import math
import re
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

SAFE_NA_VALUES: list[str] = ["", "null", "NULL", "nan", "NaN"]

CANONICAL_ID_COLS: tuple[str, ...] = (
    "source_id",
    "dr3_source_id",
    "brightest_halo_sid",
    "desi_targetid",
    "ls_id",
    "ref_id",
)


def to_finite_float(val: Any) -> float:
    """Convert any scalar safely to a finite Python ``float``, or ``NaN``."""
    if val is None or isinstance(val, (bool, np.bool_)):
        return float("nan")
    try:
        x = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return x if math.isfinite(x) else float("nan")


def is_true_flag(val: Any) -> bool:
    """Parse boolean CSV/JSON scalars safely without pandas FutureWarnings."""
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    return str(val).strip().lower() in ("true", "1", "1.0", "yes")


def is_finite_above(val: Any, threshold: float, upper_bound: float = 1e9) -> bool:
    """Trap #10 guard: return True strictly for finite ``threshold <= val < upper_bound``."""
    x = to_finite_float(val)
    return bool(math.isfinite(x) and float(threshold) <= x < float(upper_bound))


def validate_gaia_source_ids(
    values: Iterable[Any],
    *,
    allow_duplicates: bool = False,
) -> dict[str, Any]:
    """Validate 64-bit decimal integer Gaia/survey IDs and detect ``float64`` roundoff (Trap #11).

    Checks that every non-missing entry is a pure decimal integer string with
    ``10 <= len <= 20`` digits (rejecting scientific notation ``e+``, trailing ``.0``,
    and non-digits). Also flags systematic IEEE-754 ``float64`` roundoff when
    ``>= 20`` distinct 19-digit IDs all satisfy ``int(float(v)) == v``.
    This is a sample-level heuristic, not proof of corruption.
    """
    raw_list = list(values)
    cleaned: list[str] = []
    bad_examples: list[str] = []
    int_19: list[int] = []

    for item in raw_list:
        if item is None or (isinstance(item, float) and not math.isfinite(item)):
            bad_examples.append("<MISSING>")
            continue
        s = str(item).strip()
        if not s or s.lower() in ("nan", "null", "none"):
            bad_examples.append("<MISSING>")
            continue
        low = s.lower()
        if "e+" in low or "e-" in low or "." in s or not (10 <= len(s) <= 20) or not re.fullmatch(r"[0-9]+", s) or int(s) >= 2**64:
            if len(bad_examples) < 5:
                bad_examples.append(s)
            continue
        cleaned.append(s)
        if len(s) == 19:
            int_19.append(int(s))

    unique_count = len(set(cleaned))
    dup_count = max(0, len(cleaned) - unique_count)
    suspected_float64 = bool(len(set(int_19)) >= 20 and all(int(float(v)) == v for v in int_19))
    valid = (
        bool(cleaned) and len(bad_examples) == 0
        and (allow_duplicates or dup_count == 0)
        and (not suspected_float64)
    )
    return {
        "valid": valid,
        "total": len(raw_list),
        "unique": unique_count,
        "bad_examples": bad_examples[:5],
        "duplicate_count": dup_count,
        "suspected_float64_rounding": suspected_float64,
    }


def parse_nullable_int64_str(series: pd.Series) -> pd.Series:
    """Parse nullable secondary 64-bit IDs via exact Python ``int``/strings (Trap #11).

    Returns ``""`` for missing entries and raises ``ValueError`` if scientific
    notation or ``.0`` float serialization on a ``>= 16``-digit ID is detected.
    """
    out: list[str] = []
    for item in series.tolist():
        if item is None or item is pd.NA or item is pd.NaT or isinstance(item, (bool, np.bool_)):
            out.append("")
            continue
        if isinstance(item, (int, np.integer)):
            out.append(str(int(item)))
            continue
        if isinstance(item, (float, np.floating)):
            if not math.isfinite(float(item)):
                out.append("")
                continue
            if not float(item).is_integer():
                raise ValueError(f"Fractional secondary ID: {item!r}")
            if abs(float(item)) >= 1e15:
                raise ValueError(f"Precision-losing float64 secondary ID encountered: {item!r}")
            out.append(str(int(item)))
            continue
        s = str(item).strip()
        if not s or s.lower() in ("nan", "null", "none"):
            out.append("")
            continue
        low = s.lower()
        if "e+" in low or "e-" in low:
            raise ValueError(f"Scientific-notation ID detected: {s!r}")
        if s.endswith(".0"):
            core = s[:-2]
            if core.lstrip("-").isdigit() and len(core.lstrip("-")) >= 16:
                raise ValueError(f"Float-serialized >=16-digit ID detected: {s!r}")
            if core.lstrip("-").isdigit():
                out.append(str(int(core)))
                continue
        if not re.fullmatch(r"-?[0-9]+", s):
            raise ValueError(f"Non-integer secondary ID value: {s!r}")
        out.append(s)
    return pd.Series(out, index=series.index, dtype=object)


def read_astro_csv(
    path: Path | str,
    *,
    id_cols: Sequence[str] = CANONICAL_ID_COLS,
    **kwargs: Any,
) -> pd.DataFrame:
    """Read an astronomical CSV preserving 64-bit IDs (Trap #11) and VSX ``"NA"`` (Trap #13)."""
    p = Path(path)
    # pandas ignores absent keys. A separate header pass would lose sep, skiprows, etc.
    dtype = kwargs.pop("dtype", None)
    if dtype is None or isinstance(dtype, dict):
        dtype = {**dict.fromkeys(id_cols, str), **(dtype or {})}
    kwargs.setdefault("keep_default_na", False)
    kwargs.setdefault("na_values", SAFE_NA_VALUES)
    kwargs.setdefault("encoding", "utf-8")
    return pd.read_csv(p, dtype=dtype, **kwargs)


def classify_vsx_provenance(vsx_name: Any) -> str:
    """Separate Gaia alerts, DR auto-copies and other VSX names (Trap #8)."""
    if vsx_name is None or vsx_name is pd.NA or (isinstance(vsx_name, float) and not math.isfinite(vsx_name)):
        return "NOT_IN_VSX"
    s = str(vsx_name).strip()
    if not s or s.lower() == "nan":
        return "NOT_IN_VSX"
    low = s.lower()
    if low.startswith(("gaia dr3", "gaia dr2", "gaia dr4", "gaia edr3")):
        return "VSX_GAIA_AUTO"
    if re.fullmatch(r"gaia[0-9]{2}[a-z]+", low):
        return "VSX_GAIA_ALERT"
    return "VSX_INDEPENDENT"


def repair_utf8_mojibake(text: Any) -> str:
    """Repair Latin-1-decoded UTF-8 strings from ESA TAP ``text/csv`` responses (Trap #20)."""
    if text is None or (isinstance(text, float) and not math.isfinite(text)):
        return ""
    s = str(text).strip()
    if not s or s.lower() == "nan":
        return ""
    if any(m in s for m in ("Ã", "Î", "Â", "â€")):
        try:
            fixed = s.encode("latin-1").decode("utf-8")
            if fixed and all(m not in fixed for m in ("Ã¼", "Ã©", "Ã¨", "Î³", "â€™")):
                s = fixed
        except (UnicodeEncodeError, UnicodeDecodeError):
            pass
    s = s.replace("Be or ³ Cas", "Be or γ Cas").replace("Be or Â³ Cas", "Be or γ Cas")
    return s


def sanitize_json(obj: Any) -> Any:
    """Recursively convert ``NaN``/``Inf``/numpy scalars into RFC-8259 strict JSON values."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return v if math.isfinite(v) else None
    if obj is None or isinstance(obj, (str, int)):
        return obj
    if pd.isna(obj):
        return None
    return str(obj)


def dumps_strict_json(obj: Any, *, indent: int = 2) -> str:
    """Serialize any Python/numpy object as strict RFC-8259 JSON (``allow_nan=False``)."""
    return json.dumps(sanitize_json(obj), indent=indent, ensure_ascii=False, allow_nan=False)
