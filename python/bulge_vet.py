"""Vet Roman bulge microlensing and transient candidates against known variable stars and same-run movers.

Cross-matches candidate tables (``lenses.parquet`` from ``gaiaphot microlens``, ``events.parquet`` from
``diffphot``, or ``photdata`` ``Events`` parquet/CSV) against:

1. Local whole-catalog variable star lists (OGLE-IV Galactic Bulge ``ident.dat`` plus optional
   companion period tables, VVV/VIVACE, AAVSO VSX, or generic CSV/TSV/Parquet/FITS tables), with
   optional proper-motion propagation to a target Julian year and exact 3D unit-sphere matching.
2. Same-run moving objects (``events.parquet`` with ``kind == "moving"`` plus
   ``event_epochs.parquet`` and/or standalone mover tables), requiring both spatial and temporal
   coincidence along the mover's observed track or detections.

Only whole catalogs are ever downloaded by ``fetch`` (following the privacy convention of
``python/roman_movers.py``); candidate coordinates are never transmitted to external services.

Examples:
    python bulge_vet.py fetch --out data/catalogs --source ogle
    python bulge_vet.py vet --candidates lenses.parquet --run data/runs/bulge \\
        --catalog data/catalogs/ogle/rrlyr/ident.dat:ogle:ogle_rrlyr \\
        --catalog data/catalogs/vivace/vivace.tsv:vivace \\
        --target-epoch 2027.2 --out vetted.parquet --summary-json vetted_summary.json

Citations:
    - OGLE-IV Collection of Variable Stars (Galactic Bulge): Soszynski et al. (2014-2023),
      https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/blg/
    - VIVACE (VVV/VIRAC2 variable star classification): Molnar et al. (2022),
      MNRAS 509, 2566 (arXiv:2110.15371)
    - AAVSO International Variable Star Index (VSX): Watson, Henden & Price (2006-),
      CDS VizieR catalogue B/vsx
"""

from __future__ import annotations

import argparse
import dataclasses
import gzip
import io
import json
import math
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

GAIA_EPOCH_MJD = 55197.0  # JD 2455197.5: time zero of diffphot/photdata/Gaia-epoch days
JD_MJD_OFFSET = 2400000.5
MJD_MIN_AUTO = 30000.0
JD_MIN_AUTO = 2000000.0
ARCSEC_PER_RAD = 206264.80624709636
MAS_PER_DEG = 3.6e6

DEFAULT_VAR_RADIUS_ARCSEC = 1.0
DEFAULT_MOVER_RADIUS_ARCSEC = 1.5
DEFAULT_MOVER_DT_DAYS = 0.5
DEFAULT_MOVER_TIME_PAD_DAYS = 0.5

KNOWN_CATALOG_FORMATS = {"auto", "ogle", "vvv", "vivace", "vsx", "generic"}
TABULAR_NAMED_FORMATS = {"vvv", "vivace", "vsx"}

OGLE_BLG_BASE_URL = "https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/blg"
OGLE_DEFAULT_COLLECTIONS = ("rrlyr", "ecl", "lpv", "cep", "dsct")
# The names on OGLE's server, which tells capitals apart. ident.dat has no periods, so a wrong name here loses them.
OGLE_COMPANION_FILES: dict[str, tuple[str, ...]] = {
    "rrlyr": ("RRab.dat", "RRc.dat", "RRd.dat", "aRRd.dat"),
    "ecl": ("ecl.dat", "ell.dat"),
    "lpv": ("Miras.dat",),
    "cep": ("cepF.dat", "cep1O.dat", "cepF1O.dat", "cep1O2O.dat", "cep1O2O3O.dat", "cep2O3O.dat"),
    "dsct": ("dsct.dat",),
}
# Also names that other copies of the lists use.
OGLE_ALL_COMPANIONS = tuple(name for names in OGLE_COMPANION_FILES.values() for name in names) + (
    "rrlyr.dat", "lpv.dat", "cep.dat", "rrab.dat", "rrc.dat", "rrd.dat", "mira.dat", "srv.dat", "osarg.dat", "t2cep.dat", "acep.dat", "list.dat",
)

VIZIER_TSV_URL = "https://vizier.cds.unistra.fr/viz-bin/asu-tsv"
DEFAULT_VSX_SOURCE = "B/vsx/vsx"
DEFAULT_VIVACE_SOURCE = "J/MNRAS/509/2566"

ADDED_COLUMNS = (
    "known_var_name",
    "known_var_catalog",
    "known_var_type",
    "known_var_period_d",
    "known_var_sep_arcsec",
    "mover_event_id",
    "mover_sep_arcsec",
    "mover_dt_days",
    "bulge_vet_status",
    "bulge_vet_reasons",
)

COLUMN_ALIASES: dict[str, tuple[str, ...]] = {
    "name": (
        "name",
        "id",
        "source_id",
        "star_id",
        "ogle_id",
        "vvv_id",
        "vivace_id",
        "vsx_name",
        "designation",
        "obj_id",
        "oid",
    ),
    "ra": (
        "ra",
        "raj2000",
        "_raj2000",
        "ra_deg",
        "ra_icrs",
        "radeg",
        "ra_j2000",
        "alpha",
    ),
    "dec": (
        "dec",
        "dej2000",
        "_dej2000",
        "de",
        "dec_deg",
        "dec_icrs",
        "decdeg",
        "dec_j2000",
        "decl",
        "delta",
    ),
    "var_type": (
        "var_type",
        "type",
        "class",
        "classification",
        "vartype",
        "subclass",
        "subtype",
        "obj_type",
        "category",
    ),
    "period_d": (
        "period_d",
        "period",
        "p",
        "per",
        "p_d",
        "p_days",
        "p1",
        "orb_period",
        "period_days",
    ),
    "pm_ra": (
        "pm_ra",
        "pmra",
        "pmra_cosdec",
        "pm_ra_cosdec",
        "mul_ra",
        "mu_ra",
    ),
    "pm_dec": (
        "pm_dec",
        "pmdec",
        "pmde",
        "pm_de",
        "mul_dec",
        "mu_dec",
    ),
    "ref_epoch": (
        "ref_epoch",
        "epoch",
        "epoch_yr",
        "ref_year",
        "astrom_epoch",
        "pos_epoch",
    ),
    "mag": (
        "mag",
        "ks_mag",
        "i_mag",
        "mean_mag",
        "ks",
        "kmag",
        "imag",
        "vmag",
        "g_mag",
        "max_mag",
        "mag_mean",
    ),
}

MOVER_ID_ALIASES = ("mover_event_id", "event_id", "mover_id", "id", "name")
MOVER_TIME_ALIASES = ("time", "mjd_utc", "mjd", "time_obs", "t")

_EMPTY_TOKENS = {"", "-", "--", "---", "nan", "null", "none", "n/a", "na", "inf", "-inf"}
_SEX_RA_RE = re.compile(
    r"^\s*\+?(?P<h>\d{1,2})[:\sHh]+(?P<m>\d{1,2})[:\sMm]+(?P<s>\d{1,2}(?:\.\d+)?)[Ss]?\s*$"
)
_SEX_DEC_RE = re.compile(
    r"^\s*(?P<sign>[+-]?)(?P<d>\d{1,2})[:\sDd]+(?P<m>\d{1,2})[:\sMm]+(?P<s>\d{1,2}(?:\.\d+)?)[Ss]?\s*$"
)
_OGLE_NAME_TYPE_RE = re.compile(r"^OGLE-[A-Z]+-([A-Z0-9]+)-\d+")
_DASH_LINE_RE = re.compile(r"^[\s\-|+]+$")
_PLAIN_FLOAT_RE = re.compile(r"^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?$")


@dataclasses.dataclass(frozen=True)
class CatalogSpec:
    path: Path
    fmt: str
    label: str


@dataclasses.dataclass
class MoverTrack:
    event_id: str
    times: np.ndarray  # sorted finite float64, Gaia-epoch days
    xyz: np.ndarray  # shape (N, 3) float64 unit vectors

    @property
    def t_min(self) -> float:
        return float(self.times[0])

    @property
    def t_max(self) -> float:
        return float(self.times[-1])


def _is_missing_text(val: object) -> bool:
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return True
    s = str(val).strip()
    return s == "" or s.lower() in _EMPTY_TOKENS


def _clean_text(val: object) -> str | None:
    if val is None:
        return None
    if isinstance(val, bytes):
        val = val.decode("utf-8", errors="replace")
    if isinstance(val, (float, np.floating)) and not math.isfinite(float(val)):
        return None
    try:
        if pd.isna(val):
            return None
    except (TypeError, ValueError):
        pass
    s = str(val).strip()
    if s == "" or s.lower() in _EMPTY_TOKENS:
        return None
    return s


def _parse_float(val: object) -> float:
    if val is None:
        return math.nan
    if isinstance(val, (int, float, np.integer, np.floating)):
        f = float(val)
        return f if math.isfinite(f) else math.nan
    s = str(val).strip()
    if s == "" or s.lower() in _EMPTY_TOKENS:
        return math.nan
    try:
        f = float(s.replace("D", "E").replace("d", "e"))
    except ValueError:
        return math.nan
    return f if math.isfinite(f) else math.nan


def parse_ra_scalar(val: object) -> float:
    """Parse RA in decimal degrees or sexagesimal hours (HH:MM:SS.ss) into [0, 360)."""
    if val is None:
        return math.nan
    if isinstance(val, (int, float, np.integer, np.floating)):
        f = float(val)
        return (f % 360.0) if math.isfinite(f) else math.nan
    s = str(val).strip()
    if s == "" or s.lower() in _EMPTY_TOKENS:
        return math.nan
    if _PLAIN_FLOAT_RE.match(s):
        f = float(s.replace("D", "E").replace("d", "e"))
        return (f % 360.0) if math.isfinite(f) else math.nan
    m = _SEX_RA_RE.match(s)
    if not m:
        return math.nan
    h, mn, sec = int(m.group("h")), int(m.group("m")), float(m.group("s"))
    if h >= 24 or mn >= 60 or sec >= 60.0:
        return math.nan
    return ((h + mn / 60.0 + sec / 3600.0) * 15.0) % 360.0


def parse_dec_scalar(val: object) -> float:
    """Parse Dec in decimal degrees or sexagesimal degrees (±DD:MM:SS.s) into [-90, 90]."""
    if val is None:
        return math.nan
    if isinstance(val, (int, float, np.integer, np.floating)):
        f = float(val)
        return f if (math.isfinite(f) and -90.0 <= f <= 90.0) else math.nan
    s = str(val).strip()
    if s == "" or s.lower() in _EMPTY_TOKENS:
        return math.nan
    if _PLAIN_FLOAT_RE.match(s):
        f = float(s.replace("D", "E").replace("d", "e"))
        return f if (math.isfinite(f) and -90.0 <= f <= 90.0) else math.nan
    m = _SEX_DEC_RE.match(s)
    if not m:
        return math.nan
    # Preserve leading minus sign even for "-00:12:34.5".
    sign = -1.0 if m.group("sign") == "-" else 1.0
    deg, mn, sec = int(m.group("d")), int(m.group("m")), float(m.group("s"))
    if deg > 90 or mn >= 60 or sec >= 60.0:
        return math.nan
    dec = sign * (deg + mn / 60.0 + sec / 3600.0)
    return dec if -90.0 <= dec <= 90.0 else math.nan


def parse_ra_series(series: pd.Series) -> np.ndarray:
    if pd.api.types.is_numeric_dtype(series):
        arr = series.to_numpy(dtype=np.float64, na_value=np.nan)
        out = np.full(len(arr), np.nan, dtype=np.float64)
        ok = np.isfinite(arr)
        out[ok] = np.mod(arr[ok], 360.0)
        return out
    return np.fromiter((parse_ra_scalar(v) for v in series.tolist()), dtype=np.float64, count=len(series))


def parse_dec_series(series: pd.Series) -> np.ndarray:
    if pd.api.types.is_numeric_dtype(series):
        arr = series.to_numpy(dtype=np.float64, na_value=np.nan)
        return np.where(np.isfinite(arr) & (arr >= -90.0) & (arr <= 90.0), arr, np.nan)
    return np.fromiter((parse_dec_scalar(v) for v in series.tolist()), dtype=np.float64, count=len(series))


def parse_float_series(series: pd.Series) -> np.ndarray:
    if pd.api.types.is_numeric_dtype(series):
        arr = series.to_numpy(dtype=np.float64, na_value=np.nan)
        return np.where(np.isfinite(arr), arr, np.nan)
    return np.fromiter((_parse_float(v) for v in series.tolist()), dtype=np.float64, count=len(series))


def radec_to_unit(ra_deg: np.ndarray | float, dec_deg: np.ndarray | float) -> np.ndarray:
    """Convert ICRS (RA, Dec) in degrees to 3D unit vectors of shape (..., 3)."""
    ra = np.deg2rad(np.asarray(ra_deg, dtype=np.float64))
    dec = np.deg2rad(np.asarray(dec_deg, dtype=np.float64))
    cd = np.cos(dec)
    return np.stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)], axis=-1)


def unit_to_radec(xyz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Convert 3D unit vectors (..., 3) back to ICRS (RA in [0, 360), Dec in [-90, 90]) degrees."""
    arr = np.asarray(xyz, dtype=np.float64)
    norm = np.linalg.norm(arr, axis=-1, keepdims=True)
    u = arr / np.where(norm > 0, norm, 1.0)
    ra = np.mod(np.rad2deg(np.arctan2(u[..., 1], u[..., 0])), 360.0)
    dec = np.rad2deg(np.arcsin(np.clip(u[..., 2], -1.0, 1.0)))
    return ra, dec


def arcsec_to_chord(arcsec: float | np.ndarray) -> float | np.ndarray:
    """Convert angular separation in arcsec to unit-sphere chord length 2*sin(sep/2)."""
    rad = np.clip(np.deg2rad(np.asarray(arcsec, dtype=np.float64) / 3600.0), 0.0, math.pi)
    val = 2.0 * np.sin(0.5 * rad)
    return float(val) if np.ndim(arcsec) == 0 else val


def chord_to_arcsec(chord: float | np.ndarray) -> float | np.ndarray:
    """Convert unit-sphere chord length back to exact angular separation in arcsec."""
    half = np.clip(0.5 * np.asarray(chord, dtype=np.float64), 0.0, 1.0)
    val = 2.0 * np.arcsin(half) * ARCSEC_PER_RAD
    return float(val) if np.ndim(chord) == 0 else val


def propagate_unit_vectors(
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    pm_ra_mas_yr: np.ndarray | None,
    pm_dec_mas_yr: np.ndarray | None,
    ref_epoch: np.ndarray | None,
    target_epoch: float | None,
) -> tuple[np.ndarray, int]:
    """Return unit vectors propagated to target_epoch (Julian year) using spherical tangent step.

    Rows missing finite pm_ra (mu_alpha* = mu_alpha cos(dec), mas/yr), pm_dec (mas/yr), or
    ref_epoch (Julian year) remain at their catalog (ra, dec).
    """
    xyz = radec_to_unit(ra_deg, dec_deg)
    if target_epoch is None or pm_ra_mas_yr is None or pm_dec_mas_yr is None or ref_epoch is None:
        return xyz, 0
    if not math.isfinite(target_epoch):
        return xyz, 0

    mask = (
        np.isfinite(ra_deg)
        & np.isfinite(dec_deg)
        & np.isfinite(pm_ra_mas_yr)
        & np.isfinite(pm_dec_mas_yr)
        & np.isfinite(ref_epoch)
    )
    n_prop = int(mask.sum())
    if n_prop == 0:
        return xyz, 0

    ra = np.deg2rad(ra_deg[mask])
    dec = np.deg2rad(dec_deg[mask])
    dt = float(target_epoch) - ref_epoch[mask]
    e = np.deg2rad(pm_ra_mas_yr[mask] * dt / MAS_PER_DEG)
    n = np.deg2rad(pm_dec_mas_yr[mask] * dt / MAS_PER_DEG)

    ca, sa = np.cos(ra), np.sin(ra)
    cd, sd = np.cos(dec), np.sin(dec)
    vx = cd * ca - e * sa - n * sd * ca
    vy = cd * sa + e * ca - n * sd * sa
    vz = sd + n * cd
    v = np.column_stack([vx, vy, vz])
    norms = np.linalg.norm(v, axis=1, keepdims=True)
    xyz[mask] = v / np.where(norms > 0, norms, 1.0)
    return xyz, n_prop


def propagate_radec(
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    pm_ra_mas_yr: np.ndarray | None,
    pm_dec_mas_yr: np.ndarray | None,
    ref_epoch: np.ndarray | None,
    target_epoch: float | None,
) -> tuple[np.ndarray, np.ndarray]:
    """Propagate (RA, Dec) degrees to target_epoch using the exact spherical tangent step."""
    xyz, _ = propagate_unit_vectors(ra_deg, dec_deg, pm_ra_mas_yr, pm_dec_mas_yr, ref_epoch, target_epoch)
    return unit_to_radec(xyz)


def normalize_time_to_gaia_days(
    values: np.ndarray | pd.Series,
    col_name: str | None = None,
    scale: str = "auto",
) -> np.ndarray:
    """Convert timestamps to Gaia-epoch days (JD - 2455197.5 = MJD - 55197.0).

    Note: ``mjd_utc`` and barycentric ``time`` (TDB) differ by ~69 s (~0.0008 d),
    negligible against the default 0.5 d mover coincidence window. Prefer ``time``
    whenever both are available.
    """
    arr = parse_float_series(values) if isinstance(values, pd.Series) else np.asarray(values, dtype=np.float64)
    out = np.full(len(arr), np.nan, dtype=np.float64)
    ok = np.isfinite(arr)
    if not ok.any():
        return out

    mode = scale.lower()
    if mode == "gaia":
        out[ok] = arr[ok]
        return out
    if mode == "mjd":
        out[ok] = arr[ok] - GAIA_EPOCH_MJD
        return out
    if mode == "jd":
        out[ok] = arr[ok] - (JD_MJD_OFFSET + GAIA_EPOCH_MJD)
        return out
    if mode != "auto":
        raise ValueError(f"Unsupported time scale: {scale!r}")

    col_low = (col_name or "").lower()
    t = arr[ok]
    if "mjd" in col_low:
        converted = np.where(t >= JD_MIN_AUTO, t - (JD_MJD_OFFSET + GAIA_EPOCH_MJD), t - GAIA_EPOCH_MJD)
        out[ok] = converted
        return out
    if col_low in {"jd", "hjd", "bjd"}:
        converted = np.where(t >= JD_MIN_AUTO, t - (JD_MJD_OFFSET + GAIA_EPOCH_MJD), t - GAIA_EPOCH_MJD)
        out[ok] = converted
        return out

    out[ok] = np.where(
        t >= JD_MIN_AUTO,
        t - (JD_MJD_OFFSET + GAIA_EPOCH_MJD),
        np.where(t >= MJD_MIN_AUTO, t - GAIA_EPOCH_MJD, t),
    )
    return out


def _empty_catalog_df() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "name": pd.Series(dtype="object"),
            "ra": pd.Series(dtype="float64"),
            "dec": pd.Series(dtype="float64"),
            "var_type": pd.Series(dtype="object"),
            "period_d": pd.Series(dtype="float64"),
            "pm_ra": pd.Series(dtype="float64"),
            "pm_dec": pd.Series(dtype="float64"),
            "ref_epoch": pd.Series(dtype="float64"),
            "mag": pd.Series(dtype="float64"),
            "catalog": pd.Series(dtype="object"),
        }
    )


def _normalize_colname(name: str) -> str:
    return name.strip().lower()


def _find_column(columns: Iterable[str], aliases: Iterable[str]) -> str | None:
    col_list = list(columns)
    exact_map = {_normalize_colname(c): c for c in col_list}
    for alias in aliases:
        if alias in exact_map:
            return exact_map[alias]
    compact_map = {_normalize_colname(c).replace("_", "").replace(" ", ""): c for c in col_list}
    for alias in aliases:
        key = alias.replace("_", "").replace(" ", "")
        if key in compact_map:
            return compact_map[key]
    return None


def _detect_catalog_format(path: Path) -> str:
    name = path.name.lower()
    if name.endswith((".parquet", ".pq", ".fits", ".fit", ".fits.gz")):
        return "generic"
    if name == "ident.dat" or name.endswith(".dat"):
        return "ogle"
    for key in ("vivace", "vsx", "vvv"):
        if key in name:
            return key
    return "generic"


def parse_catalog_spec(spec: str) -> CatalogSpec:
    """Parse ``PATH[:FORMAT[:LABEL]]`` safely."""
    direct = Path(spec)
    if direct.exists():
        fmt = _detect_catalog_format(direct)
        label = fmt if fmt in (TABULAR_NAMED_FORMATS | {"ogle"}) else direct.stem
        return CatalogSpec(path=direct, fmt=fmt, label=label)

    parts = spec.split(":")
    if len(parts) == 1:
        path = Path(parts[0])
        fmt_raw: str | None = None
        label_raw: str | None = None
    elif len(parts) == 2:
        path = Path(parts[0])
        fmt_raw = parts[1].strip().lower() or None
        label_raw = None
    elif len(parts) == 3:
        path = Path(parts[0])
        fmt_raw = parts[1].strip().lower() or None
        label_raw = parts[2].strip() or None
    else:
        raise ValueError(f"Invalid catalog spec {spec!r}; expected PATH[:FORMAT[:LABEL]]")

    if fmt_raw is not None and fmt_raw not in KNOWN_CATALOG_FORMATS:
        raise ValueError(
            f"Unknown catalog format {fmt_raw!r} in {spec!r}; expected one of {sorted(KNOWN_CATALOG_FORMATS)}"
        )
    fmt = _detect_catalog_format(path) if (fmt_raw is None or fmt_raw == "auto") else fmt_raw
    label = label_raw if label_raw else (fmt if fmt in (TABULAR_NAMED_FORMATS | {"ogle"}) else path.stem)
    return CatalogSpec(path=path, fmt=fmt, label=label)


def _open_text_maybe_gz(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def _parse_ogle_companion_periods(
    directory: Path,
    known_names: set[str],
    exclude_path: Path,
) -> tuple[dict[str, float], dict[str, str], dict[str, float]]:
    """Read optional OGLE companion tables (``rrlyr.dat``, ``ecl.dat``, etc.) for periods/types/mags."""
    periods: dict[str, float] = {}
    types: dict[str, str] = {}
    mags: dict[str, float] = {}
    if not known_names or not directory.is_dir():
        return periods, types, mags

    exclude_resolved = exclude_path.resolve()
    for fname in OGLE_ALL_COMPANIONS:
        cand = directory / fname
        if not cand.is_file() or cand.resolve() == exclude_resolved:
            continue
        with _open_text_maybe_gz(cand) as fh:
            for raw in fh:
                line = raw.strip()
                if not line or line.startswith(("#", ";", "\\", "//")):
                    continue
                parts = line.split()
                if len(parts) < 2:
                    continue
                name = parts[0]
                if name not in known_names:
                    continue
                if len(parts) == 2:
                    p = _parse_float(parts[1])
                    if math.isfinite(p) and p > 0:
                        periods.setdefault(name, p)
                elif len(parts) == 3:
                    p2 = _parse_float(parts[2])
                    p1 = _parse_float(parts[1])
                    if not _PLAIN_FLOAT_RE.match(parts[1]) and not _is_missing_text(parts[1]):
                        types.setdefault(name, parts[1])
                        if math.isfinite(p2) and p2 > 0:
                            periods.setdefault(name, p2)
                    elif math.isfinite(p2) and p2 > 0:
                        periods.setdefault(name, p2)
                        if math.isfinite(p1) and 0.0 < p1 < 40.0:
                            mags.setdefault(name, p1)
                    elif math.isfinite(p1) and p1 > 0:
                        periods.setdefault(name, p1)
                else:
                    # Standard OGLE *.dat: ID  I_mag  V_mag  Period  ...
                    p1_is_num = bool(_PLAIN_FLOAT_RE.match(parts[1])) or _is_missing_text(parts[1])
                    p2_is_num = bool(_PLAIN_FLOAT_RE.match(parts[2])) or _is_missing_text(parts[2])
                    if p1_is_num and p2_is_num:
                        imag = _parse_float(parts[1])
                        p = _parse_float(parts[3])
                        if math.isfinite(imag) and 0.0 < imag < 40.0:
                            mags.setdefault(name, imag)
                        if math.isfinite(p) and p > 0:
                            periods.setdefault(name, p)
                    else:
                        if not p1_is_num and not _is_missing_text(parts[1]):
                            types.setdefault(name, parts[1])
                        for tok in parts[2:5]:
                            p = _parse_float(tok)
                            if math.isfinite(p) and p > 0:
                                periods.setdefault(name, p)
                                break
    return periods, types, mags


def _is_sexagesimal_pair(tok_ra: str, tok_dec: str) -> bool:
    return bool(_SEX_RA_RE.match(tok_ra) and _SEX_DEC_RE.match(tok_dec))


def _infer_ogle_type_from_name(name: str) -> str | None:
    m = _OGLE_NAME_TYPE_RE.match(name)
    return m.group(1) if m else None


def load_ogle_catalog(path: Path, label: str) -> pd.DataFrame:
    """Parse an OGLE-IV Galactic Bulge ``ident.dat`` file and optional companion period tables."""
    names: list[str] = []
    ras: list[float] = []
    decs: list[float] = []
    var_types: list[str | None] = []
    periods: list[float] = []

    with _open_text_maybe_gz(path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith(("#", ";", "\\", "//")) or _DASH_LINE_RE.match(line):
                continue
            tokens = line.split()
            if len(tokens) < 3:
                continue

            coord_idx: int | None = None
            # Prefer sexagesimal coordinate pairs so numeric subtype/period fields are not mistaken for RA.
            for idx in range(1, min(len(tokens) - 1, 4)):
                if _is_sexagesimal_pair(tokens[idx], tokens[idx + 1]):
                    coord_idx = idx
                    break
            if coord_idx is None:
                for idx in (2, 1):
                    if idx + 1 < len(tokens):
                        ra_try = parse_ra_scalar(tokens[idx])
                        dec_try = parse_dec_scalar(tokens[idx + 1])
                        if (
                            _PLAIN_FLOAT_RE.match(tokens[idx])
                            and _PLAIN_FLOAT_RE.match(tokens[idx + 1])
                            and math.isfinite(ra_try)
                            and math.isfinite(dec_try)
                            and 0.0 <= float(tokens[idx]) <= 360.0
                        ):
                            coord_idx = idx
                            break
            if coord_idx is None:
                continue

            ra = parse_ra_scalar(tokens[coord_idx])
            dec = parse_dec_scalar(tokens[coord_idx + 1])
            if not (math.isfinite(ra) and math.isfinite(dec)):
                continue

            name = tokens[0]
            vtype: str | None = None
            period = math.nan

            if coord_idx >= 2:
                cand_tok = tokens[1]
                if _PLAIN_FLOAT_RE.match(cand_tok):
                    p_try = _parse_float(cand_tok)
                    if math.isfinite(p_try) and p_try > 0:
                        period = p_try
                elif not _is_missing_text(cand_tok):
                    vtype = cand_tok

            # Check trailing columns right after RA/Dec for subtype or period.
            after = tokens[coord_idx + 2 :]
            for tok in after[:2]:
                if _is_missing_text(tok):
                    continue
                if _PLAIN_FLOAT_RE.match(tok):
                    if not math.isfinite(period):
                        p_try = _parse_float(tok)
                        if math.isfinite(p_try) and p_try > 0:
                            period = p_try
                elif vtype is None and not re.match(r"^(?:BLG|LMC|SMC|GD)\d", tok):
                    vtype = tok

            names.append(name)
            ras.append(ra)
            decs.append(dec)
            var_types.append(vtype)
            periods.append(period)

    if not names:
        return _empty_catalog_df()

    comp_periods, comp_types, comp_mags = _parse_ogle_companion_periods(path.parent, set(names), path)
    final_types: list[str | None] = []
    final_periods: list[float] = []
    final_mags: list[float] = []
    for name, vtype, period in zip(names, var_types, periods):
        resolved_type = vtype or comp_types.get(name) or _infer_ogle_type_from_name(name)
        resolved_period = period if math.isfinite(period) else comp_periods.get(name, math.nan)
        final_types.append(resolved_type)
        final_periods.append(resolved_period)
        final_mags.append(comp_mags.get(name, math.nan))

    return pd.DataFrame(
        {
            "name": pd.Series(names, dtype="object"),
            "ra": np.asarray(ras, dtype=np.float64),
            "dec": np.asarray(decs, dtype=np.float64),
            "var_type": pd.Series(final_types, dtype="object"),
            "period_d": np.asarray(final_periods, dtype=np.float64),
            "pm_ra": np.full(len(names), np.nan, dtype=np.float64),
            "pm_dec": np.full(len(names), np.nan, dtype=np.float64),
            "ref_epoch": np.full(len(names), np.nan, dtype=np.float64),
            "mag": np.asarray(final_mags, dtype=np.float64),
            "catalog": pd.Series([label] * len(names), dtype="object"),
        }
    )


def _read_tabular_file(path: Path) -> pd.DataFrame:
    name_low = path.name.lower()
    if name_low.endswith((".parquet", ".pq")):
        return pq.read_table(path).to_pandas()

    if name_low.endswith((".fits", ".fit", ".fits.gz")):
        from astropy.table import Table

        tbl = Table.read(path)
        df = tbl.to_pandas()
        for col in df.columns:
            if pd.api.types.is_object_dtype(df[col]):
                df[col] = df[col].map(
                    lambda v: v.decode("utf-8", errors="replace").strip() if isinstance(v, bytes) else v
                )
        return df

    # CSV/TSV (optionally gzipped): strip full-line comments and VizieR dashed separator lines.
    kept_lines: list[str] = []
    with _open_text_maybe_gz(path) as fh:
        for raw in fh:
            stripped = raw.strip()
            if not stripped or stripped.startswith(("#", ";", "\\", "//")):
                continue
            if kept_lines and _DASH_LINE_RE.match(stripped):
                continue
            kept_lines.append(raw)

    if not kept_lines:
        return pd.DataFrame()

    header_line = kept_lines[0]
    if name_low.endswith((".tsv", ".tsv.gz")):
        sep = "\t"
    elif name_low.endswith((".csv", ".csv.gz")):
        sep = ","
    elif "\t" in header_line:
        sep = "\t"
    elif "," in header_line:
        sep = ","
    else:
        sep = r"\s+"

    buf = io.StringIO("".join(kept_lines))
    return pd.read_csv(buf, sep=sep, dtype=str, keep_default_na=False)


def load_tabular_catalog(path: Path, label: str) -> pd.DataFrame:
    """Load VVV/VIVACE/VSX/generic CSV, TSV, Parquet, or FITS catalog into canonical columns."""
    df = _read_tabular_file(path)
    if df.empty and len(df.columns) == 0:
        return _empty_catalog_df()

    ra_col = _find_column(df.columns, COLUMN_ALIASES["ra"])
    dec_col = _find_column(df.columns, COLUMN_ALIASES["dec"])
    if df.empty:
        return _empty_catalog_df()
    if ra_col is None or dec_col is None:
        raise ValueError(
            f"Catalog {path} is missing required RA/Dec columns; found columns: {list(df.columns)}"
        )

    ra = parse_ra_series(df[ra_col])
    dec = parse_dec_series(df[dec_col])
    valid = np.isfinite(ra) & np.isfinite(dec)
    if not valid.any():
        return _empty_catalog_df()

    df_v = df.loc[valid].reset_index(drop=True)
    ra = ra[valid]
    dec = dec[valid]
    n = len(df_v)

    def opt_text(key: str) -> pd.Series:
        col = _find_column(df_v.columns, COLUMN_ALIASES[key])
        if col is None:
            return pd.Series([None] * n, dtype="object")
        return pd.Series([_clean_text(v) for v in df_v[col].tolist()], dtype="object")

    def opt_float(key: str) -> np.ndarray:
        col = _find_column(df_v.columns, COLUMN_ALIASES[key])
        if col is None:
            return np.full(n, np.nan, dtype=np.float64)
        return parse_float_series(df_v[col])

    name_series = opt_text("name")
    if name_series.isna().all():
        name_series = pd.Series([f"{label}:{i}" for i in range(n)], dtype="object")

    return pd.DataFrame(
        {
            "name": name_series,
            "ra": ra,
            "dec": dec,
            "var_type": opt_text("var_type"),
            "period_d": opt_float("period_d"),
            "pm_ra": opt_float("pm_ra"),
            "pm_dec": opt_float("pm_dec"),
            "ref_epoch": opt_float("ref_epoch"),
            "mag": opt_float("mag"),
            "catalog": pd.Series([label] * n, dtype="object"),
        }
    )


def load_catalog(spec: CatalogSpec) -> pd.DataFrame:
    if not spec.path.exists():
        raise FileNotFoundError(f"Catalog file not found: {spec.path}")
    if spec.fmt == "ogle":
        return load_ogle_catalog(spec.path, spec.label)
    return load_tabular_catalog(spec.path, spec.label)


def _load_epoch_time_map(run_dir: Path, time_scale: str) -> dict[int, float]:
    img_path = run_dir / "images.parquet"
    if not img_path.is_file():
        return {}
    imgs = pq.read_table(img_path).to_pandas()
    if "epoch" not in imgs.columns:
        return {}

    epochs = imgs["epoch"].to_numpy()
    times = np.full(len(imgs), np.nan, dtype=np.float64)
    if "time" in imgs.columns:
        t_col = normalize_time_to_gaia_days(imgs["time"], col_name="time", scale=time_scale)
        times = np.where(np.isfinite(t_col), t_col, times)
    if "mjd_utc" in imgs.columns:
        m_col = normalize_time_to_gaia_days(imgs["mjd_utc"], col_name="mjd_utc", scale=time_scale)
        times = np.where(np.isfinite(times), times, m_col)
    elif "mjd" in imgs.columns:
        m_col = normalize_time_to_gaia_days(imgs["mjd"], col_name="mjd", scale=time_scale)
        times = np.where(np.isfinite(times), times, m_col)

    mapping: dict[int, float] = {}
    for ep, t in zip(epochs, times):
        if pd.notna(ep) and math.isfinite(float(t)):
            mapping[int(ep)] = float(t)
    return mapping


def load_candidates(
    path: Path,
    run_dir: Path | None,
    time_column: str | None,
    candidate_epoch: float | None,
    time_scale: str,
) -> tuple[pd.DataFrame, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Load candidates and resolve ``(ra, dec, time_gaia_days, te_days)`` arrays."""
    if not path.exists():
        raise FileNotFoundError(f"Candidates file not found: {path}")
    df = _read_tabular_file(path)
    n = len(df)
    if n == 0:
        return (
            df,
            np.empty(0, dtype=np.float64),
            np.empty(0, dtype=np.float64),
            np.empty(0, dtype=np.float64),
            np.empty(0, dtype=np.float64),
        )

    ra_col = _find_column(df.columns, COLUMN_ALIASES["ra"])
    dec_col = _find_column(df.columns, COLUMN_ALIASES["dec"])
    ra = parse_ra_series(df[ra_col]) if ra_col is not None else np.full(n, np.nan, dtype=np.float64)
    dec = parse_dec_series(df[dec_col]) if dec_col is not None else np.full(n, np.nan, dtype=np.float64)

    need_coords = ~(np.isfinite(ra) & np.isfinite(dec))
    if need_coords.any() and run_dir is not None and "source_id" in df.columns:
        src_path = run_dir / "sources.parquet"
        if src_path.is_file():
            srcs = pq.read_table(src_path, columns=["source_id", "ra", "dec"]).to_pandas()
            src_lookup = srcs.drop_duplicates(subset=["source_id"]).set_index("source_id")
            sid_num = pd.to_numeric(df["source_id"], errors="coerce")
            ra_join = sid_num.map(src_lookup["ra"]).to_numpy(dtype=np.float64, na_value=np.nan)
            dec_join = sid_num.map(src_lookup["dec"]).to_numpy(dtype=np.float64, na_value=np.nan)
            ra = np.where(need_coords, np.mod(ra_join, 360.0), ra)
            dec = np.where(need_coords, dec_join, dec)

    if ra_col is None and not np.isfinite(ra).any():
        raise ValueError(
            f"Candidates file {path} has no RA/Dec columns; pass --run DIR containing sources.parquet to join on source_id."
        )

    # Resolve candidate peak time in Gaia-epoch days.
    cand_time = np.full(n, np.nan, dtype=np.float64)
    if time_column is not None:
        if time_column not in df.columns:
            raise ValueError(f"Requested --time-column {time_column!r} not in {list(df.columns)}")
        cand_time = normalize_time_to_gaia_days(df[time_column], col_name=time_column, scale=time_scale)
    else:
        for tcol in ("t0", "time_peak", "time", "mjd_utc", "mjd"):
            if tcol in df.columns:
                cand_time = normalize_time_to_gaia_days(df[tcol], col_name=tcol, scale=time_scale)
                break
        if (~np.isfinite(cand_time)).any() and "peak_epoch" in df.columns and run_dir is not None:
            ep_map = _load_epoch_time_map(run_dir, time_scale=time_scale)
            if ep_map:
                peak_eps = pd.to_numeric(df["peak_epoch"], errors="coerce")
                mapped = np.array(
                    [ep_map.get(int(e), math.nan) if pd.notna(e) else math.nan for e in peak_eps],
                    dtype=np.float64,
                )
                cand_time = np.where(np.isfinite(cand_time), cand_time, mapped)

    if candidate_epoch is not None and math.isfinite(candidate_epoch):
        fallback_t = float(normalize_time_to_gaia_days(np.array([candidate_epoch]), scale=time_scale)[0])
        cand_time = np.where(np.isfinite(cand_time), cand_time, fallback_t)

    # Optional Einstein timescale te (days, matching gaiaphot microlens).
    te_days = np.full(n, np.nan, dtype=np.float64)
    if "te" in df.columns:
        te_raw = parse_float_series(df["te"])
        te_days = np.where(np.isfinite(te_raw) & (te_raw > 0), te_raw, np.nan)

    return df, ra, dec, cand_time, te_days


def _build_mover_tracks_from_points(
    event_ids: Iterable[object],
    times: np.ndarray,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
) -> list[MoverTrack]:
    grouped: dict[str, list[tuple[float, np.ndarray]]] = {}
    xyz_all = radec_to_unit(ra_deg, dec_deg)
    for eid, t, ra, dec, v in zip(event_ids, times, ra_deg, dec_deg, xyz_all):
        if _is_missing_text(eid):
            continue
        if not (math.isfinite(float(t)) and math.isfinite(float(ra)) and math.isfinite(float(dec))):
            continue
        grouped.setdefault(str(eid).strip(), []).append((float(t), v))

    tracks: list[MoverTrack] = []
    for eid in sorted(grouped):
        pts = sorted(grouped[eid], key=lambda item: item[0])
        merged_t: list[float] = []
        merged_v: list[np.ndarray] = []
        for t, v in pts:
            if merged_t and t == merged_t[-1]:
                merged_v[-1] = merged_v[-1] + v
            else:
                merged_t.append(t)
                merged_v.append(v.copy())
        mat = np.vstack(merged_v)
        norms = np.linalg.norm(mat, axis=1, keepdims=True)
        mat = mat / np.where(norms > 0, norms, 1.0)
        tracks.append(MoverTrack(event_id=eid, times=np.asarray(merged_t, dtype=np.float64), xyz=mat))
    return tracks


def load_movers_from_run(run_dir: Path, time_scale: str) -> list[MoverTrack]:
    """Load moving object tracks from a ``diffphot`` run directory."""
    events_path = run_dir / "events.parquet"
    if not events_path.is_file():
        return []
    events = pq.read_table(events_path).to_pandas()
    if events.empty or "kind" not in events.columns or "event_id" not in events.columns:
        return []

    is_moving = events["kind"].astype(str).str.strip().str.lower() == "moving"
    mov_events = events.loc[is_moving]
    if mov_events.empty:
        return []

    moving_ids = {str(e).strip() for e in mov_events["event_id"].tolist() if not _is_missing_text(e)}
    ep_map = _load_epoch_time_map(run_dir, time_scale=time_scale)

    point_ids: list[str] = []
    point_times: list[float] = []
    point_ras: list[float] = []
    point_decs: list[float] = []
    covered_ids: set[str] = set()

    ee_path = run_dir / "event_epochs.parquet"
    if ee_path.is_file():
        ee = pq.read_table(ee_path).to_pandas()
        if not ee.empty and {"event_id", "ra", "dec"}.issubset(ee.columns):
            ee_ids = ee["event_id"].map(lambda v: str(v).strip() if not _is_missing_text(v) else "")
            ee = ee.loc[ee_ids.isin(moving_ids)].copy()
            if not ee.empty:
                ee["_eid"] = ee["event_id"].map(lambda v: str(v).strip())
                ee["_ra"] = parse_ra_series(ee["ra"])
                ee["_dec"] = parse_dec_series(ee["dec"])
                t_arr = np.full(len(ee), np.nan, dtype=np.float64)
                if "time" in ee.columns:
                    t_c = normalize_time_to_gaia_days(ee["time"], col_name="time", scale=time_scale)
                    t_arr = np.where(np.isfinite(t_c), t_c, t_arr)
                if "mjd_utc" in ee.columns:
                    m_c = normalize_time_to_gaia_days(ee["mjd_utc"], col_name="mjd_utc", scale=time_scale)
                    t_arr = np.where(np.isfinite(t_arr), t_arr, m_c)
                if "epoch" in ee.columns and ep_map:
                    eps = pd.to_numeric(ee["epoch"], errors="coerce")
                    mapped = np.array(
                        [ep_map.get(int(e), math.nan) if pd.notna(e) else math.nan for e in eps],
                        dtype=np.float64,
                    )
                    t_arr = np.where(np.isfinite(t_arr), t_arr, mapped)
                ee["_time"] = t_arr

                # Drop off-image (bit 4) and rejected frames (bit 8) when flags exist.
                if "flag" in ee.columns:
                    flags = pd.to_numeric(ee["flag"], errors="coerce").fillna(0).to_numpy(dtype=np.int64)
                    ee = ee.loc[(flags & 12) == 0]

                ee = ee.loc[np.isfinite(ee["_ra"]) & np.isfinite(ee["_dec"]) & np.isfinite(ee["_time"])]
                for eid, grp in ee.groupby("_eid", sort=True):
                    # Prefer observed detections when available so tracks do not over-extrapolate.
                    use = grp
                    if "detected" in grp.columns:
                        det_mask = grp["detected"].fillna(False).astype(bool)
                        if det_mask.any():
                            use = grp.loc[det_mask]
                    covered_ids.add(eid)
                    point_ids.extend([eid] * len(use))
                    point_times.extend(use["_time"].tolist())
                    point_ras.extend(use["_ra"].tolist())
                    point_decs.extend(use["_dec"].tolist())

    # Fall back to single peak-epoch position for any moving event missing from event_epochs.
    if {"ra", "dec", "peak_epoch"}.issubset(mov_events.columns) and ep_map:
        for row in mov_events.itertuples(index=False):
            eid = _clean_text(getattr(row, "event_id", None))
            if eid is None or eid in covered_ids:
                continue
            ep = getattr(row, "peak_epoch", None)
            if pd.isna(ep) or int(ep) not in ep_map:
                continue
            ra_v = parse_ra_scalar(getattr(row, "ra", None))
            dec_v = parse_dec_scalar(getattr(row, "dec", None))
            if math.isfinite(ra_v) and math.isfinite(dec_v):
                point_ids.append(eid)
                point_times.append(ep_map[int(ep)])
                point_ras.append(ra_v)
                point_decs.append(dec_v)

    return _build_mover_tracks_from_points(
        point_ids,
        np.asarray(point_times, dtype=np.float64),
        np.asarray(point_ras, dtype=np.float64),
        np.asarray(point_decs, dtype=np.float64),
    )


def load_movers_from_file(path: Path, time_scale: str) -> list[MoverTrack]:
    """Load standalone moving-object tracks from CSV/TSV/Parquet/FITS."""
    if not path.exists():
        raise FileNotFoundError(f"Movers file not found: {path}")
    df = _read_tabular_file(path)
    if df.empty:
        return []

    id_col = _find_column(df.columns, MOVER_ID_ALIASES)
    ra_col = _find_column(df.columns, COLUMN_ALIASES["ra"])
    dec_col = _find_column(df.columns, COLUMN_ALIASES["dec"])
    time_col = _find_column(df.columns, MOVER_TIME_ALIASES)
    if ra_col is None or dec_col is None or time_col is None:
        raise ValueError(
            f"Movers file {path} requires ra, dec, and time/mjd_utc columns; found: {list(df.columns)}"
        )

    ids = df[id_col].tolist() if id_col is not None else [f"mover_{i}" for i in range(len(df))]
    times = normalize_time_to_gaia_days(df[time_col], col_name=time_col, scale=time_scale)
    ra = parse_ra_series(df[ra_col])
    dec = parse_dec_series(df[dec_col])
    return _build_mover_tracks_from_points(ids, times, ra, dec)


def slerp_unit(v0: np.ndarray, v1: np.ndarray, alpha: float) -> np.ndarray:
    """Spherical linear interpolation between two 3D unit vectors."""
    a = float(np.clip(alpha, 0.0, 1.0))
    dot = float(np.clip(np.dot(v0, v1), -1.0, 1.0))
    omega = math.acos(dot)
    if omega < 1e-6:
        v = (1.0 - a) * v0 + a * v1
        n = float(np.linalg.norm(v))
        return v / n if n > 0 else v0
    so = math.sin(omega)
    w0 = math.sin((1.0 - a) * omega) / so
    w1 = math.sin(a * omega) / so
    v = w0 * v0 + w1 * v1
    n = float(np.linalg.norm(v))
    return v / n if n > 0 else v0


def interpolate_track_unit(track: MoverTrack, t: float, pad_days: float) -> tuple[np.ndarray, float] | None:
    """Return ``(unit_vec, dt_from_span_days)`` if ``t`` lies within ``[t_min - pad, t_max + pad]``."""
    t_min, t_max = track.t_min, track.t_max
    if t < t_min - pad_days or t > t_max + pad_days:
        return None
    if t < t_min:
        return track.xyz[0], t_min - t
    if t > t_max:
        return track.xyz[-1], t - t_max
    if len(track.times) == 1:
        return track.xyz[0], abs(t - t_min)

    idx = int(np.searchsorted(track.times, t, side="right")) - 1
    idx = min(max(idx, 0), len(track.times) - 2)
    t0, t1 = float(track.times[idx]), float(track.times[idx + 1])
    if t1 <= t0:
        return track.xyz[idx], 0.0
    alpha = (t - t0) / (t1 - t0)
    return slerp_unit(track.xyz[idx], track.xyz[idx + 1], alpha), 0.0


def match_known_variables(
    cand_xyz: np.ndarray,
    cand_valid: np.ndarray,
    catalogs: list[tuple[CatalogSpec, pd.DataFrame]],
    radius_arcsec: float,
    target_epoch: float | None,
) -> tuple[dict[str, list], list[dict]]:
    """Cross-match candidates against all loaded variable catalogs; keep closest match per candidate."""
    n = len(cand_xyz)
    best_dist = np.full(n, math.inf, dtype=np.float64)
    best_name: list[str | None] = [None] * n
    best_cat: list[str | None] = [None] * n
    best_type: list[str | None] = [None] * n
    best_period = np.full(n, np.nan, dtype=np.float64)
    best_sep = np.full(n, np.nan, dtype=np.float64)

    chord_lim = float(arcsec_to_chord(radius_arcsec))
    valid_idx = np.flatnonzero(cand_valid)
    q_xyz = cand_xyz[valid_idx] if len(valid_idx) else np.empty((0, 3), dtype=np.float64)

    cat_stats: list[dict] = []
    for spec, df in catalogs:
        n_rows = len(df)
        n_prop = 0
        if n_rows > 0 and len(valid_idx) > 0:
            cat_xyz, n_prop = propagate_unit_vectors(
                df["ra"].to_numpy(dtype=np.float64),
                df["dec"].to_numpy(dtype=np.float64),
                df["pm_ra"].to_numpy(dtype=np.float64),
                df["pm_dec"].to_numpy(dtype=np.float64),
                df["ref_epoch"].to_numpy(dtype=np.float64),
                target_epoch,
            )
            tree = cKDTree(cat_xyz)
            dists, idxs = tree.query(q_xyz, k=1, distance_upper_bound=chord_lim)
            cat_names = df["name"].tolist()
            cat_types = df["var_type"].tolist()
            cat_periods = df["period_d"].to_numpy(dtype=np.float64)
            cat_matches = 0
            for pos, d, j in zip(valid_idx, dists, idxs):
                if not np.isfinite(d) or j >= n_rows:
                    continue
                cat_matches += 1
                cand_key = (float(d), spec.label, str(cat_names[j] or ""))
                cur_d = float(best_dist[pos])
                cur_key = (cur_d, best_cat[pos] or "", best_name[pos] or "")
                if d < cur_d or (d == cur_d and cand_key < cur_key):
                    best_dist[pos] = float(d)
                    best_name[pos] = _clean_text(cat_names[j])
                    best_cat[pos] = spec.label
                    best_type[pos] = _clean_text(cat_types[j])
                    best_period[pos] = float(cat_periods[j])
                    best_sep[pos] = float(chord_to_arcsec(d))
        else:
            cat_matches = 0

        cat_stats.append(
            {
                "label": spec.label,
                "format": spec.fmt,
                "path": str(spec.path),
                "rows": n_rows,
                "proper_motion_propagated": n_prop,
                "matches": cat_matches,
            }
        )

    return (
        {
            "known_var_name": best_name,
            "known_var_catalog": best_cat,
            "known_var_type": best_type,
            "known_var_period_d": best_period,
            "known_var_sep_arcsec": best_sep,
        },
        cat_stats,
    )


def match_moving_objects(
    cand_xyz: np.ndarray,
    cand_valid: np.ndarray,
    cand_time: np.ndarray,
    cand_te_days: np.ndarray,
    movers: list[MoverTrack],
    radius_arcsec: float,
    dt_days: float,
    time_pad_days: float,
) -> dict[str, list | np.ndarray]:
    """Match candidates against moving-object tracks and individual detections."""
    n = len(cand_xyz)
    out_id: list[str | None] = [None] * n
    out_sep = np.full(n, np.nan, dtype=np.float64)
    out_dt = np.full(n, np.nan, dtype=np.float64)

    if not movers or n == 0:
        return {"mover_event_id": out_id, "mover_sep_arcsec": out_sep, "mover_dt_days": out_dt}

    chord_lim = float(arcsec_to_chord(radius_arcsec))
    t_mins = np.array([m.t_min for m in movers], dtype=np.float64)
    t_maxs = np.array([m.t_max for m in movers], dtype=np.float64)

    # Index individual detections for fast spatial+temporal lookup.
    det_xyz_list = [m.xyz for m in movers]
    det_t_list = [m.times for m in movers]
    det_id_list = [[m.event_id] * len(m.times) for m in movers]
    det_xyz = np.vstack(det_xyz_list)
    det_t = np.concatenate(det_t_list)
    det_ids = [eid for sub in det_id_list for eid in sub]
    det_tree = cKDTree(det_xyz)

    for i in range(n):
        if not cand_valid[i] or not math.isfinite(float(cand_time[i])):
            continue
        tc = float(cand_time[i])
        te = float(cand_te_days[i])
        pad_i = max(time_pad_days, 2.0 * te) if (math.isfinite(te) and te > 0.0) else time_pad_days
        c_vec = cand_xyz[i]

        best_key: tuple[float, float, str] | None = None
        best_result: tuple[str, float, float] | None = None

        # 1. Track interpolation across [t_min - pad_i, t_max + pad_i].
        active = np.flatnonzero((tc >= t_mins - pad_i) & (tc <= t_maxs + pad_i))
        for mi in active:
            track = movers[int(mi)]
            interp = interpolate_track_unit(track, tc, pad_i)
            if interp is None:
                continue
            v_interp, dt_span = interp
            chord = float(np.linalg.norm(c_vec - v_interp))
            if chord <= chord_lim:
                sep = float(chord_to_arcsec(chord))
                key = (sep, dt_span, track.event_id)
                if best_key is None or key < best_key:
                    best_key = key
                    best_result = (track.event_id, sep, dt_span)

        # 2. Individual detections within dt_days.
        near_dets = det_tree.query_ball_point(c_vec, r=chord_lim)
        for dj in near_dets:
            dt_det = abs(float(det_t[dj]) - tc)
            if dt_det <= dt_days:
                chord = float(np.linalg.norm(c_vec - det_xyz[dj]))
                sep = float(chord_to_arcsec(chord))
                eid = det_ids[dj]
                key = (sep, dt_det, eid)
                if best_key is None or key < best_key:
                    best_key = key
                    best_result = (eid, sep, dt_det)

        if best_result is not None:
            out_id[i], out_sep[i], out_dt[i] = best_result

    return {"mover_event_id": out_id, "mover_sep_arcsec": out_sep, "mover_dt_days": out_dt}


def _build_statuses(
    var_cols: dict[str, list | np.ndarray],
    mover_cols: dict[str, list | np.ndarray],
) -> tuple[list[str], list[str | None]]:
    n = len(var_cols["known_var_name"])
    statuses: list[str] = []
    reasons: list[str | None] = []
    for i in range(n):
        has_var = var_cols["known_var_catalog"][i] is not None
        has_mov = mover_cols["mover_event_id"][i] is not None
        row_reasons: list[str] = []
        if has_var:
            cat = var_cols["known_var_catalog"][i]
            vtype = var_cols["known_var_type"][i]
            row_reasons.append(f"known_variable:{cat}:{vtype}" if vtype else f"known_variable:{cat}")
        if has_mov:
            row_reasons.append(f"moving_object:{mover_cols['mover_event_id'][i]}")

        if has_var and has_mov:
            statuses.append("known_variable+moving_object")
        elif has_var:
            statuses.append("known_variable")
        elif has_mov:
            statuses.append("moving_object")
        else:
            statuses.append("pass")
        reasons.append(",".join(row_reasons) if row_reasons else None)
    return statuses, reasons


def _write_output(base_df: pd.DataFrame, added: dict[str, list | np.ndarray], out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    suffix = out_path.suffix.lower()
    if suffix in (".parquet", ".pq"):
        table = pa.Table.from_pandas(base_df, preserve_index=False)
        for col in ADDED_COLUMNS:
            vals = added[col]
            if col in ("known_var_period_d", "known_var_sep_arcsec", "mover_sep_arcsec", "mover_dt_days"):
                arr = pa.array(
                    [None if not math.isfinite(float(v)) else float(v) for v in vals],
                    type=pa.float64(),
                )
            else:
                arr = pa.array([None if v is None else str(v) for v in vals], type=pa.string())
            if col in table.column_names:
                table = table.set_column(table.schema.get_field_index(col), col, arr)
            else:
                table = table.append_column(col, arr)
        pq.write_table(table, out_path, compression="zstd")
    elif suffix in (".csv", ".tsv"):
        out_df = base_df.copy()
        for col in ADDED_COLUMNS:
            vals = added[col]
            if col in ("known_var_period_d", "known_var_sep_arcsec", "mover_sep_arcsec", "mover_dt_days"):
                out_df[col] = np.asarray(vals, dtype=np.float64)
            else:
                out_df[col] = pd.Series(["" if v is None else str(v) for v in vals], dtype="object")
        sep = "\t" if suffix == ".tsv" else ","
        out_df.to_csv(out_path, index=False, sep=sep)
    else:
        raise ValueError(f"Unsupported output format for {out_path}; use .parquet, .csv, or .tsv")


def _print_summary(summary: dict) -> None:
    print(f"Candidates: {summary['candidates']} "
          f"(coords: {summary['candidates_with_coords']}, "
          f"time: {summary['candidates_with_time']})")
    print(f"Catalogs loaded: {len(summary['catalogs'])} "
          f"(radius {summary['var_radius_arcsec']:.2f}\")")
    for c in summary["catalogs"]:
        pm_note = f", pm-propagated: {c['proper_motion_propagated']}" if c["proper_motion_propagated"] else ""
        print(f"  - {c['label']} ({c['format']}): {c['rows']} rows, {c['matches']} matches{pm_note}")
    print(
        f"Movers loaded: {summary['movers_loaded']} tracks "
        f"({summary['mover_detections_loaded']} detections; "
        f"radius {summary['mover_radius_arcsec']:.2f}\", "
        f"dt <= {summary['mover_dt_days']:.2f} d, "
        f"pad >= {summary['mover_time_pad_days']:.2f} d)"
    )
    print("Status counts:")
    for status in ("pass", "known_variable", "moving_object", "known_variable+moving_object"):
        print(f"  {status:<28} {summary['counts'][status]}")


def cmd_vet(args: argparse.Namespace) -> int:
    run_dir = Path(args.run) if args.run else None
    cand_df, ra, dec, cand_time, te_days = load_candidates(
        Path(args.candidates),
        run_dir=run_dir,
        time_column=args.time_column,
        candidate_epoch=args.candidate_epoch,
        time_scale=args.time_scale,
    )
    cand_valid = np.isfinite(ra) & np.isfinite(dec)
    cand_xyz = radec_to_unit(np.where(cand_valid, ra, 0.0), np.where(cand_valid, dec, 0.0))

    n_no_time = int((cand_valid & ~np.isfinite(cand_time)).sum())
    if n_no_time > 0:
        print(
            f"Warning: {n_no_time} candidate(s) have no timestamp; skipped time-coincident mover matching for them.",
            file=sys.stderr,
        )

    catalogs: list[tuple[CatalogSpec, pd.DataFrame]] = []
    for raw_spec in args.catalog or []:
        spec = parse_catalog_spec(raw_spec)
        catalogs.append((spec, load_catalog(spec)))

    var_cols, cat_stats = match_known_variables(
        cand_xyz=cand_xyz,
        cand_valid=cand_valid,
        catalogs=catalogs,
        radius_arcsec=args.var_radius_arcsec,
        target_epoch=args.target_epoch,
    )

    movers: list[MoverTrack] = []
    if run_dir is not None:
        movers.extend(load_movers_from_run(run_dir, time_scale=args.time_scale))
    for mover_path in args.movers or []:
        movers.extend(load_movers_from_file(Path(mover_path), time_scale=args.time_scale))

    mover_cols = match_moving_objects(
        cand_xyz=cand_xyz,
        cand_valid=cand_valid,
        cand_time=cand_time,
        cand_te_days=te_days,
        movers=movers,
        radius_arcsec=args.mover_radius_arcsec,
        dt_days=args.mover_dt_days,
        time_pad_days=args.mover_time_pad_days,
    )

    statuses, reasons = _build_statuses(var_cols, mover_cols)
    added: dict[str, list | np.ndarray] = {
        **var_cols,
        **mover_cols,
        "bulge_vet_status": statuses,
        "bulge_vet_reasons": reasons,
    }
    _write_output(cand_df, added, Path(args.out))

    counts = {
        s: statuses.count(s)
        for s in ("pass", "known_variable", "moving_object", "known_variable+moving_object")
    }
    summary = {
        "candidates": int(len(cand_df)),
        "candidates_with_coords": int(cand_valid.sum()),
        "candidates_with_time": int(np.isfinite(cand_time).sum()),
        "candidates_without_time": n_no_time,
        "var_radius_arcsec": float(args.var_radius_arcsec),
        "mover_radius_arcsec": float(args.mover_radius_arcsec),
        "mover_dt_days": float(args.mover_dt_days),
        "mover_time_pad_days": float(args.mover_time_pad_days),
        "target_epoch": float(args.target_epoch) if args.target_epoch is not None else None,
        "catalogs": cat_stats,
        "movers_loaded": len(movers),
        "mover_detections_loaded": int(sum(len(m.times) for m in movers)),
        "counts": counts,
        "output": str(args.out),
    }
    if args.summary_json:
        sp = Path(args.summary_json)
        sp.parent.mkdir(parents=True, exist_ok=True)
        sp.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    _print_summary(summary)
    return 0


def _download_file(url: str, dest: Path, force: bool = False, timeout: int = 120) -> str:
    """Download a whole remote file atomically; never passes candidate coordinates."""
    if dest.exists() and not force:
        return "cached"
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "astro-research-bulge-vet/1.0"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                with open(part, "wb") as fh:
                    while True:
                        chunk = resp.read(1 << 16)
                        if not chunk:
                            break
                        fh.write(chunk)
            os.replace(part, dest)
            return "downloaded"
        except urllib.error.HTTPError as exc:
            if part.exists():
                part.unlink()
            if exc.code == 404:
                raise
            if attempt == 2:
                raise
            time.sleep(2**attempt)
        except (urllib.error.URLError, TimeoutError, OSError):
            if part.exists():
                part.unlink()
            if attempt == 2:
                raise
            time.sleep(2**attempt)
    return "downloaded"


def _vizier_whole_table_url(source: str) -> str:
    qs = urllib.parse.urlencode({"-source": source, "-out.max": "unlimited"})
    return f"{VIZIER_TSV_URL}?{qs}"


def cmd_fetch(args: argparse.Namespace) -> int:
    """Download whole variable-star catalogs locally for offline vetting.

    Follows the privacy convention in ``python/roman_movers.py``: only whole public
    catalogs are fetched so no candidate coordinates ever leave the machine.
    """
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    requested = ["ogle", "vsx", "vivace"] if args.source == "all" else [args.source]
    catalog_flags: list[str] = []
    any_ok = False
    any_err = False

    if "ogle" in requested:
        collections = [c.strip() for c in args.ogle_collections.split(",") if c.strip()]
        for col in collections:
            base = f"{OGLE_BLG_BASE_URL}/{col}"
            ident_dest = out_dir / "ogle" / col / "ident.dat"
            try:
                status = _download_file(f"{base}/ident.dat", ident_dest, force=args.force, timeout=args.timeout)
                print(f"[ogle/{col}] ident.dat: {status} -> {ident_dest}")
                catalog_flags.append(f"--catalog {ident_dest}:ogle:ogle_{col}")
                any_ok = True
            except (urllib.error.URLError, TimeoutError, OSError) as exc:
                print(f"[ogle/{col}] failed to fetch ident.dat from {base}/ident.dat: {exc}", file=sys.stderr)
                any_err = True
                continue
            for comp in OGLE_COMPANION_FILES.get(col, (f"{col}.dat",)):
                comp_dest = out_dir / "ogle" / col / comp
                try:
                    cstatus = _download_file(f"{base}/{comp}", comp_dest, force=args.force, timeout=args.timeout)
                    print(f"[ogle/{col}] {comp}: {cstatus} -> {comp_dest}")
                except urllib.error.HTTPError as exc:
                    if exc.code == 404:
                        print(f"[ogle/{col}] optional companion {comp}: not present (404)")
                    else:
                        print(f"[ogle/{col}] optional companion {comp} failed: {exc}", file=sys.stderr)
                except (urllib.error.URLError, TimeoutError, OSError) as exc:
                    print(f"[ogle/{col}] optional companion {comp} failed: {exc}", file=sys.stderr)

    if "vsx" in requested:
        url = args.vsx_url or _vizier_whole_table_url(args.vsx_source)
        dest = out_dir / "vsx" / "vsx.tsv"
        try:
            status = _download_file(url, dest, force=args.force, timeout=args.timeout)
            print(f"[vsx] {status} -> {dest}")
            catalog_flags.append(f"--catalog {dest}:vsx")
            any_ok = True
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            print(f"[vsx] failed to fetch whole catalog from {url}: {exc}", file=sys.stderr)
            any_err = True

    if "vivace" in requested:
        url = args.vivace_url or _vizier_whole_table_url(args.vivace_source)
        dest = out_dir / "vivace" / "vivace.tsv"
        try:
            status = _download_file(url, dest, force=args.force, timeout=args.timeout)
            print(f"[vivace] {status} -> {dest}")
            catalog_flags.append(f"--catalog {dest}:vivace")
            any_ok = True
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            print(
                f"[vivace] failed to fetch whole catalog from {url}: {exc} "
                "(override with --vivace-source or --vivace-url if mirror differs)",
                file=sys.stderr,
            )
            any_err = True

    if catalog_flags:
        print("\nUse with vet:")
        print("  " + " \\\n  ".join(catalog_flags))

    if any_err and not any_ok:
        return 1
    return 0 if not any_err else 2


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    sub = parser.add_subparsers(dest="cmd", required=True)

    vet = sub.add_parser("vet", help="Cross-match candidates against known variable catalogs and movers.")
    vet.add_argument("--candidates", required=True, help="Candidate table (lenses.parquet, events.parquet, CSV/TSV).")
    vet.add_argument("--run", help="diffphot run directory (for sources.parquet, images.parquet, and moving events).")
    vet.add_argument(
        "--catalog",
        action="append",
        default=[],
        metavar="PATH[:FORMAT[:LABEL]]",
        help="Known variable star catalog (repeatable). Formats: ogle, vvv, vivace, vsx, generic, auto.",
    )
    vet.add_argument(
        "--movers",
        action="append",
        default=[],
        help="Standalone moving-object detections table (event_id/mover_id, ra, dec, time/mjd_utc). Repeatable.",
    )
    vet.add_argument(
        "--var-radius-arcsec",
        type=float,
        default=DEFAULT_VAR_RADIUS_ARCSEC,
        help=f"Match radius for known variable stars in arcsec (default: {DEFAULT_VAR_RADIUS_ARCSEC}).",
    )
    vet.add_argument(
        "--mover-radius-arcsec",
        type=float,
        default=DEFAULT_MOVER_RADIUS_ARCSEC,
        help=f"Spatial match radius for moving objects in arcsec (default: {DEFAULT_MOVER_RADIUS_ARCSEC}).",
    )
    vet.add_argument(
        "--mover-dt-days",
        type=float,
        default=DEFAULT_MOVER_DT_DAYS,
        help=f"Max |t_cand - t_det| for direct moving detection match in days (default: {DEFAULT_MOVER_DT_DAYS}).",
    )
    vet.add_argument(
        "--mover-time-pad-days",
        type=float,
        default=DEFAULT_MOVER_TIME_PAD_DAYS,
        help=(
            f"Endpoint padding around mover [t_min, t_max] in days (default: {DEFAULT_MOVER_TIME_PAD_DAYS}). "
            "When candidate te (days) is present, pad = max(mover_time_pad_days, 2 * te)."
        ),
    )
    vet.add_argument(
        "--target-epoch",
        type=float,
        default=None,
        help="Target Julian year (e.g. 2027.2) for catalog proper-motion propagation.",
    )
    vet.add_argument("--time-column", default=None, help="Explicit candidate peak time column name.")
    vet.add_argument(
        "--candidate-epoch",
        type=float,
        default=None,
        help="Fallback scalar candidate timestamp (Gaia-epoch days or MJD) when missing from table.",
    )
    vet.add_argument(
        "--time-scale",
        choices=("auto", "gaia", "mjd", "jd"),
        default="auto",
        help="Input time scale (default: auto-detect Gaia-epoch days vs MJD vs JD).",
    )
    vet.add_argument("--out", required=True, help="Output enriched table path (.parquet, .csv, or .tsv).")
    vet.add_argument("--summary-json", default=None, help="Optional path to write JSON summary counts.")

    fetch = sub.add_parser("fetch", help="Download whole public variable-star catalogs locally.")
    fetch.add_argument("--out", required=True, help="Local cache directory for downloaded catalogs.")
    fetch.add_argument(
        "--source",
        choices=("ogle", "vsx", "vivace", "all"),
        default="ogle",
        help="Which whole catalog source to fetch (default: ogle).",
    )
    fetch.add_argument(
        "--ogle-collections",
        default=",".join(OGLE_DEFAULT_COLLECTIONS),
        help=f"Comma-separated OGLE-IV bulge collections (default: {','.join(OGLE_DEFAULT_COLLECTIONS)}).",
    )
    fetch.add_argument("--vsx-source", default=DEFAULT_VSX_SOURCE, help=f"VizieR table ID for VSX (default: {DEFAULT_VSX_SOURCE}).")
    fetch.add_argument("--vsx-url", default=None, help="Override whole-table URL for VSX.")
    fetch.add_argument(
        "--vivace-source",
        default=DEFAULT_VIVACE_SOURCE,
        help=f"VizieR table ID for VIVACE (default: {DEFAULT_VIVACE_SOURCE}).",
    )
    fetch.add_argument("--vivace-url", default=None, help="Override whole-table URL for VIVACE.")
    fetch.add_argument("--force", action="store_true", help="Re-download even if cached locally.")
    fetch.add_argument("--timeout", type=int, default=120, help="HTTP timeout in seconds (default: 120).")

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.cmd == "vet":
        return cmd_vet(args)
    if args.cmd == "fetch":
        return cmd_fetch(args)
    parser.error(f"Unknown subcommand: {args.cmd}")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
