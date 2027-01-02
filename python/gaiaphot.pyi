"""Type stubs for the compiled `gaiaphot` PyO3 extension module."""

from typing import Any, Literal

import numpy as np
from numpy.typing import NDArray

def flux_to_mag(
    flux: NDArray[np.float64],
    err: NDArray[np.float64],
    zero_point: float,
    parallel: bool = True,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...

def sigma_clipped_stats(
    data: NDArray[np.float64],
    sigma: float = 3.0,
    maxiters: int = 5,
    parallel: bool = True,
) -> tuple[
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
]: ...

def lombscargle(
    t: NDArray[np.float64],
    y: NDArray[np.float64],
    dy: NDArray[np.float64],
    f0: float,
    df: float,
    n: int,
    parallel: bool = True,
) -> NDArray[np.float64]: ...

def fap_baluev(
    power: float,
    fmax: float,
    t: NDArray[np.float64],
    dy: NDArray[np.float64],
) -> float: ...

def ls_grid(
    t: NDArray[np.float64],
    fmax: float,
    samples_per_peak: float = 5.0,
) -> tuple[float, float, int]: ...

def box_least_squares(
    t: NDArray[np.float64],
    y: NDArray[np.float64],
    dy: NDArray[np.float64],
    periods: NDArray[np.float64],
    durations: NDArray[np.float64],
    oversample: int = 10,
    objective: Literal["likelihood", "snr"] = "likelihood",
    keep_last_bin: bool = False,
    parallel: bool = True,
    wrap: bool = False,
) -> list[NDArray[np.float64]]: ...

def fast_fold(
    t: NDArray[np.float64],
    y: NDArray[np.float64],
    dy: NDArray[np.float64],
    period_min: float,
    period_max: float,
    durations: NDArray[np.float64],
    dt: float | None = None,
    refine_top: int = 5,
    parallel: bool = True,
) -> dict[str, NDArray[np.float64] | float]: ...

def summarize(
    t: NDArray[np.float64],
    flux: NDArray[np.float64],
    err: NDArray[np.float64],
    offsets: NDArray[np.int64],
    zero_point: float,
    fmax: float,
    samples_per_peak: float = 5.0,
) -> list[NDArray[np.float64]]: ...

def single_events(
    flux: NDArray[np.float64],
    err: NDArray[np.float64],
    groups: NDArray[np.int64],
    sources: NDArray[np.int64],
    max_width: int = 3,
    side: int = 0,
    min_outside: int = 4,
    threshold: float = 7.0,
    scale_errors: bool = True,
    parallel: bool = True,
) -> tuple[list[NDArray[np.float64]], NDArray[np.float64]]: ...

def lens_magnification(
    u: NDArray[np.float64],
    rho: float,
    gamma: float = 0.0,
    parallel: bool = True,
) -> NDArray[np.float64]: ...

def microlens(
    t: NDArray[np.float64],
    flux: NDArray[np.float64],
    err: NDArray[np.float64],
    bands: NDArray[np.int64],
    stars: NDArray[np.int64],
    gamma: float = 0.0,
    parallel: bool = True,
    difference_flux: bool = False,
) -> list[dict[str, Any] | None]: ...

def vetted_events(
    offsets: NDArray[np.int64],
    time: NDArray[np.float64],
    flux: NDArray[np.float64],
    err: NDArray[np.float64],
    bp: NDArray[np.float64],
    bp_err: NDArray[np.float64],
    rp: NDArray[np.float64],
    rp_err: NDArray[np.float64],
    n_ccd: NDArray[np.int32],
    window: NDArray[np.int32],
    transit: NDArray[np.int64],
    gap: float,
    max_width: int,
    side: int,
    threshold: float,
) -> dict[str, NDArray[np.float64]]: ...

def separation(
    ra0: float,
    dec0: float,
    ra: NDArray[np.float64],
    dec: NDArray[np.float64],
) -> NDArray[np.float64]: ...
