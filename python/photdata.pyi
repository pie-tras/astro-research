"""Type stubs for the compiled `photdata` PyO3 extension module."""

from typing import Any

import numpy as np
from numpy.typing import NDArray

def pairs(
    ra1: NDArray[np.float64],
    dec1: NDArray[np.float64],
    ra2: NDArray[np.float64],
    dec2: NDArray[np.float64],
    radius: float,
) -> tuple[NDArray[np.uint32], NDArray[np.uint32], NDArray[np.float64]]: ...

def matched(
    ra1: NDArray[np.float64],
    dec1: NDArray[np.float64],
    epoch1: NDArray[np.float64],
    pm_ra1: NDArray[np.float64],
    pm_dec1: NDArray[np.float64],
    flux1: NDArray[np.float64],
    ra2: NDArray[np.float64],
    dec2: NDArray[np.float64],
    epoch2: NDArray[np.float64],
    radius: float = 1.5,
    accept: float = 0.5,
    blend: float = 0.6,
) -> dict[str, Any]: ...

def propagate(
    ra: NDArray[np.float64],
    dec: NDArray[np.float64],
    pm_ra: NDArray[np.float64],
    pm_dec: NDArray[np.float64],
    years: float,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...

def healpix29(
    ra: NDArray[np.float64],
    dec: NDArray[np.float64],
) -> NDArray[np.int64]: ...

def tcb_to_tdb(
    t: NDArray[np.float64],
) -> NDArray[np.float64]: ...

def heliocentric_to_tdb(
    hmjd: NDArray[np.float64],
    ra: float,
    dec: float,
) -> NDArray[np.float64]: ...

def heliocentric_to_utc(
    hmjd: NDArray[np.float64],
    ra: float,
    dec: float,
) -> NDArray[np.float64]: ...

def read_ztf(
    path: str,
    min_points: int = 1,
) -> dict[str, NDArray[Any]]: ...
