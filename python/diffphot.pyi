"""Type stubs for the compiled `diffphot` PyO3 extension module."""

from collections.abc import Sequence
import os
from typing import Literal

import numpy as np
from numpy.typing import NDArray

def photometry(
    data: NDArray[np.float32],
    sigma: NDArray[np.float32],
    x: NDArray[np.float64],
    y: NDArray[np.float64],
    r_ap: float,
    r_in: float,
    r_out: float,
    threads: int,
) -> tuple[
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.int32],
]: ...

def psf_photometry(
    data: NDArray[np.float32],
    sigma: NDArray[np.float32],
    epsf: NDArray[np.float32],
    oversample: int,
    x: NDArray[np.float64],
    y: NDArray[np.float64],
    fit_radius: float,
    group_radius: float,
    bg_mode: Literal["zero", "joint", "annulus"],
    bg_inner: float,
    bg_outer: float,
    fit_centroids: bool,
    box_half: int | None,
    threads: int,
) -> tuple[
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.int32],
    NDArray[np.int32],
]: ...

def build_epsf(
    data: NDArray[np.float32],
    sigma: NDArray[np.float32],
    x: NDArray[np.float64],
    y: NDArray[np.float64],
    fwhm: float,
    gx: int,
    gy: int,
    half_size: int,
    oversample: int,
    threads: int,
) -> NDArray[np.float32]: ...

def read_roman(
    path: str | os.PathLike[str],
    threads: int,
) -> tuple[NDArray[np.float32], NDArray[np.float32]]: ...

def pixel_to_sky(
    path: str | os.PathLike[str],
    fits: bool,
    x: NDArray[np.float64],
    y: NDArray[np.float64],
) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...

def regrid(
    source: str | os.PathLike[str],
    target: str | os.PathLike[str],
    threads: int,
) -> NDArray[np.float32]: ...

def snr_map(
    data: NDArray[np.float32],
    sigma: NDArray[np.float32],
    fwhm: float,
    threads: int,
) -> NDArray[np.float32]: ...

def background_mesh(
    data: NDArray[np.float32],
    cell: int,
    threads: int,
) -> NDArray[np.float32]: ...

def phase_model(
    stack: NDArray[np.float32],
    sigma: NDArray[np.float32],
    fx: NDArray[np.float64],
    fy: NDArray[np.float64],
    degree: int,
    threads: int,
) -> tuple[NDArray[np.float32], NDArray[np.float32]]: ...

def match_and_subtract(
    data: NDArray[np.float32],
    sigma: NDArray[np.float32],
    reference: NDArray[np.float32],
    x: Sequence[int],
    y: Sequence[int],
    half: int,
    stamp: int,
    degree: int,
    threads: int,
) -> tuple[NDArray[np.float32], NDArray[np.float64], float, tuple[int, int]]: ...

def barycentric(
    mjd_utc: float,
    ra: float,
    dec: float,
) -> float: ...
