#!/usr/bin/env python3
"""Recompute the held-out image test from images.csv. Needs numpy and pandas.

For each object: the images that the search did not use, the signal-to-noise at the place
the fitted path predicts, and at blank places beside it in the same images. The control
draws one blank place per image 5,000 times and keeps the highest median.
"""
from pathlib import Path
import numpy as np
import pandas as pd

t = pd.read_csv(Path(__file__).with_name("images.csv"))
rng = np.random.default_rng(0)
print(f"{'object':8} {'unused':>6} {'above 3':>7} {'median':>7} {'highest blank median':>21}")
for name, g in t[~t.linked].groupby("object"):
    o, blank = g[g.place == "object"], g[g.place == "beside"].groupby("image").snr.apply(np.array)
    draws = [blank[i] for i in o.image if i in blank.index]
    top = max(np.median([rng.choice(b) for b in draws]) for _ in range(5000))
    print(f"{name:8} {len(o):6d} {(o.snr > 3).sum():7d} {o.snr.median():7.1f} {top:21.1f}")
