"""Find events of a diffphot run that are subtraction residuals: a star that was subtracted a little off its place
leaves a bright and a dark blob side by side, where a real change leaves one blob.

    python diffphot_residuals.py RUN [--limit 0.5]

Prints the opposite light within 2.2 aperture radii, as a share of the main light: the median over the seven strongest detections of each event.
"""
import argparse

import numpy as np
import pyarrow.parquet as pq
from astropy.io import fits


def opposite_share(image, x, y, r_ap, sign):
    yy, xx = np.indices(image.shape)
    r = np.hypot(xx - x, yy - y)
    far = image[(r > 3 * r_ap) & np.isfinite(image)]
    v = (image - (np.median(far) if far.size > 20 else 0))[(r < 2.2 * r_ap) & np.isfinite(image)] * sign
    return -v[v < 0].sum() / max(v[v > 0].sum(), 1e-9)


p = argparse.ArgumentParser()
p.add_argument("run")
p.add_argument("--limit", type=float, default=0.5)
a = p.parse_args()
epochs = pq.read_table(f"{a.run}/event_epochs.parquet").to_pylist()
strongest = {}
for e in sorted((e for e in epochs if e["detected"] and e["plane"] is not None), key=lambda e: -abs(e["flux"]) / e["flux_err"]):
    strongest.setdefault(e["event_id"], []).append(e)
share = {}
for event in pq.read_table(f"{a.run}/events.parquet").to_pylist():
    if event["kind"] == "moving" or event["event_id"] not in strongest:
        continue
    with fits.open(f"{a.run}/{event['cutout_path']}") as f:
        d = f["DIFF"]
        x0, y0 = (d.header.get(k, f[0].header.get(k)) for k in ("X0", "Y0"))
        share[event["event_id"]] = np.median([
            opposite_share(d.data[e["plane"]].astype(float), e["x"] - x0, e["y"] - y0, e["r_ap"], np.sign(e["flux"]))
            for e in strongest[event["event_id"]][:7]])
v = np.array(list(share.values()))
print(f"{len(v)} fixed events, opposite light: median {np.median(v):.2f}, 95th percentile {np.percentile(v, 95):.2f}")
for k, s in sorted(share.items(), key=lambda x: -x[1]):
    if s > a.limit:
        print(f"  {k}  {s:.2f}  likely residual")
