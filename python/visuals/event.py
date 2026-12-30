"""The animation of a star that changed, from a diffphot run: the image, the difference and the light curve, in step."""
import json

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from PIL import Image

from blink import animate, when
from spec import slug
from style import FAINT, FIND, INK, SOFT, save, small_webp


def scale(cube):
    low, high = np.nanpercentile(cube, [3, 99.6])
    f = lambda s: np.arcsinh((s - low) / (high - low) * 8) / np.arcsinh(8)
    return lambda s: np.where(np.isfinite(s), np.clip(f(s), 0, 1), 0.1)


def north_up(s, header):
    """Turned and mirrored to the nearest quarter so that north is up and east left. Row 0 is the south edge."""
    cd = np.array([[header.get("CD1_1", header.get("PC1_1", -1)), header.get("CD1_2", header.get("PC1_2", 0))],
                   [header.get("CD2_1", header.get("PC2_1", 0)), header.get("CD2_2", header.get("PC2_2", 1))]])
    to_pixel = np.linalg.inv(cd)
    north, east = to_pixel[:, 1], to_pixel[:, 0]
    if abs(north[0]) > abs(north[1]):
        s, north, east = np.swapaxes(s, -1, -2), north[::-1], east[::-1]
    if north[1] < 0:
        s = s[..., ::-1, :]
    if east[0] > 0:
        s = s[..., ::-1]
    return s


def light_curve(ax, c, unit):
    good = c[c.flag == 0]
    rel = good.rel_flux.notna().any()
    y, dy = (good.rel_flux, good.rel_flux_err) if rel else (good.flux, good.flux_err)
    t = good.mjd_utc - good.mjd_utc.iloc[0]
    ax.errorbar(t, y, dy, fmt="o", c=INK, ms=3.5, lw=0.8, mew=0)
    ax.set_xlabel(f"Days since {when(good.mjd_utc.iloc[0])}")
    ax.set_ylabel("Brightness, 1 = reference" if rel else f"Flux difference ({unit})")
    ax.grid(color=FAINT, lw=0.5)
    ax.tick_params(length=0)
    for side in ax.spines.values():
        side.set_visible(False)
    return dict(zip(good.epoch, zip(t, y)))


def run(spec, out, skydex):
    most = spec.source.get("frames", 60)
    run_dir = spec.source["run"]
    events, epochs = spec.table(f"{run_dir}/events.parquet").set_index("event_id"), spec.table(f"{run_dir}/event_epochs.parquet")
    cards = {}
    for i in spec.ids:
        name, c = spec.labels[i], epochs[epochs.event_id == i].sort_values("epoch")
        if events.kind[i] == "moving":
            raise ValueError(f"{name} moves: describe it as a mover")
        with fits.open(spec.file(f"{run_dir}/{events.cutout_path[i]}")) as f:
            h = f["SCI"].header
            sci, diff = north_up(f["SCI"].data.astype("f4"), h), north_up(f["DIFF"].data.astype("f4"), h)
            pixel = np.sqrt(abs(h.get("CD1_1", 0) * h.get("CD2_2", 0) - h.get("CD1_2", 0) * h.get("CD2_1", 0))) * 3600
        fig = plt.figure(figsize=(9, 4))
        points = light_curve(fig.add_axes([0.09, 0.16, 0.88, 0.72]), c, "µJy")
        fig.text(0.09, 0.93, name, fontsize=12, weight="bold")
        save(fig, out, f"curve-{slug(name)}", skydex)

        c = c[(c.flag == 0) & c.plane.notna()]
        c = c.iloc[np.unique(np.linspace(0, len(c) - 1, min(len(c), most)).round().astype(int))]
        see, d = scale(sci), np.nanpercentile(abs(diff[c.plane.astype(int)]), 99.7)
        fig = plt.figure(figsize=(9, 7.4), dpi=110)
        a, b, g = fig.add_axes([0.03, 0.42, 0.45, 0.5]), fig.add_axes([0.52, 0.42, 0.45, 0.5]), fig.add_axes([0.1, 0.08, 0.87, 0.27])
        ia = a.imshow(sci[0] * 0, cmap="gray", vmin=0, vmax=1, origin="lower")
        ib = b.imshow(sci[0] * 0, cmap="gray", vmin=-d, vmax=d, origin="lower")
        a.set_title("Image", fontsize=11, color=SOFT, loc="left")
        b.set_title("Difference from the reference: white is brighter", fontsize=11, color=SOFT, loc="left")
        for x in (a, b):
            x.axis("off")
        light_curve(g, epochs[epochs.event_id == i].sort_values("epoch"), "µJy")
        mark, = g.plot([], [], "o", ms=11, mfc="none", mec=FIND, mew=2.2)
        text = fig.text(0.03, 0.965, "", fontsize=12, weight="bold", va="center")
        frames = []
        for t in c.itertuples():
            ia.set_data(see(sci[int(t.plane)]))
            ib.set_data(np.nan_to_num(diff[int(t.plane)]))
            mark.set_data(*[[v] for v in points[t.epoch]])
            text.set_text(f"{name}   {when(t.mjd_utc)}")
            fig.canvas.draw()
            frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()))
        plt.close(fig)
        animate(frames, [180] * (len(frames) - 1) + [1200], out / f"blink-{slug(name)}.gif")

        value = c.rel_flux if c.rel_flux.notna().any() else c.flux
        listed = []
        for k, t in enumerate(c.loc[sorted([value.idxmin(), value.idxmax()])].itertuples(), 1):
            im = Image.fromarray((see(sci[int(t.plane)]) * 255).astype("u1")[::-1]).resize((512, 512), Image.BICUBIC).convert("RGB")
            f = skydex / f"{slug(name)}-epoch{k}.webp"
            small_webp(im, f)
            listed.append({"src": f.name, "label": f"{name} · {when(t.mjd_utc)}, {'faintest' if t.Index == value.idxmin() else 'brightest'}"})
        cards[name] = {"fov_arcsec": round(float(pixel * sci.shape[-1]), 2), "north": "up to the nearest quarter turn", "cutouts": listed}
        print(f"{name}: {len(frames)} frames", flush=True)
    (skydex / "cutouts.json").write_text(json.dumps(cards, indent=1, ensure_ascii=False) + "\n")
