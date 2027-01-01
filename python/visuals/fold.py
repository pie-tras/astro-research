"""The animation of a star that repeats, seen on several nights: the image, what changed, and every night laid over one cycle."""
import re

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter

import cut
from blink import animate, when
from spec import slug
from style import FAINT, FIND, INK, NIGHT_RGB, SOFT, save

WIDE, PIXELS = 3.6, 66  # arcsec, and half a Roman pixel for each of ours
COLORS = (INK, *("#%02x%02x%02x" % c for c in NIGHT_RGB))


def phases(t, y, period, bins=40):
    """A function from time to phase that puts the deepest minimum at 0.25."""
    p = t / period % 1
    near = lambda c: abs((p - c + 0.5) % 1 - 0.5) < 0.04
    low = min(np.arange(bins) / bins, key=lambda c: y[near(c)].mean() if near(c).sum() > 2 else np.inf)
    return lambda s: (np.asarray(s) / period - low + 0.25) % 1


def level(c, period, harmonics):
    """The brightness with one level for every visit. A visit that saw little but the dip has a low average, which would lift it above the others."""
    visits = list(dict.fromkeys(c.sort_values("t_bary", ascending=False).visit))
    a = 2 * np.pi * c.t_bary.values / period
    own = np.column_stack([c.visit == v for v in visits]).astype(float)
    waves = [f(k * a) for k in range(1, harmonics + 1) for f in (np.cos, np.sin)]
    fit = np.linalg.lstsq(np.column_stack([own, *waves]), c.rel_flux_pct.values, rcond=None)[0][: len(visits)]
    return c.assign(rel_flux_pct=c.rel_flux_pct - own @ (fit - fit[0]))


def run(spec, work, out, skydex, threads=8):
    src = spec.source
    stars, light, e = spec.renamed(src["stars"]).set_index("source_id"), spec.renamed(src["photometry"]), spec.table(src["exposures"])
    e = e.iloc[np.unique(np.linspace(0, len(e) - 1, src.get("frames", 60)).round().astype(int))]
    names = [n.removesuffix("_cal.asdf") for n in e.name]
    # Every detector takes the same exposures, so one table does for stars on several of them.
    on = lambda i: [re.sub(r"wfi\d\d", stars[src["detector"]][i], n) for n in names] if "detector" in src else names
    store = work / "cuts"
    store.mkdir(parents=True, exist_ok=True)
    files, todo = {}, {}
    for i in spec.ids:
        grid = cut.Still(stars.ra_deg[i], stars.dec_deg[i], WIDE, PIXELS)
        files[i] = [store / f"{n}-{i}-{WIDE}-{PIXELS}.npy" for n in on(i)]
        for n, f in zip(on(i), files[i]):
            if not f.exists():
                todo.setdefault(n, []).append((grid, f))
    print(f"{len(spec.ids)} stars, {len(names)} frames each, {len(todo)} images to fetch", flush=True)
    cut.gather(todo, threads)

    for i in spec.ids:
        name, period = spec.labels[i], stars.period_d[i]
        c = light[light.source_id == i]
        if "level" in src:
            fitted, waves = (stars[k][i] for k in src["level"])
            c = level(c, fitted, int(waves))
        phase = phases(c.t_bary.values, c.rel_flux_pct.values, period)
        cube = np.stack([np.load(f) for f in files[i]])
        cube -= np.nanmedian(cube, axis=(1, 2), keepdims=True)
        cube = gaussian_filter(np.nan_to_num(cube), (0, 0.8, 0.8))
        # The contrast suits the star itself, which its neighbors would hide.
        core, middle = (slice(PIXELS // 2 - k, PIXELS // 2 + k) for k in (5, 2))
        # A change larger than the whole star is not the star's: at some pointings a bright neighbor's glare lands on it.
        usual = np.median(cube, 0)
        good = abs(cube - usual)[:, core, core].max((1, 2)) < usual[middle, middle].max()
        cube, seen = cube[good], e[good]
        diff = cube - cube.mean(0)
        top, d = 1.6 * np.percentile(cube.max(0)[core, core], 98), 1.1 * np.percentile(abs(diff[:, core, core]), 99.5)
        see = lambda f: np.arcsinh(np.clip(f / top, 0, 1) * 4) / np.arcsinh(4)

        def curve(ax):
            for (visit, label), color in zip(src["visits"].items(), COLORS):
                v = c[c.visit == visit]
                few = len(v) < 30
                ax.plot(phase(v.t_bary) * period * 24, 1 + v.rel_flux_pct / 100, "o", c=color, ms=7 if few else 3.5, mew=0, label=label, zorder=3 if few else 2)
            ax.set(xlabel=f"Hours within one cycle of {period * 24:.1f} hours", ylabel="Brightness", xlim=(0, period * 24))
            ax.grid(color=FAINT, lw=0.5)
            ax.tick_params(length=0)
            for side in ax.spines.values():
                side.set_visible(False)

        fig = plt.figure(figsize=(9, 4.4))
        ax = fig.add_axes([0.09, 0.15, 0.88, 0.65])
        curve(ax)
        fig.text(0.09, 0.94, name, fontsize=12, weight="bold")
        fig.legend(*ax.get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.08, 0.92), ncols=3, frameon=False, fontsize=10, handletextpad=0.2, columnspacing=1.5)
        save(fig, out, f"curve-{slug(name)}", skydex)

        fig = plt.figure(figsize=(9, 7.4), dpi=110)
        a, b, g = fig.add_axes([0.03, 0.42, 0.45, 0.5]), fig.add_axes([0.52, 0.42, 0.45, 0.5]), fig.add_axes([0.1, 0.08, 0.87, 0.27])
        ia = a.imshow(cube[0] * 0, cmap="gray", vmin=0, vmax=1, origin="lower")
        ib = b.imshow(cube[0] * 0, cmap="gray", vmin=-d, vmax=d, origin="lower")
        a.set_title("Image. The star is in the circle", fontsize=11, color=SOFT, loc="left")
        b.set_title("Difference from the average: black is fainter", fontsize=11, color=SOFT, loc="left")
        for x in (a, b):
            x.axis("off")
            x.plot(PIXELS / 2 - 0.5, PIXELS / 2 - 0.5, "o", ms=44, mfc="none", mec=FIND, mew=1.2)
        curve(g)
        mark = g.axvline(0, color=FIND, lw=2, zorder=4)
        text = fig.text(0.03, 0.965, "", fontsize=12, weight="bold", va="center")
        frames = []
        # In the order of the cycle, so that the star fades and recovers once.
        for k in np.argsort(phase(seen.time.values)):
            ia.set_data(see(cube[k]))
            ib.set_data(np.nan_to_num(diff[k]))
            mark.set_xdata([phase(seen.time.values[k]) * period * 24] * 2)
            text.set_text(f"{name}   {when(seen.mjd_utc.values[k])}")
            fig.canvas.draw()
            frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()))
        plt.close(fig)
        animate(frames, [220] * (len(frames) - 1) + [900], out / f"blink-{slug(name)}.gif")
        print(f"{name}: {len(frames)} frames", flush=True)
