"""Animations of a mover, and stills for Skydex. The sky stays still and the object moves."""
import json
import shutil
import subprocess
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter, shift

from cut import PX, VISIT, snr
from spec import slug
from style import FIND_RGB, NIGHT_RGB, font, small_webp

WHITE = (255, 255, 255)


def when(mjd):
    return (pd.Timestamp("1858-11-17") + pd.Timedelta(days=mjd)).round("min").strftime("%d %b %Y %H:%M UTC")


def smooth(s, width=1.2):
    """Slightly smoothed, in units of the noise. Missing pixels stay missing."""
    bad = ~np.isfinite(s)
    if bad.all():
        return s
    s = s - np.nanmedian(s)
    s = s / (1.4826 * np.nanmedian(abs(s)))
    s[bad] = 0
    g = gaussian_filter(s, width)
    g /= 1.4826 * np.median(abs(g[~bad]))
    g[bad] = np.nan
    return g


def gray(s, high=14):
    v = np.arcsinh(np.clip(s, -2, 400) / 3)
    low = np.arcsinh(-1.2 / 3)
    v = (v - low) / (np.arcsinh(high / 3) - low)
    # Row 0 is the south edge, and pictures start at the top.
    return Image.fromarray(np.where(np.isfinite(v), np.clip(v, 0, 1) * 255, 35).astype("u1")[::-1])


def moved(s, d):
    """Shifted, with the missing pixels carried along. Filled ones would make the noise look tiny."""
    bad = np.isnan(s)
    o = shift(np.where(bad, np.nanmedian(s), s), d, order=1)
    o[shift(bad.astype("f4"), d, order=1, cval=1) > 0.01] = np.nan
    return o


def visits(strip, x):
    """One picture per visit: the best exposure, or the average on the object when that is too faint to see. Averaging doubles
    the stars, so a single exposure is better when it will do."""
    x = x.sort_values("mjd").reset_index(drop=True)
    x["a"], x["b"] = strip.pixel(x.ra.values, x.dec.values)
    out, start = [], 0
    for k in range(1, len(x) + 1):
        if k < len(x) and x.mjd[k] - x.mjd[start] < VISIT and x.band[k] == x.band[start]:
            continue
        g = x.iloc[start:k]
        start = k
        images = {t.Index: np.load(t.file) for t in g.itertuples()}
        power = {i: np.nan_to_num(snr(images[i], x.a[i], x.b[i])) for i in images}
        shows = g[g.linked]
        g = shows if len(shows) else g
        best = max(g.index, key=power.get)
        use = [best] if power[best] >= 7 else list(g.index)
        r = use[0]
        stack = [smooth(images[i] if i == r else moved(images[i], (x.b[r] - x.b[i], x.a[r] - x.a[i]))) for i in use]
        m = stack[0] if len(stack) == 1 else np.where(np.isfinite(stack).any(0), np.nansum(stack, 0) / np.maximum(np.isfinite(stack).sum(0), 1), np.nan)
        if not np.isfinite(m).any():
            continue
        m = m / (1.4826 * np.nanmedian(abs(m - np.nanmedian(m))))
        out.append(dict(band=x.band[r], mjd=x.mjd[r], a=x.a[r], b=x.b[r], n=len(use), linked=bool(x.linked[r]), s=m,
                        snr=float(np.sqrt(sum(max(power[i], 0) ** 2 for i in use)))))
    return out


def ring(d, x, y, r, w=2):
    d.ellipse([x - r, y - r, x + r, y + r], outline=FIND_RGB, width=w)


def animate(frames, ms, path):
    """A GIF with one palette for all frames, which avoids flicker, and an MP4 a tenth its size if ffmpeg is there."""
    pal = Image.new("P", (1, 1))
    q = [k * 255 // 239 for k in range(240) for _ in range(3)] + [int(c * t / 8) for t in range(1, 9) for c in FIND_RGB]
    q += [int(c * t / 4) for rgb in NIGHT_RGB for t in range(1, 5) for c in rgb]
    pal.putpalette(q + [0] * (768 - len(q)))
    small = [f.quantize(palette=pal, dither=0) for f in frames]
    small[0].save(path, save_all=True, append_images=small[1:], duration=ms, loop=0, optimize=False, disposal=1)
    movie(frames, ms, path.with_suffix(".mp4"))


def movie(frames, ms, path):
    if not shutil.which("ffmpeg"):
        return
    w, h = (v // 2 * 2 for v in frames[0].size)
    cmd = ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{w}x{h}", "-r", "20", "-i", "-",
           "-c:v", "libx264", "-crf", "20", "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(path)]
    raw = b"".join(f.crop((0, 0, w, h)).tobytes() * max(1, round(t / 50)) for f, t in zip(frames, ms))
    subprocess.run(cmd, input=raw, check=True)


def glare(s, x, y, half=10):
    """How far the sky around a place lies above normal, in units of the noise. The object itself is too small to count."""
    x, y = int(round(x)), int(round(y))
    c = s[max(y - half, 0) : y + half + 1, max(x - half, 0) : x + half + 1]
    return float(np.nanmedian(c)) if np.isfinite(c).any() else np.inf


def three(shown):
    """The three visits to blink: bright enough, far enough apart to tell, near enough to fit one view, and with no star's
    glare over any of the three places, since the last frame shows them together."""
    best = None
    hidden = np.array([[glare(v["s"], q["a"], q["b"]) > 3 for q in shown] for v in shown])
    for p in range(len(shown)):
        for q in range(p + 1, len(shown)):
            for r in range(q + 1, len(shown)):
                t = shown[p], shown[q], shown[r]
                if min(t[1]["a"] - t[0]["a"], t[2]["a"] - t[1]["a"]) * PX < 2.5:
                    continue
                score = min(v["snr"] for v in t) - max(0, (t[2]["a"] - t[0]["a"]) * PX - 22) * 0.35 - 20 * hidden[np.ix_([p, q, r], [p, q, r])].sum()
                if best is None or score > best[0]:
                    best = score, t
    return list(best[1]) if best else shown[:3]


def blink(name, vs, path, wide=880, top=54):
    t = three([v for v in vs if v["linked"]] or vs)
    ny, nx = vs[0]["s"].shape
    w = int(max(t[-1]["a"] - t[0]["a"] + 10 / PX, 22 / PX))
    h = min(int(w * 0.5), ny - 10)
    x0 = int((t[0]["a"] + t[-1]["a"]) / 2 - w / 2)
    y0 = int(np.clip(np.mean([v["b"] for v in t]) - h / 2, 0, ny - h))
    z = wide / w
    high = round(h * z)

    def page(s, title, rings):
        o = np.full((h, w), np.nan)
        left, right = max(x0, 0), min(x0 + w, nx)
        o[:, left - x0 : right - x0] = s[y0 : y0 + h, left:right]
        c = Image.new("RGB", (wide, high + top))
        c.paste(gray(o).resize((wide, high), Image.BICUBIC).convert("RGB"), (0, top))
        d = ImageDraw.Draw(c)
        d.text((10, 6), name, font=font(19), fill=WHITE)
        d.text((10, 31), title, font=font(15), fill=(200, 200, 200))
        n = 5 / PX * z
        d.line([(wide - 20 - n, 38), (wide - 20, 38)], fill=WHITE, width=2)
        d.text((wide - 20 - n, 14), "5 arcsec", font=font(14), fill=WHITE)
        for v in rings:
            ring(d, (v["a"] - x0 + 0.5) * z, (h - (v["b"] - y0) - 0.5) * z + top, 18)
        return c

    title = lambda v: f"{when(v['mjd'])}, {v['band']}" + (f", {v['n']} exposures averaged" if v["n"] > 1 else "")
    frames = [page(v["s"], title(v), [v] if circled else []) for circled in (0, 0, 1, 1) for v in t]
    together = np.fmax.reduce([v["s"] for v in t])
    frames.append(page(together, f"All {len(t)} together: the stars stay put, the object is at a new place each time", t))
    animate(frames, [550] * (len(frames) - 1) + [2500], path)
    return frames


def track(name, vs, path, wide=1400, box=364):
    ny, nx = vs[0]["s"].shape
    z = wide / nx
    high = round(ny * z)
    half = int(5 / PX)
    frames, close = [], []
    for k, v in enumerate(vs):
        c = Image.new("RGB", (wide, high + box + 100))
        d = ImageDraw.Draw(c)
        c.paste(gray(v["s"], 9).resize((wide, high), Image.LANCZOS), (0, 40))
        for q in vs[: k + 1]:
            ring(d, (q["a"] + 0.5) * z, 40 + (ny - q["b"] - 0.5) * z, 9 if q is v else 3, 2 if q is v else 1)
        d.text((10, 8), f"{name}   {when(v['mjd'])}, {v['band']}   day {v['mjd'] - vs[0]['mjd']:.2f}", font=font(19), fill=WHITE)
        n = 20 / PX * z
        d.line([(wide - 15 - n, 30), (wide - 15, 30)], fill=WHITE, width=2)
        d.text((wide - 110 - n, 14), "20 arcsec", font=font(16), fill=WHITE)
        wider = np.pad(v["s"], half + 2, constant_values=np.nan)
        y, x = int(round(v["b"])) + half + 2, int(round(v["a"])) + half + 2
        u = wider[y - half : y + half + 1, x - half : x + half + 1]
        if v["linked"]:
            close.append(u)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)  # pixels that every visit misses
            # A median, because a mean keeps the stars that pass by.
            stack = np.nanmedian(close, 0) * np.sqrt(len(close)) if close else u * np.nan
        for m, (im, text) in enumerate(((u, "Following the predicted path"), (stack, f"Median so far ({len(close)} visits)"))):
            at = 250 + m * 500
            c.paste(gray(im).resize((box, box), Image.BICUBIC), (at, high + 90))
            d.text((at, high + 62), text, font=font(17), fill=(220, 220, 220))
        frames.append(c)
    animate(frames, [900] * (len(frames) - 1) + [2500], path)


def stills(label, still, rows, out):
    """Clean frames, and what Skydex needs to know about them. It draws the cross itself."""
    listed = []
    for k, t in enumerate(rows.sort_values("mjd").itertuples(), 1):
        s = np.load(t.file)
        x, y = still.pixel(t.ra, t.dec)
        # Smooth by the same angle as the animations.
        im = gray(smooth(s, 1.2 * PX * still.pixels / still.size), 14).convert("RGB")
        f = out / f"{slug(label)}-epoch{k}.webp"
        small_webp(im, f)
        listed.append({"src": f.name, "label": f"{label} · Roman {t.band}, {when(t.mjd)}",
                       "crosshair": [round((x + 0.5) / still.pixels, 4), round(1 - (y + 0.5) / still.pixels, 4)], "exposure": t.exposure})
    return {"fov_arcsec": still.size, "north": "up", "east": "left", "center": [round(still.ra0, 7), round(still.dec0, 7)], "cutouts": listed}


def make(job):
    i, name, label, (strip, x, still, rows), out, skydex = job
    vs = visits(strip, x)
    frames = blink(name, vs, out / f"blink-{slug(label)}.gif")
    track(name, vs, out / f"track-{slug(label)}.gif")
    return i, frames, stills(label, still, rows, skydex), len(vs)


def sheet(frames, title, path, across=3, w=440, h=244):
    """All blinks side by side. Every blink has the same number of frames unless it has fewer than three visits."""
    down = -(-(len(frames) + 1) // across)
    pages = []
    longest = max(map(len, frames))
    for k in range(longest):
        c = Image.new("RGB", (across * w, down * h))
        for n, f in enumerate(frames):
            im = f[k] if len(f) == longest else f[-1 if k == longest - 1 else k % (len(f) - 1)]
            im = im.resize((w - 8, round((w - 8) * im.height / im.width)), Image.LANCZOS)
            c.paste(im.crop((0, 0, w - 8, h - 8)), (n % across * w, n // across * h))
        n = len(frames)
        ImageDraw.Draw(c).multiline_text((n % across * w + 14, n // across * h + 50), title + "\n\nStars and galaxies stay put.\nEach circle follows one object.",
                                         font=font(16), fill=WHITE, spacing=7)
        pages.append(c)
    animate(pages, [550] * (longest - 1) + [2500], path)


def run(spec, pieces, out, skydex, threads):
    o = spec.objects().set_index("id")
    far = o.orbit_au.fillna(o.distance_au)
    jobs = [(i, f"{spec.labels[i]}, {far[i]:.0f} au", spec.labels[i], pieces[i], out, skydex) for i in spec.ids]
    frames, cards = {}, {}
    with Pool(threads) as p:
        for i, f, card, n in p.imap_unordered(make, jobs):
            frames[i], cards[spec.labels[i]] = f, card
            print(f"{spec.labels[i]}: {n} visits, {len(card['cutouts'])} stills {card['fov_arcsec']} arcsec wide", flush=True)
    if len(jobs) > 1:
        sheet([frames[i] for i in spec.ids], spec.raw.get("sheet", spec.title), out / "all-blink.gif")
    (skydex / "cutouts.json").write_text(json.dumps({spec.labels[i]: cards[spec.labels[i]] for i in spec.ids}, indent=1, ensure_ascii=False) + "\n")
