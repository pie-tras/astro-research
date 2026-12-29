"""Our own pages for the repository: a README that GitHub shows, and the page with maps that turn. Small enough to commit."""
import json
import shutil
from pathlib import Path

import numpy as np
from PIL import Image, ImageSequence

import page
from spec import slug

HERE = Path(__file__).parent


def lighter(source, target, wide, quality):
    """A GIF as an animated WebP, about a tenth the size. A frame that was already shown is left out."""
    seen, frames, ms = set(), [], []
    with Image.open(source) as g:
        for f in ImageSequence.Iterator(g):
            f, wait = f.convert("RGB"), f.info["duration"]
            if f.tobytes() in seen:
                continue
            seen.add(f.tobytes())
            frames.append(f.resize((wide, round(f.height * wide / f.width)), Image.LANCZOS) if f.width > wide else f)
            ms.append(wait)
    frames[0].save(target, save_all=True, append_images=frames[1:], duration=ms, loop=0, quality=quality, method=4)


def cell(text):
    return str(text).replace("|", "\\|")


def readme(spec, scene, steps, media):
    o = scene["objects"]
    lines = [f"# {spec.title}", "", spec.raw.get("summary", ""), ""]
    lines += [f"* [{x['text']}]({x['url']})" for x in spec.raw.get("links", [])]
    lines += ["* `index.html` in this folder has maps that turn and zoom. GitHub shows only its code, so clone or download `findings/visuals/` and open it from disk.", ""]
    if "all" in media:
        lines += ["## In the images", "", f"![Blinking images of every object]({media['all']})", "",
                  "Three visits of each object, first plain and then with a circle at the predicted place. The stars and galaxies stay put.", ""]
    lines += ["## Where it is", "", "![Constellation, field and, if the distance is known, the solar system](where.webp)", ""]
    if "au" in o[0]:
        moved = lambda q: np.hypot((q["path"][-1][0] - q["path"][0][0]) * np.cos(np.radians(q["dec"])), q["path"][-1][1] - q["path"][0][1]) * 3600
        lines += ["| Object | Distance from the Sun (au) | RA, Dec (degrees) | Moved (arcsec) | Note |", "| --- | --- | --- | --- | --- |"]
        lines += [f"| {cell(q['name'])} | {q['au']:.1f} ± {q['err']:.{2 if q['err'] < 0.1 else 1}f} | {q['ra']:.5f}, {q['dec']:.5f} | {moved(q):.0f} | {cell(q['note'])} |" for q in o]
        lines += ["", "Distance errors are formal."]
    else:
        lines += ["| Object | RA, Dec (degrees) | Note |", "| --- | --- | --- |"] + [f"| {cell(q['name'])} | {q['ra']:.5f}, {q['dec']:.5f} | {cell(q['note'])} |" for q in o]
    lines += ["", "## Each object", ""]
    for q in o:
        m = [f"![{q['name']}, {k}]({f})" for k, f in media[q["name"]].items() if f]
        lines += [f"<details{' open' if len(o) == 1 else ''}><summary>{q['name']}</summary>", "", "\n\n".join(m), "", "</details>", ""]
    if steps:
        lines += [f"## {spec.raw.get('flow_title', 'How this was found')}", "", "![Data sources, steps and what was left after each](flow.webp)", "",
                  "| Step | Tool | Left |", "| --- | --- | --- |"]
        lines += [f"| {cell(s['step'])} | {'`' + cell(s['tool']) + '`' if s.get('tool') else ''} | {(str(s['count']) + ' ' + cell(s['unit'])) if 'count' in s else ''} |" for s in steps]
        lines += [""]
    lines += [f"Made by `python python/visuals {spec.path.as_posix()} --repo findings/visuals`, see [visuals.md](../../../docs/visuals.md). Do not edit by hand.", ""]
    return "\n".join(lines)


def run(spec, out, repo):
    import flow

    to = repo / slug(spec.id)
    if to.exists():
        shutil.rmtree(to)
    to.mkdir(parents=True)
    scene, media = json.loads((out / "scene.json").read_text()), {}
    for i in spec.ids:
        name, found = slug(spec.labels[i]), {}
        for kind, wide, quality in (("blink", 720, 45), ("track", 900, 40)):
            if (out / f"{kind}-{name}.gif").exists():
                lighter(out / f"{kind}-{name}.gif", to / f"{kind}-{name}.webp", wide, quality)
                found[kind] = f"{kind}-{name}.webp"
        if (out / "skydex" / f"curve-{name}.webp").exists():
            shutil.copy(out / "skydex" / f"curve-{name}.webp", to)
            found["curve"] = f"curve-{name}.webp"
        media[spec.labels[i]] = found
    page.write(spec, out, to, media, shared=repo)
    if (out / "all-blink.gif").exists():
        lighter(out / "all-blink.gif", to / "all-blink.webp", 1100, 45)
        media["all"] = "all-blink.webp"
    for f in ("where", "flow"):
        if (out / "skydex" / f"{f}.webp").exists():
            shutil.copy(out / "skydex" / f"{f}.webp", to)
    (to / "README.md").write_text(readme(spec, scene, flow.steps(spec) if spec.raw.get("flow") else [], media))
    size = sum(f.stat().st_size for f in to.iterdir())
    print(f"{to}: {size / 1e6:.1f} MB")
