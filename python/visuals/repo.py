"""Our own pages for the repository: a README that GitHub shows, and the page with maps that turn. Small enough to commit."""
import html
import json
import shutil
from datetime import datetime
from pathlib import Path

import numpy as np
from PIL import Image, ImageSequence

import methods
import page
import sources
from page import SITE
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


def newest(log):
    return sorted(log, key=lambda x: x["when"], reverse=True)


def day(when):
    t = datetime.fromisoformat(when)
    return f"{t:%B} {t.day}, {t.year}"


def readme(spec, scene, steps, media):
    o = scene["objects"]
    lines = [f"# {spec.title}", "", spec.raw.get("summary", ""), ""]
    lines += [f"* [{x['text']}]({x['url']})" for x in spec.raw.get("links", [])]
    lines += [f"* [The interactive page]({SITE}{slug(spec.id)}/), with maps that turn and zoom", f"* [All findings]({SITE}) and [how we search]({SITE}methods.html), explained without jargon", ""]
    if "all" in media:
        lines += ["## In the images", "", f"![Blinking images of every object]({media['all']})", "",
                  "Three visits of each object, first plain and then with a circle at the predicted place. The stars and galaxies stay put.", ""]
    lines += ["## Where it is", "", "![Constellation, field and, if the distance is known, the solar system](where.webp)", ""]
    if "au" in o[0]:
        moved = lambda q: np.hypot((q["path"][-1][0] - q["path"][0][0]) * np.cos(np.radians(q["dec"])), q["path"][-1][1] - q["path"][0][1]) * 3600
        far = lambda q: f"{q['au']:.1f} ± {q['err']:.1f}" if "err" in q else f"{q['au']:.1f}, from its orbit"
        lines += ["| Object | Distance from the Sun (au) | RA, Dec (degrees) | Moved (arcsec) | Note |", "| --- | --- | --- | --- | --- |"]
        lines += [f"| {cell(q['name'])} | {far(q)} | {q['ra']:.5f}, {q['dec']:.5f} | {moved(q):.0f} | {cell(q['note'])} |" for q in o]
        lines += ["", "Distances with an error come from a few days of images. The error is three times the formal one, see [visuals.md](../../../docs/visuals.md)."]
    else:
        lines += ["| Object | RA, Dec (degrees) | Note |", "| --- | --- | --- |"] + [f"| {cell(q['name'])} | {q['ra']:.5f}, {q['dec']:.5f} | {cell(q['note'])} |" for q in o]
    lines += ["", "## Each object", ""]
    for q in o:
        m = [f"![{q['name']}, {k}]({f})" for k, f in media[q["name"]].items() if f]
        lines += [f"<details{' open' if len(o) == 1 else ''}><summary>{q['name']}</summary>", "", "\n\n".join(m), "", "</details>", ""]
    if m := spec.raw.get("meaning"):
        lines += ["## What this probably is", "", m["probably"], ""] + [f"* **{x['what']}:** {x['why']}" for x in m.get("groups", [])] + [""]
        lines += ["| Other explanation | How likely | Why |", "| --- | --- | --- |"] + [f"| {cell(x['what'])} | {cell(x['verdict'])} | {cell(x['why'])} |" for x in m["others"]]
        lines += ["", "**What would settle it**", ""] + [f"* **{x['what']}** {x['why']}" for x in m["next"]]
        lines += ["", "Sources: " + ", ".join(f"[{x['text']}]({x['url']})" for x in m.get("sources", [])) + ".", ""]
    if steps:
        lines += [f"## {spec.raw.get('flow_title', 'How this was found')}", "", "![Data sources, steps and what was left after each](flow.webp)", "",
                  "| Step | Tool | Left | How it works |", "| --- | --- | --- | --- |"]
        lines += [f"| {cell(s['step'])} | {'`' + cell(s['tool']) + '`' if s.get('tool') else ''} | {(str(s['count']) + ' ' + cell(s['unit'])) if 'count' in s else ''} | {', '.join(f"[{cell(m['title'])}]({SITE}methods.html#{m['id']})" for m in s['methods'])} |" for s in steps]
        lines += [""]
    if log := newest(spec.raw.get("log", [])):
        lines += ["## Updates to this page", ""] + [f"* {day(x['when'])}: {x['text']}" for x in log] + [""]
    lines += [f"Made by `python python/visuals {spec.path.as_posix()} --repo findings/visuals`, see [visuals.md](../../../docs/visuals.md). Do not edit by hand.", ""]
    return "\n".join(lines)


def landing(repo):
    """The list of every finding that has a folder here. Each folder's own data says what to show, so nothing is listed by hand."""
    cards = []
    for f in repo.glob("*/finding.js"):
        d = json.loads(f.read_text().removeprefix("window.FINDING=").replace("<\\/", "</"))
        text, here = html.escape, f.parent.name
        picture = d["media"][d["lead"]].get("blink") or "where.webp"
        more = "".join(f'<a href="{text(x["url"])}">{text(x["text"])}</a>' for x in d.get("links", []))
        names = [q["name"] for q in d["scene"]["objects"]]
        n, log = len(names), newest(d["log"])
        tags = ["bodies" if d["kind"] == "movers" else "stars"]
        tags += ["skydex"] if any("skydex.org" in x["url"] for x in d.get("links", [])) else []
        tags += ["orbits"] if any("orbit" in q for q in d["scene"]["objects"]) else []
        cards.append((log[0]["when"], f'''<article data-tags="{" ".join(tags)}" data-updated="{log[0]["when"]}" data-added="{log[-1]["when"]}" data-count="{n}" data-names="{text("|".join(names))}"><a href="{here}/index.html" tabindex="-1" aria-hidden="true"><img src="{here}/{text(picture)}" alt="" loading="lazy"></a>
<div><h2><a href="{here}/index.html">{text(d["title"])}</a></h2><p>{text(d["summary"])}</p>
<p class="new"><b>Updated {day(log[0]["when"])}.</b> {text(log[0]["text"])}</p>
<div class="links"><span>{n} object{"s" if n > 1 else ""}</span>{more}</div><div class="hits"></div></div></article>'''))
    # The latest update first, as the page's own menu does.
    (repo / "index.html").write_text((HERE / "index.html").read_text().replace("<!--NAV-->", page.nav("", "index.html")).replace("CARDS", "\n".join(c[-1] for c in sorted(cards, reverse=True))))
    methods.write(repo)
    sources.write(repo)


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
    landing(repo)
    size = sum(f.stat().st_size for f in to.iterdir())
    print(f"{to}: {size / 1e6:.1f} MB")
