"""Our own pages for the repository: a README that GitHub shows, and the page with maps that turn. Small enough to commit."""
import html
import json
import re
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


TOPIC_LABELS = {
    "distant-bodies": "Distant bodies",
    "variable-stars": "Variable stars",
    "microlensing": "Microlensing",
    "transients": "Brief events",
    "radio": "Radio sources",
}

SOURCE_LABELS = {
    "roman": "Roman",
    "gaia": "Gaia",
    "decam": "DECam",
    "rubin": "Rubin",
    "lsst": "Rubin",
    "ztf": "ZTF",
    "jwst": "JWST",
    "hubble": "Hubble",
    "hst": "Hubble",
    "ogle": "OGLE",
    "mpc-jpl": "MPC & JPL",
    "tess": "TESS",
    "wise": "WISE",
    "neowise": "NEOWISE",
    "chandra": "Chandra",
    "vla": "VLA",
    "alma": "ALMA",
    "meerkat": "MeerKAT",
    "panstarrs": "Pan-STARRS",
    "pan-starrs": "Pan-STARRS",
    "mpc-jpl": "MPC & JPL",
    "skydex": "Skydex",
}

TOPIC_COLORS = {
    "distant-bodies": "#ff5c28",
    "variable-stars": "#4cc3ff",
    "microlensing": "#f2c14e",
    "transients": "#ff6b9d",
    "radio": "#2ce0d2",
}

GENERIC_FIELDS = {"", "this star", "these stars"}
KNOWN_RE = re.compile(r"\b(?:known\s+(?:star|object|distant|variable|body|bodies|mover|pair)|not a discovery)\b", re.I)
POSTED_SKYDEX_RE = re.compile(r"\bposted on skydex\b", re.I)
NOT_POSTED_SKYDEX_RE = re.compile(r"\bnot\s+posted on skydex\b", re.I)


def short_day(when):
    t = datetime.fromisoformat(when)
    return f"{t:%b} {t.day}, {t.year}"


def topic_label(slug_val):
    return TOPIC_LABELS.get(slug_val) or slug_val.replace("-", " ").replace("_", " ").strip().title()


def source_label(slug_val):
    low = slug_val.strip().lower()
    if low in SOURCE_LABELS:
        return SOURCE_LABELS[low]
    return low.upper() if len(low) <= 4 else low.replace("-", " ").replace("_", " ").title()


def _finding_sources(d):
    obs = d.get("observations") or []
    if isinstance(obs, dict):
        obs = [obs]
    out = []
    for item in obs:
        raw = item if isinstance(item, str) else (item.get("telescope") or item.get("source") or "")
        s = str(raw).strip().lower()
        if s and s not in out:
            out.append(s)
    return out


def _finding_record(folder, d):
    scene = d.get("scene") or {}
    objs = scene.get("objects") or []
    names = [q["name"] for q in objs]
    count = len(names)
    orbits = sum("orbit" in q for q in objs)
    links = d.get("links") or []
    skydex = any("skydex.org" in x.get("url", "") for x in links)
    if d.get("skydex_count") is not None:
        skydex_count = int(d["skydex_count"])
    elif skydex:
        tagged = sum(
            1 for q in objs
            if POSTED_SKYDEX_RE.search(q.get("note", "")) and not NOT_POSTED_SKYDEX_RE.search(q.get("note", ""))
        )
        skydex_count = tagged if tagged > 0 else count
    else:
        skydex_count = 0
    if "known" in d:
        known = bool(d["known"])
    elif d.get("status") == "known":
        known = True
    else:
        known = bool(not skydex and KNOWN_RE.search(f"{d.get('title', '')} {d.get('summary', '')}"))
    log = newest(d.get("log") or [])
    latest = log[0] if log else {"when": "1970-01-01T00:00", "text": ""}
    oldest = log[-1] if log else latest
    raw_field = (d.get("field") or "").strip()
    field = "" if raw_field.lower() in GENERIC_FIELDS else raw_field
    place = (scene.get("place") or "").strip()
    center = scene.get("center")
    ra = round(float(center[0]), 4) if center and len(center) >= 2 else None
    dec = round(float(center[1]), 4) if center and len(center) >= 2 else None
    media = d.get("media") or {}
    lead_media = media.get(d.get("lead", "")) or {}
    img = lead_media.get("blink") or "where.webp"
    topic = (d.get("topic") or ("distant-bodies" if d.get("kind") == "movers" else "variable-stars")).strip().lower()
    return {
        "id": folder.name,
        "title": d["title"],
        "summary": d.get("summary", ""),
        "kind": d.get("kind", ""),
        "topic": topic,
        "field": field,
        "place": place,
        "ra": ra,
        "dec": dec,
        "count": count,
        "orbits": orbits,
        "skydex": skydex,
        "skydex_count": skydex_count,
        "known": known,
        "sources": _finding_sources(d),
        # The telescopes whose images or measurements were used, without the catalogs it was only compared with.
        "used": _finding_sources({"observations": [o for o in d.get("observations") or [] if o.get("role") != "comparison"]}),
        "updated": latest["when"],
        "updated_label": day(latest["when"]),
        "updated_short": short_day(latest["when"]),
        "updated_text": latest["text"],
        "added": oldest["when"],
        "img": img,
        "links": [{"t": x["text"], "u": x["url"]} for x in links],
        "names": names,
    }


def _static_card(item):
    """Clean progressive-enhancement HTML card for search engines and no-JS viewing."""
    esc = html.escape
    here = item["id"]
    loc = " · ".join(x for x in (item["field"], item["place"]) if x)
    dot_color = TOPIC_COLORS.get(item["topic"], "#63ca8f")
    dot = f'<span class="chip-dot" style="background:{dot_color}" aria-hidden="true"></span>'
    badges = [f'<span class="badge badge-neutral">{dot}{esc(topic_label(item["topic"]))}</span>']
    if item["skydex"]:
        badges.append('<span class="badge badge-ok">On Skydex</span>')
    if item["orbits"]:
        n_orb = item["orbits"]
        badges.append(f'<span class="badge badge-find">{n_orb} orbit{"s" if n_orb != 1 else ""}</span>')
    if item["known"]:
        badges.append('<span class="badge badge-known">Known benchmark</span>')
    if len(item["used"]) <= 3:
        for src in item["used"]:
            badges.append(f'<span class="badge badge-neutral">{esc(source_label(src))}</span>')
    else:
        for src in item["used"][:2]:
            badges.append(f'<span class="badge badge-neutral">{esc(source_label(src))}</span>')
        all_src = ", ".join(source_label(s) for s in item["used"])
        badges.append(f'<span class="badge badge-neutral" title="{esc(all_src)}">+{len(item["used"]) - 2}</span>')
    ext = ""
    if item["links"]:
        first = item["links"][0]
        ext = f'<a class="card-ext" href="{esc(first["u"])}">{esc(first["t"])}</a>'
    n = item["count"]
    return (
        f'<article class="card finding-card">'
        f'<a class="card-media" href="{esc(here)}/index.html" tabindex="-1" aria-hidden="true">'
        f'<img src="{esc(here)}/{esc(item["img"])}" alt="" loading="lazy">'
        f'<span class="card-count mono">{n:,} object{"s" if n != 1 else ""}</span></a>'
        f'<div class="card-body">'
        f'<div class="card-meta">{"".join(badges)}</div>'
        f'<h3><a href="{esc(here)}/index.html">{esc(item["title"])}</a></h3>'
        f'{f"<p class=\"card-loc\">{esc(loc)}</p>" if loc else ""}'
        f'<p class="card-summary">{esc(item["summary"])}</p>'
        f'<div class="card-foot"><span class="card-date">Updated {esc(item["updated_short"])}</span>{ext}</div>'
        f'</div></article>'
    )


def _summary_stats(items):
    """Live summary statistics computed straight from the findings data."""
    n_findings = len(items)
    n_topics = len({x["topic"] for x in items})
    n_objects = sum(x["count"] for x in items)
    n_skydex_obj = sum(x["skydex_count"] for x in items)
    n_skydex_find = sum(1 for x in items if x["skydex"])
    n_orbits = sum(x["orbits"] for x in items)
    n_orbit_find = sum(1 for x in items if x["orbits"] > 0)
    sources = []
    for x in items:
        for s in x["sources"]:
            if s not in sources:
                sources.append(s)
    stats = [
        (f"{n_findings:,}", "Findings", f"{n_topics:,} target type{'s' if n_topics != 1 else ''}" if items else ""),
        (f"{n_objects:,}", "Total objects", "with real images and maps"),
        (f"{n_skydex_obj:,}", "Posted on Skydex", f"across {n_skydex_find:,} finding{'s' if n_skydex_find != 1 else ''}"),
        (f"{n_orbits:,}", "Objects with orbits", f"across {n_orbit_find:,} finding{'s' if n_orbit_find != 1 else ''}"),
    ]
    if sources:
        shown = ", ".join(source_label(s) for s in sources[:3])
        if len(sources) > 3:
            shown += f" +{len(sources) - 3}"
        stats.append((f"{len(sources):,}", "Telescopes & sources", shown))
    parts = []
    for val, label, sub in stats:
        parts.append(
            f'<div class="stat-item"><span class="stat-val">{html.escape(val)}</span>'
            f'<span class="stat-label">{html.escape(label)}</span>'
            f'{f"<span class=\"stat-sub\">{html.escape(sub)}</span>" if sub else ""}</div>'
        )
    return '<div class="stat-strip" aria-label="Archive summary">' + "".join(parts) + "</div>"


def _start_links(repo):
    """Prominent start-here links; only include optional pages if they exist in repo."""
    links = [("methods.html", "How we search", "Plain-English guide to every step")]
    if (repo / "sources" / "index.html").exists():
        links.append(("sources/index.html", "Telescopes & archives", "Where the public data comes from"))
    if (repo / "glossary.html").exists():
        links.append(("glossary.html", "Astronomy glossary", "Terms explained without jargon"))
    chips = "".join(
        f'<a class="start-link" href="{html.escape(href)}"><strong>{html.escape(title)}</strong><span>{html.escape(desc)}</span></a>'
        for href, title, desc in links
    )
    return f'<div class="start-here" aria-label="Start here"><span class="start-kicker">Start here</span>{chips}</div>'


def landing(repo, *, other_pages=True):
    """The list of every finding that has a folder here. Each folder's own data says what to show, so nothing is listed by hand."""
    items = []
    for f in sorted(repo.glob("*/finding.js")):
        d = json.loads(f.read_text().removeprefix("window.FINDING=").replace("<\\/", "</"))
        items.append(_finding_record(f.parent, d))
    # Latest update first, breaking ties by Skydex status, object count, newest finding, then id ascending (matches JS).
    items.sort(key=lambda x: x["id"])
    items.sort(key=lambda x: (x["updated"], x["skydex"], x["count"], x["added"]), reverse=True)
    # Before the list, which links to these pages only if they are there.
    if other_pages:
        methods.write(repo)
        sources.write(repo)
    og_rel = "roman-xmm-lss-unlisted/where.webp"
    if items:
        first = items[0]
        og_rel = f"{first['id']}/where.webp" if (repo / first["id"] / "where.webp").exists() else f"{first['id']}/{first['img']}"
    data_json = json.dumps(items, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    cards_html = "\n".join(_static_card(x) for x in items)
    tpl = (HERE / "index.html").read_text()
    out = (
        tpl.replace("<!--NAV-->", page.nav("", "index.html"))
        .replace("<!--OG_IMAGE-->", html.escape(SITE + og_rel))
        .replace("<!--START_LINKS-->", _start_links(repo))
        .replace("<!--STATS-->", _summary_stats(items))
        .replace("<!--CARDS-->", cards_html)
        .replace("<!--DATA-->", data_json)
    )
    (repo / "index.html").write_text(out)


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
