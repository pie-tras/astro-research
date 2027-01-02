"""The methods page, interactive demo data, and site-wide glossary generator."""
import csv
import html
import json
import re
import shutil
from pathlib import Path

import numpy as np

import kepler

HERE = Path(__file__).parent
DOCS = "https://github.com/pie-tras/astro-research/blob/main/docs"
FIND, KNOWN, INK, SOFT, FAINT, PANEL = "#ff7a52", "#5fa8e8", "#f2f1ec", "#a5a8b0", "#3a3e48", "#171920"
SECTION = re.compile(r'<h2>(.+?)</h2>|<section id="([\w-]+)"><h3>(.+?)</h3>')


def titles():
    """The heading of each section, by its anchor."""
    return {m[2]: html.unescape(m[3]) for m in SECTION.finditer((HERE / "methods.html").read_text()) if m[2]}


def named(ids):
    """The sections that a step of a finding names. A wrong name stops the run, so that no link goes nowhere."""
    known = titles()
    if wrong := [i for i in ids if i not in known]:
        raise SystemExit(f"methods.html has no section {', '.join(wrong)}. It has: {', '.join(known)}")
    return [{"id": i, "title": known[i]} for i in ids]


def picture(wide, tall, inside, label):
    return f'<svg viewBox="0 0 {wide} {tall}" role="img" aria-label="{label}"><rect width="{wide}" height="{tall}" fill="{PANEL}"/>{inside}</svg>'


def trail(xy):
    return " ".join(f"{x:.1f},{y:.1f}" for x, y in xy)


def scatter(folder):
    """Distance against motion for every slow mover, from the measurements in findings/input."""
    seen = {}
    for r in csv.DictReader((folder / "mover_detections.csv").open()):
        seen.setdefault(r["id"], []).append([float(r[k]) for k in ("mjd_utc", "ra", "dec")])
    points = []
    for r in csv.DictReader((folder / "movers.csv").open()):
        (t0, ra0, dec0), (t1, ra1, dec1) = min(seen[r["id"]]), max(seen[r["id"]])
        points.append((float(r["distance_au"]), np.hypot((ra1 - ra0) * np.cos(np.radians(dec0)), dec1 - dec0) * 3600 / (t1 - t0)))
    x, y = lambda au: 40 + au * 3.6, lambda rate: 226 - rate * 2.6
    s = "".join(f'<line x1="40" x2="406" y1="{y(v)}" y2="{y(v)}" stroke="{FAINT}"/><text x="32" y="{y(v) + 4}" text-anchor="end">{v}</text>' for v in (0, 20, 40, 60))
    s += "".join(f'<text x="{x(v)}" y="244" text-anchor="middle">{v}</text>' for v in (0, 20, 40, 60, 80, 100))
    s += '<text x="12" y="20">Shift per day, in arcseconds</text><text x="406" y="264" text-anchor="end">Distance from the Sun, in au</text>'
    s += "".join(f'<circle cx="{x(a):.1f}" cy="{y(b):.1f}" r="4" fill="{FIND}" fill-opacity=".7" stroke="{PANEL}"><title>{a:.1f} au, {b:.0f} arcseconds per day</title></circle>' for a, b in points)
    return picture(420, 274, s, f"{len(points)} slow movers. The farther away one is, the less it shifts per day.")


def lens():
    s = "".join(f'<polyline points="{p}" fill="none" stroke="#e9cf8d" stroke-width="1.6"/>' for p in ("52,75 210,41 372,75", "52,75 210,109 372,75"))
    s += f'<line x1="52" y1="75" x2="372" y2="75" stroke="{FAINT}" stroke-dasharray="4 5"/>'
    s += f'<circle cx="52" cy="75" r="15" fill="#fff3cf"/><circle cx="210" cy="75" r="10" fill="{FIND}"/>'
    s += f'<rect x="364" y="64" width="26" height="22" rx="3" fill="{KNOWN}"/>'
    s += "".join(f'<text class="ink" x="{x}" y="138" text-anchor="middle">{t}</text>' for x, t in ((58, "Distant star"), (210, "Planet"), (372, "Telescope")))
    return picture(420, 154, s, "Light from a distant star passes on both sides of a planet, which bends it toward the telescope")


def curves():
    t = np.linspace(0, 1, 141)
    u = np.hypot((t - 0.5) / 0.13, 0.4)
    bump = (u**2 + 2) / (u * np.sqrt(u**2 + 4)) - 1
    flare = np.where(t < 0.3, np.exp(-(((t - 0.3) / 0.025) ** 2)), 0.6 * np.exp(-(t - 0.3) / 0.06) + 0.4 * np.exp(-(t - 0.3) / 0.25))
    dips = -sum(np.exp(-(((t - m) / 0.035) ** 4)) for m in (0.18, 0.5, 0.82))
    s = ""
    for i, (name, says, v, base) in enumerate((("Passing planet", "once, even", bump / bump.max(), 110), ("Flare", "sudden, then slow", flare, 110), ("Pair of stars", "dims, repeats", dips, 60))):
        x = 14 + i * 136
        s += f'<line x1="{x}" x2="{x + 120}" y1="{base}" y2="{base}" stroke="{FAINT}"/><polyline points="{trail(zip(x + t * 120, base - v * (75 if i < 2 else 45)))}" fill="none" stroke="{KNOWN if i else FIND}" stroke-width="2"/>'
        s += f'<text class="ink" x="{x}" y="138">{name}</text><text x="{x}" y="155">{says}</text>'
    return picture(420, 168, s, "Three light curves. A passing planet: one even bump. A flare: a sudden rise and slow fade. A pair of stars: dips that repeat")


def orbit_error_data():
    """Real 1980-2060 distance error curves (3x formal error) for our three precovered movers."""
    raw = json.loads((HERE / "specs/orbit-errors/roman-xmm-lss-unlisted.json").read_text())["bodies"]
    days = 51544.5 + (np.arange(1980, 2061) - 2000) * 365.25
    out = {}
    for name in ("RXL0182", "RXL0158", "RXL0204"):
        if name not in raw:
            continue
        b = raw[name]
        err = (3.0 * kepler.distance_error(b["at"], b["epoch_mjd"], b["covariance"], days)).round(5).tolist()
        out[name] = {"from": 1980, "au": err, "images": b.get("images", [])}
    return out


def glossary_entries():
    """Load the single-source-of-truth glossary definitions."""
    return json.loads((HERE / "glossary.json").read_text())


def glossary_js_text():
    """Compile glossary.json into the standalone glossary.js runtime (no fetch required)."""
    entries = glossary_entries()
    payload = json.dumps(entries, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    return (HERE / "glossary_src.js").read_text().replace("__GLOSSARY_DATA__", payload)


def glossary_html_text():
    """Render the searchable, category-filterable A-Z glossary.html page from glossary.json."""
    import page

    entries = glossary_entries()
    method_titles = titles()
    esc = html.escape

    categories = []
    for e in entries:
        if e["category"] not in categories:
            categories.append(e["category"])
    cat_html = "".join(f'<button type="button" data-cat="{esc(c)}" aria-pressed="false">{esc(c)}</button>' for c in categories)

    by_letter = {}
    for e in sorted(entries, key=lambda x: x["term"].lower()):
        ch = e["term"][0].upper()
        by_letter.setdefault(ch, []).append(e)

    az_html = "".join(
        f'<a href="#letter-{ch}" data-letter="{ch}" aria-disabled="{"false" if ch in by_letter else "true"}"'
        + ("" if ch in by_letter else ' tabindex="-1"')
        + f">{ch}</a>"
        for ch in "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    )

    groups_html = []
    for ch in sorted(by_letter):
        cards = []
        for e in by_letter[ch]:
            words = [e["term"], e["category"], e["short"], e.get("detail", ""), *e.get("aliases", []), *e.get("acronyms", [])]
            search_blob = " ".join(words).lower()
            foot = []
            if m := e.get("method"):
                if m not in method_titles:
                    raise SystemExit(f"glossary.json entry {e['id']!r} names missing method section {m!r}")
                foot.append(f'<a href="methods.html#{esc(m)}">Interactive explanation: {esc(method_titles[m])} &rarr;</a>')
            foot.append(f'<a href="#{esc(e["id"])}">Link to term</a>')
            cards.append(
                f'<article class="term-card" id="{esc(e["id"])}" data-cat="{esc(e["category"])}" data-search="{esc(search_blob)}">'
                f'<div class="term-top"><h3>{esc(e["term"])}</h3><span class="term-cat">{esc(e["category"])}</span></div>'
                f'<p class="term-short">{esc(e["short"])}</p>'
                + (f'<p class="term-detail">{esc(e["detail"])}</p>' if e.get("detail") else "")
                + f'<div class="term-foot">{"".join(foot)}</div>'
                f"</article>"
            )
        groups_html.append(
            f'<section class="letter-group" id="letter-{ch}" data-letter="{ch}" aria-label="Terms starting with {ch}">'
            f'<h2 class="letter-head">{ch}</h2>'
            f'<div class="term-list">{"".join(cards)}</div>'
            f"</section>"
        )

    tpl = (HERE / "glossary.html").read_text()
    return (
        tpl.replace("<!--NAV-->", page.nav("", "glossary.html"))
        .replace("COUNT", f"Showing all {len(entries)} terms")
        .replace("<!--CATEGORIES-->", cat_html)
        .replace("<!--AZ-->", az_html)
        .replace("<!--ENTRIES-->", "\n".join(groups_html))
    )


def write(repo):
    """Write methods.html, methods_demos.js, glossary.js, and glossary.html beside the findings."""
    import page

    text, used = (HERE / "methods.html").read_text(), {}
    for f in sorted(repo.glob("*/finding.js")):
        d = json.loads(f.read_text().removeprefix("window.FINDING=").replace("<\\/", "</"))
        for m in {m["id"] for s in d["flow"] for m in s.get("methods", [])}:
            used.setdefault(m, []).append(f'<a href="{f.parent.name}/index.html">{html.escape(d["title"])}</a>')
    menu = "".join(f"<b>{m[1]}</b>" if m[1] else f'<a href="#{m[2]}">{m[3]}</a>' for m in SECTION.finditer(text))
    here = None
    lines = []
    for line in text.splitlines():
        if m := SECTION.search(line):
            here = m[2]
        if line == "USED":
            line = f'<p class="more">Used for: {"".join(f"<span>{x}</span>" for x in used[here])}</p>' if here in used else '<p class="more">No finding on this site uses this yet.</p>'
        lines.append(line)
    err_script = "<script>window.ORBIT_ERRORS_DEMO=" + json.dumps(orbit_error_data(), separators=(",", ":")).replace("</", "<\\/") + ";</script>"
    text = (
        "\n".join(lines)
        .replace("DOCS/", DOCS + "/")
        .replace("MENU", menu)
        .replace("<!--NAV-->", page.nav("", "methods.html"))
        .replace("<!--LENS-->", lens())
        .replace("LENS<", lens() + "<")
        .replace("CURVES<", curves() + "<")
        .replace("<!--ORBIT_ERROR_DATA-->", err_script)
        .replace("SCATTER", scatter(repo.parent / "input"))
    )
    (repo / "methods.html").write_text(text + "\n")
    shutil.copy(HERE / "methods_demos.js", repo / "methods_demos.js")

    g_js = glossary_js_text()
    src_gloss = HERE / "glossary.js"
    if not src_gloss.exists() or src_gloss.read_text() != g_js:
        src_gloss.write_text(g_js)
    (repo / "glossary.js").write_text(g_js)
    (repo / "glossary.html").write_text(glossary_html_text())
