"""Telescope and data-source pages: findings/visuals/sources/index.html and findings/visuals/sources/<id>.html.

Reads the registry in python/visuals/sources/*.json and scans finding.js files in findings/visuals/ so that every source
automatically lists the findings that use it — designed to scale across many observatories, archives, and findings.
"""
import html
import json
import shutil
from datetime import datetime
from pathlib import Path

import page

HERE = Path(__file__).parent
SOURCES_DIR = HERE / "sources"
REPO_BLOB = "https://github.com/pie-tras/astro-research/blob/main/"

KIND_LABELS = {
    "space-telescope": "Space telescope",
    "ground-survey": "Ground survey",
    "catalog": "Archive & catalog",
}
KIND_ORDER = {"space-telescope": 0, "ground-survey": 1, "catalog": 2}
ROLE_LABELS = {
    "search": "Primary search",
    "check": "Independent check",
    "older-images": "Older images",
    "comparison": "Catalog check",
}


def load_registry():
    """Load all telescope and data-source descriptions from python/visuals/sources/*.json."""
    items = []
    for path in sorted(SOURCES_DIR.glob("*.json")):
        d = json.loads(path.read_text())
        assert d["id"] == path.stem, f"{path.name}: id {d['id']!r} must match filename"
        items.append(d)
    return items


def format_date_range(start, end):
    if not start:
        return ""
    def fmt(iso):
        s = iso.rstrip("Z")
        dt = datetime.fromisoformat(s)
        return f"{dt:%b} {dt.day}, {dt.year}"
    a = fmt(start)
    if not end:
        return a
    b = fmt(end)
    if a == b:
        return a
    if a[-4:] == b[-4:] and a[:3] == b[:3]:
        day_b = datetime.fromisoformat(end.rstrip("Z")).day
        return f"{a[:3]} {datetime.fromisoformat(start.rstrip('Z')).day}–{day_b}, {a[-4:]}"
    return f"{a} – {b}"


def scan_findings(repo):
    """Collect every finding's observations keyed by telescope/source id."""
    by_source = {}
    all_findings = []
    for f in sorted(repo.glob("*/finding.js")):
        d = json.loads(f.read_text().removeprefix("window.FINDING=").replace("<\\/", "</"))
        fid = f.parent.name
        obs = d.get("observations") or []
        all_findings.append({"id": fid, "title": d["title"], "observations": obs})
        grouped = {}
        for o in obs:
            tid = o["telescope"]
            grouped.setdefault(tid, []).append(o)
        for tid, entries in grouped.items():
            by_source.setdefault(tid, []).append({
                "id": fid,
                "title": d["title"],
                "entries": entries,
            })
    return by_source, all_findings


def escape(text):
    return html.escape(str(text), quote=True)


def render_specs_dl(src):
    cards = []
    def add(label, value, sub=None):
        if value is None or value == "":
            return
        sub_html = f"<small>{escape(sub)}</small>" if sub else ""
        cards.append(f'<div class="spec-card"><dt>{escape(label)}</dt><dd>{value}{sub_html}</dd></div>')

    add("Location / orbit", escape(src.get("location")))
    if src.get("mirror_m") is not None:
        add("Primary mirror", f'{src["mirror_m"]} m', src.get("mirror_note"))
    elif src.get("mirror_note"):
        add("Optics", escape(src["mirror_note"]))
    add("Main instrument", escape(src.get("instrument")))
    add("Detectors", escape(src.get("detectors")))
    if src.get("pixel_scale_arcsec") is not None:
        add("Pixel scale", f'{src["pixel_scale_arcsec"]} arcsec / pixel', src.get("pixel_scale_note"))
    if src.get("fov_deg2") is not None:
        add("Field of view", f'{src["fov_deg2"]} deg²', src.get("fov_note"))
    elif src.get("fov_note"):
        add("Field of view", escape(src["fov_note"]))
    if arc := src.get("archive"):
        add("Public archive", f'<a href="{escape(arc["url"])}">{escape(arc["name"])}</a>')
    return "\n".join(cards)


def render_roman_visuals(roman_findings):
    """Build the four centerpiece interactive visual blocks + MAST/tools explainer for roman.html."""
    short_labels = {
        "roman-xmm-lss-unlisted": "XMM-LSS 11 movers (all 18)",
        "roman-xmm-lss-known": "XMM-LSS 4 known (all 18)",
        "roman-lmc-variable": "LMC known binary (WFI01)",
        "roman-lmc-nineteen": "LMC 19 stars (WFI01)",
        "roman-lmc-eighteen": "LMC 18 stars (WFI01 + P1006)",
        "roman-lmc-fortytwo": "LMC 42 stars (WFI04, WFI13)",
        "roman-lmc-forty": "LMC 40 stars (WFI06, WFI08)",
    }
    wfi_btns = ['<button type="button" data-finding="all" aria-pressed="true">All findings</button>']
    for f in roman_findings:
        lbl = short_labels.get(f["id"], f["title"])
        wfi_btns.append(f'<button type="button" data-finding="{escape(f["id"])}" aria-pressed="false">{escape(lbl)}</button>')

    # Group findings by Roman program window for the clickable timeline cards
    windows_html = []
    window_defs = [
        ("window", "Sep 30 – Oct 1, 2026", "Program 1083 · Ecliptic high-cadence test",
         "3 visits (120 exposures in F106, F146, and F158) near ecliptic latitude 0°, used for early pipeline checks in this repository.",
         []),
        ("window", "Nov 9 – 10, 2026", "Program 1006 · LMC bar 8-filter commissioning",
         "24-hour multi-filter visit at −24.5° telescope roll across F062 through F213. Serves as the blind 20.5-day confirmation epoch on independent detectors.",
         ["roman-lmc-eighteen", "roman-lmc-fortytwo", "roman-lmc-forty"]),
        ("window", "Nov 17, 2026", "Program 1018 (CAR-166.0) · LMC bar 6.9-hour visit",
         "108 F146 exposures taken 12.1 days before the main run at +13° roll, confirming repeating periods across two separate nights.",
         ["roman-lmc-nineteen", "roman-lmc-eighteen", "roman-lmc-fortytwo", "roman-lmc-forty"]),
        ("window", "Nov 29 – 30, 2026", "Program 1018 (CAR-166.1) · LMC bar 21.1-hour high-cadence run",
         "Repeated 2-minute cadence F146 exposures of the crowded Large Magellanic Cloud bar — the primary discovery dataset for all five LMC variable star pages.",
         ["roman-lmc-variable", "roman-lmc-nineteen", "roman-lmc-eighteen", "roman-lmc-fortytwo", "roman-lmc-forty"]),
        ("milestone", "Dec 8, 2026", "Sun-Earth L2 quasi-halo orbit insertion",
         "Roman entered its operational halo orbit roughly 1.5 million km beyond Earth on the side away from the Sun.",
         []),
        ("window", "Dec 23 – 28, 2026", "Program 1400 · XMM-LSS 12-square-degree survey",
         "20,778 in-field exposures across all 18 WFI detectors (12 passes in F087, F106, F129, F146, and F213), uncovering 232 slow-moving solar-system bodies.",
         ["roman-xmm-lss-unlisted", "roman-xmm-lss-known"]),
    ]
    title_by_id = {f["id"]: f["title"] for f in roman_findings}
    for cls, dates, heading, desc, fids in window_defs:
        links = ""
        if fids:
            items = [f'<a href="../{escape(fid)}/index.html">{escape(title_by_id.get(fid, fid))}</a>' for fid in fids if fid in title_by_id]
            if items:
                links = '<div class="t-links">' + "".join(items) + "</div>"
        li_cls = ' class="window"' if cls == "window" else ""
        windows_html.append(
            f'<li{li_cls}><div class="t-head"><strong>{escape(heading)}</strong><span class="t-date">{escape(dates)}</span></div>'
            f'<p style="margin:0;font-size:14px;color:#d3d4d6">{escape(desc)}</p>{links}</li>'
        )

    return f'''
<section id="orbit" aria-label="Where Roman is and where it can look">
<h2 id="orbit-heading">Where Roman is &amp; where it can look</h2>
<p>Roman orbits the Sun alongside Earth from the Sun-Earth L2 point, about 1.5 million km farther out. To keep sunlight off its mirror while keeping power on its solar panels, Roman can only point between <strong>54° and 126° from the Sun</strong>. Drag the date slider or jump to one of our 2026 observing windows to see how Earth's motion opens and closes the sky.</p>
<div class="vis-card" id="roman-orbit-vis">
  <div class="vis-head">
    <h3>Sun–Earth–Roman orbital geometry &amp; Field of Regard</h3>
    <span class="scale-badge" id="orbit-scale-badge">Schematic (L2 enlarged for clarity)</span>
  </div>
  <div class="slider-row">
    <label for="orbit-day">Date in 2026:</label>
    <input id="orbit-day" type="range" min="1" max="365" value="359" aria-label="Day of year in 2026">
    <output id="orbit-date-out" for="orbit-day">Dec 25, 2026</output>
  </div>
  <div class="vis-controls" role="group" aria-label="Jump to observing windows and toggle scale">
    <button type="button" data-doy="313" aria-pressed="false">Nov 9–10 · P1006 (LMC)</button>
    <button type="button" data-doy="321" aria-pressed="false">Nov 17 · P1018 (LMC)</button>
    <button type="button" data-doy="334" aria-pressed="false">Nov 29–30 · P1018 (LMC)</button>
    <button type="button" data-doy="359" aria-pressed="true">Dec 23–28 · P1400 (XMM-LSS)</button>
    <button type="button" id="orbit-scale-btn" aria-pressed="false">Switch to true scale (L2 = 0.01 au)</button>
  </div>
  <svg class="vis-svg" viewBox="0 0 760 430" role="img" aria-label="Top-down orbital diagram of the Sun, Earth, and Roman at L2 with its 54 to 126 degree viewing zone, plus a side view showing why the Large Magellanic Cloud near the south ecliptic pole is visible all year while XMM-LSS is seasonal."></svg>
  <div class="vis-readout" id="orbit-readout" aria-live="polite" style="margin-top:14px"></div>
</div>
</section>

<section id="camera" aria-label="Wide Field Instrument 18-detector camera">
<h2 id="camera-heading">Wide Field Instrument (WFI): 18 detectors at once</h2>
<p>Roman's camera tiles 18 infrared detectors into a curved 3×6 "smiling face" covering <strong>0.281 square degrees</strong> in a single snap — roughly 100 times the sky area of JWST's NIRCam and over 200 times Hubble's infrared camera, while keeping Hubble-class sharpness (0.11 arcseconds per pixel). Highlight any finding below or overlay the full Moon, Hubble, and JWST to scale.</p>
<div class="vis-card" id="roman-wfi-vis">
  <div class="vis-head">
    <h3>WFI focal plane mosaic (WFI01–WFI18)</h3>
    <span class="scale-badge true">To scale in arcseconds</span>
  </div>
  <div class="vis-controls" role="group" aria-label="Highlight detectors by finding">
    {"".join(wfi_btns)}
  </div>
  <div class="vis-controls" role="group" aria-label="Toggle sky-size comparisons">
    <button type="button" data-overlay="moon" aria-pressed="false">Overlay full Moon (0.5°)</button>
    <button type="button" data-overlay="hubble" aria-pressed="false">Overlay Hubble WFC3/IR</button>
    <button type="button" data-overlay="jwst" aria-pressed="false">Overlay JWST NIRCam</button>
  </div>
  <svg class="vis-svg" viewBox="-1720 -1260 3440 2640" role="img" aria-label="To-scale diagram of Roman's 18 Wide Field Instrument detectors arranged in three curved rows of six, with buttons to highlight detectors used by each finding and overlay the full Moon, Hubble, and JWST."></svg>
  <div class="vis-readout" id="wfi-detail" aria-live="polite" style="margin-top:14px"></div>
  <p class="vis-note">Detector geometry follows the detector positions in STScI's Roman aperture file, as packaged in pysiaf 0.30.0 (4,088 × 4,088 active pixels, about 447" × 447" each; gaps of about 41" between columns, 79" between rows 1 and 2, and 24" between rows 2 and 3). It is drawn as seen on the sky, and turns with the telescope's roll: in our XMM-LSS images north is at the bottom. Click or tab to any detector to inspect it.</p>
</div>
</section>

<section id="filters" aria-label="Infrared filter bands">
<h2 id="filters-heading">Infrared vision: Roman's filter bands</h2>
<p>Human eyes see light from 0.38 to 0.75 micrometers (violet to red). Roman reaches far into the near-infrared, out to 2.30 micrometers. Near-infrared light passes through cosmic dust far more easily than visible light, making crowded regions like the Large Magellanic Cloud clearer while catching faint, cool outer solar-system bodies and small red stars.</p>
<div class="vis-card" id="roman-filter-vis">
  <div class="vis-head">
    <h3>WFI imaging filters (0.48–2.30 μm)</h3>
    <span class="scale-badge true">Exact STScI bandpasses</span>
  </div>
  <div class="vis-controls" role="group" aria-label="Filter chart options">
    <button type="button" data-dispersers="1" aria-pressed="false">Show Prism &amp; Grism spectroscopy bands</button>
  </div>
  <svg class="vis-svg" viewBox="0 0 760 260" role="img" aria-label="Wavelength chart comparing Roman's eight imaging filters F062 through F213 against visible human eyesight from 0.38 to 0.75 micrometers."></svg>
  <div class="vis-readout flt-detail" aria-live="polite" style="margin-top:14px"></div>
  <p class="vis-note">Click or select any filter bar to see its exact wavelength range, depth, sharpness, and how our findings use it. The extra-wide <strong>F146</strong> filter spans 0.927 to 2.000 μm — gathering more light than any narrower band for spotting faint eclipsing stars and distant movers.</p>
</div>
</section>

<section id="timeline" aria-label="2026 timeline of Roman observations">
<h2 id="timeline-heading">2026 timeline of Roman observations used here</h2>
<p>Every Roman dataset behind our current findings comes from public late-2026 commissioning and early survey programs. Follow each observing window straight to the findings built from it.</p>
<div class="vis-card" id="roman-timeline-vis">
  <div class="vis-head">
    <h3>August 2026 – January 2027</h3>
    <span class="scale-badge true">Real observation dates (UTC)</span>
  </div>
  <svg class="vis-svg" viewBox="0 0 760 228" role="img" aria-label="Timeline from August 2026 to January 2027 showing Roman's launch, commissioning, L2 arrival, and the observing windows for Programs 1083, 1006, 1018, and 1400."></svg>
  <ul class="timeline-list">
    {"".join(windows_html)}
  </ul>
</div>
</section>

<section id="archive-tools" aria-label="MAST archive and repository tools">
<h2 id="archive-heading">How we pull data from MAST: catalogs vs. images</h2>
<p>NASA hosts all public Roman data at <a href="https://roman-docs.stsci.edu/data-handbook-home/accessing-wfi-data/the-roman-archive-in-mast">MAST (the Mikulski Archive for Space Telescopes)</a>. Anyone can download both the calibrated images and the source lists — no special access is required.</p>
<div class="two-col">
  <div class="info-box">
    <h3>Source catalogs (Level-4)</h3>
    <p>For each exposure, MAST publishes a table listing every point of light detected, with its sky position, brightness, and quality flags. A catalog is roughly <strong>70 to 100 times smaller</strong> than the full image.</p>
    <p>For our XMM-LSS moving-body search, reading 20,778 in-field source catalogs took 65 GB instead of ~4.5 TB of images (6.6 TB for the full 30,924-image program) — letting one computer scan 138 million detections in minutes and download full images only for winning candidates.</p>
  </div>
  <div class="info-box">
    <h3>Calibrated images (Level-2 ASDF)</h3>
    <p>In dense star fields like the Large Magellanic Cloud bar, hundreds of thousands of stars overlap on a single detector. Standard catalog lists miss subtle brightness dips between blended neighbors.</p>
    <p>There we download the calibrated Level-2 images (~82 MB per detector exposure), align them, and subtract a sharp reference frame so that only changing stars stand out.</p>
  </div>
</div>
<h3>Open-source tools in this repository</h3>
<ul class="tools-list">
  <li><a href="{REPO_BLOB}python/roman_movers.py">roman_movers.py — MAST catalog mover pipeline</a></li>
  <li><a href="{REPO_BLOB}crates/correlate/README.md">crates/correlate — orbit tracklet linker</a></li>
  <li><a href="{REPO_BLOB}crates/diffphot/README.md">crates/diffphot — difference-imaging photometry</a></li>
  <li><a href="{REPO_BLOB}python/precovery.py">precovery.py — archival DECam orbit stacker</a></li>
  <li><a href="../methods.html">How we search (plain-English guide)</a></li>
</ul>
</section>
'''


def render_generic_filter_visual(src):
    if not src.get("filters"):
        return ""
    return f'''
<section id="filters" aria-label="Wavelength coverage and filter bands">
<h2 id="filters-heading">Wavelength coverage &amp; filter bands</h2>
<p>See which colors of light {escape(src["short_name"])} measures compared with human vision (0.38–0.75 μm). Click or focus any filter bar for details.</p>
<div class="vis-card" id="source-filter-vis">
  <div class="vis-head">
    <h3>{escape(src["short_name"])} filters</h3>
    <span class="scale-badge true">Approximate bandpass ranges</span>
  </div>
  <svg class="vis-svg" viewBox="0 0 760 220" role="img" aria-label="Wavelength coverage chart for {escape(src['name'])} filters compared with visible light."></svg>
  <div class="vis-readout flt-detail" aria-live="polite" style="margin-top:14px"></div>
</div>
</section>
'''


def render_findings_section(src, used_findings):
    if not used_findings:
        extra = ""
        if src["id"] == "ztf":
            extra = f' See our <a href="{REPO_BLOB}docs/ztf.md">ZTF technical notes</a> for how ZTF connects to our ground-space search pipelines.'
        return f'<p>No published finding page on this site uses {escape(src["short_name"])} yet. Its entry is ready in our registry as new searches come online.{extra}</p>'

    items = []
    for f in used_findings:
        # Show the strongest role badge (search > older-images > check > comparison)
        rank = {"search": 0, "older-images": 1, "check": 2, "comparison": 3}
        entries = sorted(f["entries"], key=lambda e: rank.get(e.get("role", "comparison"), 9))
        top_role = entries[0].get("role", "comparison")
        role_label = ROLE_LABELS.get(top_role, top_role)
        lines = []
        for e in entries:
            meta = []
            if e.get("program"):
                meta.append(f'Program {e["program"]}')
            if dr := format_date_range(e.get("start"), e.get("end")):
                meta.append(dr)
            if e.get("exposures"):
                meta.append(f'{e["exposures"]:,} exposures')
            if e.get("filters"):
                flts = ", ".join(e["filters"])
                meta.append(f'Filters: {flts}')
            if e.get("detectors"):
                dets = e["detectors"]
                meta.append("All 18 WFI detectors" if len(dets) == 18 else f'Detectors: {", ".join(dets[:6])}' + (f" (+{len(dets)-6} more)" if len(dets) > 6 else ""))
            meta_html = '<div class="obs-meta">' + "".join(f"<span>{escape(m)}</span>" for m in meta) + "</div>" if meta else ""
            lines.append(f'<p style="margin:6px 0 0;font-size:15px;color:#d3d4d6">{escape(e["what"])}</p>{meta_html}')
        items.append(
            f'<li><div class="finding-top"><a href="../{escape(f["id"])}/index.html">{escape(f["title"])}</a>'
            f'<span class="role-chip {escape(top_role)}">{escape(role_label)}</span></div>'
            f'{"".join(lines)}</li>'
        )
    return '<ul class="findings-list">' + "\n".join(items) + "</ul>"


def render_source_page(src, used_findings, roman_findings, used_filters):
    tpl = (HERE / "source_page.html").read_text()
    kind = src["kind"]
    kind_label = KIND_LABELS.get(kind, kind)
    is_roman = src["id"] == "roman"

    if is_roman:
        jump = (
            '<div class="jump" aria-label="Jump to section">'
            '<a href="#orbit">Where Roman is</a>'
            '<a href="#camera">18-detector camera</a>'
            '<a href="#filters">Infrared filters</a>'
            '<a href="#timeline">2026 timeline</a>'
            '<a href="#archive-tools">MAST &amp; tools</a>'
            '<a href="#findings">Findings</a>'
            '<a href="#sources">Official docs</a>'
            "</div>"
        )
        visuals = render_roman_visuals(roman_findings)
    else:
        jump_links = []
        if src.get("filters"):
            jump_links.append('<a href="#filters">Filters &amp; wavelengths</a>')
        jump_links.extend(['<a href="#how-we-use">How we use it</a>', '<a href="#findings">Findings</a>', '<a href="#sources">Official docs</a>'])
        jump = '<div class="jump" aria-label="Jump to section">' + "".join(jump_links) + "</div>"
        visuals = render_generic_filter_visual(src)

    orbit_pointing = []
    if src.get("orbit_note"):
        orbit_pointing.append(f'<p><strong>Orbit / site:</strong> {escape(src["orbit_note"])}</p>')
    if src.get("pointing_limits"):
        orbit_pointing.append(f'<p><strong>Where it can look:</strong> {escape(src["pointing_limits"])}</p>')

    facts_items = []
    for fact in src.get("facts", []):
        link = f' <a href="{escape(fact["url"])}">Source</a>' if fact.get("url") else ""
        facts_items.append(f'<li>{escape(fact["text"])}{link}</li>')
    facts_html = '<ul class="facts-list">' + "\n".join(facts_items) + "</ul>" if facts_items else ""

    official_items = [f'<li><a href="{escape(x["url"])}">{escape(x["text"])}</a></li>' for x in src.get("official_links", [])]
    official_html = '<h3>Official documentation &amp; portals</h3><ul class="links-list">' + "".join(official_items) + "</ul>" if official_items else ""

    client_data = {
        "id": src["id"],
        "name": src["name"],
        "short_name": src["short_name"],
        "filters": src.get("filters", []),
        "dispersers": src.get("dispersers", []),
        "used_filters": sorted(used_filters),
    }
    if is_roman:
        client_data["roman_findings"] = roman_findings

    data_script = (
        "<script>window.SOURCE_DATA="
        + json.dumps(client_data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
        + ";</script>"
    )

    out = tpl
    replacements = {
        "<!--NAV-->": page.nav("../"),
        "<!--TITLE-->": escape(src["name"]),
        "<!--DESCRIPTION-->": escape(src["summary"]),
        "<!--KIND_CLASS-->": escape(kind),
        "<!--KIND_LABEL-->": escape(kind_label),
        "<!--OPERATOR-->": escape(src.get("operator", "")),
        "<!--SUMMARY-->": escape(src["summary"]),
        "<!--JUMP-->": jump,
        "<!--SPECS-->": render_specs_dl(src),
        "<!--VISUALS-->": visuals,
        "<!--HOW_WE_USE-->": escape(src.get("how_we_use_it", "")),
        "<!--ORBIT_POINTING-->": "\n".join(orbit_pointing),
        "<!--SHORT_NAME-->": escape(src["short_name"]),
        "<!--FINDINGS-->": render_findings_section(src, used_findings),
        "<!--FACTS-->": facts_html,
        "<!--OFFICIAL_LINKS-->": official_html,
        "<!--DATA_SCRIPT-->": data_script,
    }
    for k, v in replacements.items():
        out = out.replace(k, v)
    return out


def render_index(registry, by_source):
    tpl = (HERE / "sources_index.html").read_text()
    roman = next((s for s in registry if s["id"] == "roman"), None)
    spotlight = ""
    if roman:
        n_roman = len(by_source.get("roman", []))
        spotlight = f'''<section class="spotlight reticle" aria-label="Featured telescope">
<div>
  <p class="eyebrow">Featured observatory · Primary dataset</p>
  <h2><a href="roman.html">{escape(roman["name"])}</a></h2>
  <p>{escape(roman["summary"])}</p>
  <p style="font-size:14px;color:var(--soft)">Explore four interactive diagrams: where Roman sits at Sun-Earth L2 and when each field is visible, its curved 18-detector camera to scale against the full Moon and Hubble, its near-infrared filters, and the 2026 observation timeline.</p>
  <a class="cta" href="roman.html">Explore Roman's orbit, camera &amp; filters &rarr;</a>
</div>
<div class="spot-stats">
  <div class="spot-stat"><b>2.4 m</b><span>Primary mirror (Hubble size)</span></div>
  <div class="spot-stat"><b>18 detectors</b><span>0.281 deg² (~200× Hubble IR)</span></div>
  <div class="spot-stat"><b>54°–126°</b><span>Allowed angle from the Sun</span></div>
  <div class="spot-stat"><b>{n_roman} findings</b><span>Built from 2026 Roman data</span></div>
</div>
</section>'''

    ordered = sorted(
        registry,
        key=lambda s: (0 if s["id"] == "roman" else 1, KIND_ORDER.get(s["kind"], 9), -len(by_source.get(s["id"], [])), s["name"]),
    )

    cards = []
    counts = {"all": len(ordered), "space-telescope": 0, "ground-survey": 0, "catalog": 0}
    for s in ordered:
        kind = s["kind"]
        counts[kind] = counts.get(kind, 0) + 1
        used = by_source.get(s["id"], [])
        n = len(used)
        usage_cls = "usage active" if n else "usage"
        usage_txt = f"Used in {n} finding{'s' if n != 1 else ''}" if n else "Ready for future searches"

        specs = []
        if s.get("mirror_m") is not None:
            specs.append(f'{s["mirror_m"]} m mirror')
        if s.get("fov_deg2") is not None:
            specs.append(f'{s["fov_deg2"]} deg² field')
        if s.get("filters"):
            specs.append(f'{len(s["filters"])} filter bands')
        if s.get("location"):
            loc_short = s["location"].split("(")[0].strip()
            specs.append(loc_short)
        specs_html = '<ul class="specs">' + "".join(f"<li>{escape(x)}</li>" for x in specs[:4]) + "</ul>" if specs else ""

        search_blob = " ".join([
            s["id"], s["name"], s["short_name"], s.get("operator", ""), s.get("location", ""),
            s.get("instrument") or "", s.get("summary", ""),
            " ".join(f["name"] for f in s.get("filters", [])),
            (s.get("archive") or {}).get("name", ""),
        ]).lower()

        cta_label = "Interactive guide &amp; specs &rarr;" if s["id"] == "roman" else "Specs &amp; findings &rarr;"
        cards.append(
            f'<article class="card" data-kind="{escape(kind)}" data-search="{escape(search_blob)}">'
            f'<div class="card-top"><span class="kind {escape(kind)}">{escape(KIND_LABELS.get(kind, kind))}</span>'
            f'<span class="{usage_cls}">{escape(usage_txt)}</span></div>'
            f'<h3><a href="{escape(s["id"])}.html">{escape(s["name"])}</a></h3>'
            f'<p class="op">{escape(s.get("operator", ""))}</p>'
            f'<p class="card-sum">{escape(s["summary"])}</p>'
            f'{specs_html}'
            f'<div class="card-foot"><a class="more" href="{escape(s["id"])}.html">{cta_label}</a></div>'
            f"</article>"
        )

    out = tpl
    for k, v in {
        "<!--NAV-->": page.nav("../", "sources/index.html"),
        "<!--SPOTLIGHT-->": spotlight,
        "<!--COUNT_ALL-->": str(counts["all"]),
        "<!--COUNT_SPACE-->": str(counts["space-telescope"]),
        "<!--COUNT_GROUND-->": str(counts["ground-survey"]),
        "<!--COUNT_CATALOG-->": str(counts["catalog"]),
        "<!--CARDS-->": "\n".join(cards),
    }.items():
        out = out.replace(k, v)
    return out


def write(repo):
    """Generate findings/visuals/sources/index.html, one page per source, and sources_vis.js."""
    registry = load_registry()
    by_source, _ = scan_findings(repo)
    out_dir = repo / "sources"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Precompute Roman WFI detector & filter summaries from finding observations
    roman_findings = []
    for f in by_source.get("roman", []):
        search_dets, check_dets, flts = set(), set(), set()
        for e in f["entries"]:
            for fl in e.get("filters", []):
                flts.add(fl)
            for det in e.get("detectors", []):
                if e.get("role") == "search":
                    search_dets.add(det)
                else:
                    check_dets.add(det)
        roman_findings.append({
            "id": f["id"],
            "title": f["title"],
            "search_detectors": sorted(search_dets),
            "check_detectors": sorted(check_dets - search_dets),
            "filters": sorted(flts),
        })

    (out_dir / "index.html").write_text(render_index(registry, by_source))
    for src in registry:
        used_findings = by_source.get(src["id"], [])
        used_filters = {fl for f in used_findings for e in f["entries"] for fl in e.get("filters", [])}
        (out_dir / f'{src["id"]}.html').write_text(render_source_page(src, used_findings, roman_findings, used_filters))
    shutil.copy(HERE / "sources_vis.js", out_dir / "sources_vis.js")
