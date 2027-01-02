"""One page that shows everything about a finding. It opens from disk, and publishes as it is."""
import html
import json
import shutil
from pathlib import Path

from spec import slug

HERE = Path(__file__).parent
SITE = "https://pie-tras.github.io/astro-research/findings/visuals/"  # GitHub Pages serves the main branch from its root
# Fields of the description that need no data, copied as they are. `rebuild.py` refreshes them in pages that are already made.
PLAIN = ("observations", "topic", "known", "status", "skydex_count")
# Scripts that pages side by side share, in the folder above them. Each is copied from here.
SHARED_SCRIPTS = ("sky.js", "page.js", "observatory.js", "glossary.js")
# Shared by every page of the site, also the list of findings and the methods page.
SHARED_FILES = ("site.css", "glossary.js", "favicon.svg")


def from_spec(spec):
    """What the page takes straight from the description, without any table."""
    d = {"title": spec.title, "summary": spec.raw.get("summary", ""), "links": spec.raw.get("links", []), "kind": spec.source["kind"], "leveled": "level" in spec.source,
         "field": spec.raw.get("field", spec.title), "lead": spec.labels[spec.lead], "flow_title": spec.raw.get("flow_title", "How this was found"),
         "meaning": spec.raw.get("meaning"), "log": spec.raw.get("log", [])}
    d.update({k: spec.raw[k] for k in PLAIN if k in spec.raw})
    return d


def script(name, value, path):
    # A script and not JSON, because a page opened from disk may not fetch.
    path.write_text(f"window.{name}=" + json.dumps(value, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/") + "\n")


# The menu at the top of every page: label and path from the folder of the findings. Add a line for a new kind of page.
NAV = [("Findings", "index.html"), ("Telescopes & data", "sources/index.html"), ("How we search", "methods.html"), ("Glossary", "glossary.html")]


def nav(root, here=None):
    """The menu, with links that start at `root` ("" or "../"). `here` is the path of the page it is on."""
    links = "".join(f'<a href="{root}{path}"' + (' aria-current="page"' if path == here else "") + f">{html.escape(label)}</a>" for label, path in NAV)
    return f'<nav class="site" aria-label="Site">{links}</nav>'


def render(title, shared):
    """The page itself, from page.html. Everything it shows comes from finding.js."""
    html = (HERE / "page.html").read_text().replace("TITLE", title.replace("&", "&amp;").replace("<", "&lt;"))
    if shared:
        for name in SHARED_SCRIPTS:
            html = html.replace(f'src="{name}"', f'src="../{name}"')
        html = html.replace('href="site.css"', 'href="../site.css"')
        html = html.replace('href="favicon.svg"', 'href="../favicon.svg"')
    return html.replace("<!--NAV-->", nav("../") if shared else "")


def shared_files(to):
    script("SKY", json.loads((HERE / "sky/sky.json").read_text()), to / "sky.js")
    for name in {*SHARED_SCRIPTS, *SHARED_FILES} - {"sky.js"}:
        shutil.copy(HERE / name, to / name)


def write(spec, out, to, media, shared=None):
    """The page in `to`, from the scene in `out`. Pages side by side can share their script and stars, in the folder above them."""
    import flow

    data = {**from_spec(spec), "scene": json.loads((out / "scene.json").read_text()), "media": media, "flow": flow.steps(spec) if spec.raw.get("flow") else [],
            "methods": "../methods.html" if shared else SITE + "methods.html"}
    script("FINDING", data, to / "finding.js")
    shared_files(shared or to)
    (to / "index.html").write_text(render(spec.title, shared))


def run(spec, out):
    media = {}
    for i in spec.ids:
        name = slug(spec.labels[i])
        found = lambda kind: next((f"{kind}-{name}.{x}" for x in ("mp4", "gif", "png") if (out / f"{kind}-{name}.{x}").exists()), None)
        media[spec.labels[i]] = {k: found(k) for k in ("blink", "track", "curve")}
    write(spec, out, out, media)
