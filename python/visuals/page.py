"""One page that shows everything about a finding. It opens from disk, and publishes as it is."""
import json
import shutil
from pathlib import Path

import flow
from spec import slug

HERE = Path(__file__).parent
SITE = "https://pie-tras.github.io/astro-research/findings/visuals/"  # GitHub Pages serves the main branch from its root


def write(spec, out, to, media, shared=None):
    """The page in `to`, from the scene in `out`. Pages side by side can share their script and stars, in the folder above them."""
    data = {"title": spec.title, "summary": spec.raw.get("summary", ""), "links": spec.raw.get("links", []), "kind": spec.source["kind"], "leveled": "level" in spec.source, "field": spec.raw.get("field", spec.title),
            "lead": spec.labels[spec.lead], "scene": json.loads((out / "scene.json").read_text()), "media": media,
            "flow_title": spec.raw.get("flow_title", "How this was found"), "meaning": spec.raw.get("meaning"), "log": spec.raw.get("log", []), "flow": flow.steps(spec) if spec.raw.get("flow") else [],
            "methods": "../methods.html" if shared else SITE + "methods.html"}

    def script(name, value, path):
        # A script and not JSON, because a page opened from disk may not fetch.
        path.write_text(f"window.{name}=" + json.dumps(value, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/") + "\n")

    script("FINDING", data, to / "finding.js")
    script("SKY", json.loads((HERE / "sky/sky.json").read_text()), (shared or to) / "sky.js")
    shutil.copy(HERE / "page.js", (shared or to) / "page.js")
    html = (HERE / "page.html").read_text().replace("TITLE", spec.title.replace("&", "&amp;").replace("<", "&lt;"))
    if shared:
        html = html.replace('src="sky.js"', 'src="../sky.js"').replace('src="page.js"', 'src="../page.js"')
        html = html.replace("<header>", '<header><p><a href="../index.html">All findings</a> · <a href="../methods.html">How we search</a></p>')
    (to / "index.html").write_text(html)


def run(spec, out):
    media = {}
    for i in spec.ids:
        name = slug(spec.labels[i])
        found = lambda kind: next((f"{kind}-{name}.{x}" for x in ("mp4", "gif", "png") if (out / f"{kind}-{name}.{x}").exists()), None)
        media[spec.labels[i]] = {k: found(k) for k in ("blink", "track", "curve")}
    write(spec, out, out, media)
