"""One page that shows everything about a finding. It opens from disk, and publishes as it is."""
import json
import shutil
from pathlib import Path

import flow
from spec import slug

HERE = Path(__file__).parent


def run(spec, out):
    scene = json.loads((out / "scene.json").read_text())
    media = {}
    for i in spec.ids:
        name = slug(spec.labels[i])
        found = lambda kind: next((f"{kind}-{name}.{x}" for x in ("mp4", "gif", "png") if (out / f"{kind}-{name}.{x}").exists()), None)
        media[spec.labels[i]] = {k: found(k) for k in ("blink", "track", "curve")}
    data = {"title": spec.title, "summary": spec.raw.get("summary", ""), "field": spec.raw.get("field", spec.title), "lead": spec.labels[spec.lead],
            "scene": scene, "media": media, "flow_title": spec.raw.get("flow_title", "How this was found"),
            "flow": flow.steps(spec) if spec.raw.get("flow") else []}
    # A script and not JSON, because a page opened from disk may not fetch.
    write = lambda name, value, f: (out / f).write_text(f"window.{name}=" + json.dumps(value, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/") + "\n")
    write("FINDING", data, "finding.js")
    write("SKY", json.loads((HERE / "sky/sky.json").read_text()), "sky.js")
    title = spec.title.replace("&", "&amp;").replace("<", "&lt;")
    (out / "index.html").write_text((HERE / "page.html").read_text().replace("TITLE", title))
    shutil.copy(HERE / "page.js", out / "page.js")
