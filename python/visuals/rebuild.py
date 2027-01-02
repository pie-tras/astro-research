"""Makes every page in findings/visuals again from the templates here, without the survey data.

    python python/visuals/rebuild.py [findings/visuals]

A finding's pictures and map (scene) need the data and MAST, so they stay as they are in its finding.js. Everything that needs no data is
made again: the HTML of each page, the shared scripts, the fields that come straight from its description in specs/ (text, links, log,
meaning, observations), its README, the list of findings, the methods page and the telescope pages. Run it after changing page.html,
page.js, index.html, methods.html, sources_*.html, sources/*.json or a description's text, so that no page is left behind with an older template.
"""
import json
import sys
from pathlib import Path

import flow
import page
import repo
from spec import Spec, slug

HERE = Path(__file__).parent


def load(f):
    return json.loads(f.read_text().removeprefix("window.FINDING=").replace("<\\/", "</"))


def one(folder, spec_file):
    old = load(folder / "finding.js")
    spec = Spec(spec_file, HERE)
    spec.path = spec_file.resolve().relative_to(HERE.resolve().parents[1])  # as the README names it
    base = {k: v for k, v in old.items() if k not in page.PLAIN}
    data = {**base, **page.from_spec(spec)}
    # The counts of a step can come from tables that are not here. Then the counts already on the page stay.
    try:
        data["flow"] = flow.steps(spec) if spec.raw.get("flow") else []
    except FileNotFoundError:
        counted = {s["step"]: s for s in old.get("flow", [])}
        data["flow"] = []
        for s in spec.raw.get("flow", []):
            was = counted.get(s["step"], {})
            s = {**s, "methods": flow.methods.named(s.get("methods", []))}
            if "count" in s:
                if isinstance(s["count"], dict):
                    if "count" not in was:
                        raise SystemExit(f"{folder.name}: step {s['step']!r} has a table-backed count not in existing finding.js; run with --data")
                    s["count"] = was["count"]
                else:
                    s["count"] = flow.number(s["count"])
            out = []
            for o in s.get("out", []):
                if "count" not in o:
                    out.append({**o, "count": ""})
                elif isinstance(o["count"], dict):
                    hit = [x["count"] for x in was.get("out", []) if x["why"] == o["why"] and x.get("count")]
                    if not hit:
                        raise SystemExit(f"{folder.name}: step {s['step']!r} out {o['why']!r} has a table-backed count not in existing finding.js; run with --data")
                    out.append({**o, "count": hit[0]})
                else:
                    out.append({**o, "count": flow.number(o["count"])})
            s["out"] = out
            data["flow"].append(s)
    data["methods"] = "../methods.html"
    page.script("FINDING", data, folder / "finding.js")
    (folder / "index.html").write_text(page.render(spec.title, True))
    media = {k: v for k, v in data["media"].items()}
    if (folder / "all-blink.webp").exists():
        media["all"] = "all-blink.webp"
    (folder / "README.md").write_text(repo.readme(spec, data["scene"], data["flow"], media))


def run(site):
    specs = {slug(json.loads(f.read_text())["id"]): f for f in sorted((HERE / "specs").glob("*.json"))}
    for f in sorted(site.glob("*/finding.js")):
        if f.parent.name not in specs:
            print(f"{f.parent.name}: no description in specs/, left as it is")
            continue
        one(f.parent, specs[f.parent.name])
        print(f"{f.parent.name}: made again")
    page.shared_files(site)
    repo.landing(site)


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parents[1] / "findings/visuals")
