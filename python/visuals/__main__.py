"""Every picture of a finding from one description of it. See docs/visuals.md.

    pip install -r python/visuals/requirements.txt      # ffmpeg as well, for MP4
    python python/visuals SPEC --data DATA --out OUT [--only blink where flow page] [--repo findings/visuals]

SPEC is a JSON file such as python/visuals/specs/roman-xmm-lss-unlisted.json. DATA is where its tables are. Everything goes to OUT/<id>/,
and what Skydex takes to OUT/<id>/skydex/. --repo also writes a README
with pictures and a page, small enough to commit, to findings/visuals/<id>/.
"""
import argparse
import os
import time
from pathlib import Path

import blink
import cut
import event
import flow
import fold
import page
import repo
import space
from spec import Spec

STEPS = ["blink", "where", "flow", "page"]
p = argparse.ArgumentParser(prog="visuals", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("spec", type=Path)
p.add_argument("--data", type=Path, default=Path("."))
p.add_argument("--out", type=Path, default=Path("visuals-out"))
p.add_argument("--work", type=Path, help="where downloads are kept, by default OUT/work")
p.add_argument("--only", nargs="+", choices=STEPS, default=STEPS)
p.add_argument("--repo", type=Path, help="folder in the repository for our own pages, findings/visuals")
p.add_argument("--threads", type=int, default=os.cpu_count() or 2)
a = p.parse_args()
spec = Spec(a.spec, a.data)
out, work = a.out / spec.id, a.work or a.out / "work"
skydex = out / "skydex"
for d in (skydex, work):
    d.mkdir(parents=True, exist_ok=True)
for step in STEPS:
    if step not in a.only:
        continue
    t = time.time()
    if step == "blink" and spec.source["kind"] == "movers":
        blink.run(spec, cut.fetch(spec, work), out, skydex, a.threads)
    elif step == "blink" and spec.source["kind"] == "periodic":
        fold.run(spec, work, out, skydex, a.threads)
    elif step == "blink":
        event.run(spec, out, skydex)
    elif step == "where":
        space.run(spec, work, out, skydex)
    elif step == "flow" and spec.raw.get("flow"):
        flow.run(spec, out, skydex)
    elif step == "page":
        page.run(spec, out)
    print(f"{step}: {time.time() - t:.0f} s", flush=True)
if a.repo:
    repo.run(spec, out, a.repo)
