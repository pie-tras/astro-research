#!/usr/bin/env python3
"""Write the progress page of a Gaia run on Google Cloud, and store it in a private bucket.

scripts/gcp_gaia_run.sh puts a copy of this file on the machine and runs it every five minutes, and when the run
starts, stops or ends. It only reads the run folder, and needs nothing but Python 3. The page is one file that holds its own
data. It knows when it was written, so it can say that the machine has gone quiet while the machine is off.

To look at the page of any run folder:  python3 scripts/gcp_progress.py --mount FOLDER --out page.html
(FOLDER holds `run/`, as /mnt/gaia does on the machine.)
"""

import argparse
import calendar
import fcntl
import json
import math
import os
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

METADATA = os.environ.get("GAIA_METADATA_URL", "http://metadata.google.internal/computeMetadata/v1")
STORAGE = os.environ.get("GAIA_STORAGE_URL", "https://storage.googleapis.com")
SETUP_LOG = os.environ.get("GAIA_SETUP_LOG", "/var/log/gaia-startup.log")
# What is kept of each manifest file. Raise CACHE_VERSION with any change here.
CACHE_VERSION = 1
COUNTS = ("stars", "points", "events", "events_passed", "fake_dips", "fake_dips_found", "fake_periods", "fake_periods_found")
KEEP_FREE = 20e9  # `survey` stops when less disk space than this is left
CHART_DAYS = 16


def metadata(path):
    """A value from Google's metadata server, or None away from Google Cloud."""
    request = urllib.request.Request(f"{METADATA}/{path}", headers={"Metadata-Flavor": "Google"})
    try:
        # No proxy: the address exists only inside the machine.
        with urllib.request.build_opener(urllib.request.ProxyHandler({})).open(request, timeout=3) as r:
            return r.read().decode()
    except OSError:
        return None


def key_values(path):
    try:
        lines = path.read_text().splitlines()
    except OSError:
        return {}
    return dict(line.split("=", 1) for line in lines if "=" in line)


def utc_seconds(text):
    try:
        return calendar.timegm(time.strptime(text.strip(), "%Y-%m-%dT%H:%M:%SZ"))
    except (AttributeError, ValueError):
        return None


def read_entries(folder, cache_file):
    """Every manifest file, reading only those that changed since the last time: a full run has 33,000."""
    try:
        cache = json.loads(cache_file.read_text())
        old = cache["files"] if cache["version"] == CACHE_VERSION else {}
    except (OSError, ValueError, KeyError, TypeError):
        old = {}
    new, changed = {}, False
    try:
        files = list(os.scandir(folder))
    except OSError:
        files = []
    for f in files:
        if f.name.startswith(".") or not f.name.endswith(".json"):
            continue
        try:
            stamp = f.stat().st_mtime_ns
            known = old.get(f.name)
            if known and known["stamp"] == stamp:
                new[f.name] = known
                continue
            e = json.loads(Path(f.path).read_text())
            new[f.name] = {
                "stamp": stamp, "id": e["section"], "ok": e["state"] == "done", "recipe": e["recipe"], "at": e["finished"],
                "out": sum(size for _, size in e["outputs"]), "n": [e["counts"].get(c, 0) for c in COUNTS],
                "error": (e.get("error") or "").split("\n")[0][:200],
            }
            changed = True
        except (OSError, ValueError, KeyError, TypeError):
            continue  # Removed or damaged. `survey status` reports damaged ones.
    if changed or len(new) != len(old):
        part = cache_file.with_name(cache_file.name + ".part")
        part.write_text(json.dumps({"version": CACHE_VERSION, "files": new}, separators=(",", ":")))
        part.replace(cache_file)
    return list(new.values())


def goal_of(run, mode):
    """The files this run is about: the start of the plan for a test, or one share of it."""
    try:
        ids = [line.split("\t", 1)[0] for line in (run / "plan.tsv").read_text().splitlines()]
    except OSError:
        return []
    if mode == "test":
        return ids[: math.ceil(len(ids) / 100)]
    try:
        places, of = (run / "share.txt").read_text().strip().split("/")
        first, _, last = places.partition("-")
        first, last, of = int(first), int(last or first), int(of)
        return [s for i, s in enumerate(ids) if first - 1 <= i % of <= last - 1]
    except (OSError, ValueError):
        return ids


def pace(ends):
    """Seconds per file over the newest 100, like `survey status`: a long pause counts only as a slow file."""
    ends = sorted(ends)[-100:]
    gaps = [b - a for a, b in zip(ends, ends[1:])]
    if len(gaps) < 3:
        return None
    most = 5 * max(sorted(gaps)[len(gaps) // 2], 1)
    return sum(min(g, most) for g in gaps) / len(gaps)


def bins(ends, now):
    """Files finished per stretch of time, in at most about 48 stretches."""
    ends = [t for t in ends if now - CHART_DAYS * 86400 <= t <= now]
    if not ends:
        return {"width": 600, "from": now, "n": []}
    span = now - min(ends)
    width = next((w for w in (600, 1800, 3600, 10800, 21600, 43200) if span <= 48 * w), 43200)
    start = min(ends) // width * width
    n = [0] * (int((now - start) // width) + 1)
    for t in ends:
        n[int((t - start) // width)] += 1
    return {"width": width, "from": start, "n": n}


def collect(a, now):
    mount = Path(a.mount)
    run = mount / "run"
    state = key_values(mount / ".runner-state")
    goal = set(goal_of(run, a.mode))
    entries = [e for e in read_entries(run / "manifest", mount / ".progress-cache.json") if e["id"] in goal]
    done = [e for e in entries if e["ok"]]
    # The settings of the newest file are those of this run. Files made with others will be made again.
    recipe = max(done, key=lambda e: e["at"])["recipe"] if done else None
    outdated = sum(e["recipe"] != recipe for e in done)
    done = [e for e in done if e["recipe"] == recipe]
    failed = [e for e in entries if not e["ok"]]
    left = len(goal) - len(done)
    per = pace([e["at"] for e in done])
    output = sum(e["out"] for e in done)
    try:
        disk = shutil.disk_usage(mount)
        disk = {"used": disk.used, "total": disk.total, "free": disk.free}
    except OSError:
        disk = None
    status = state.get("STATE", "setup")
    halted = (mount / ".runner-halt").exists()
    return {
        "now": now, "every": a.every, "name": a.name, "zone": a.zone, "mode": a.mode, "url": a.url,
        "state": status, "halted": halted, "failures": state.get("FAILURES"),
        "log": last_lines(status),
        "export": state.get("EXPORT_STATUS"), "upload": state.get("UPLOAD_STATUS"),
        "taken": status in ("stopping", "interrupted") and (metadata("instance/preempted") or "").strip() == "TRUE",
        "deadline": utc_seconds(metadata("instance/attributes/gaia-deadline")),
        "goal": len(goal), "done": len(done), "outdated": outdated, "failed": len(failed),
        "errors": [f"{e['id']}: {e['error']}" for e in failed[:5]],
        "since": utc_seconds(state.get("UPDATED_AT_UTC")),  # when the search was last started
        "last": max((e["at"] for e in entries), default=None), "per": per, "left_s": per * left if per else None,
        "counts": dict(zip(COUNTS, map(sum, zip(*(e["n"] for e in done))))) if done else None,
        "output": output, "output_left": output / len(done) * left if done else None, "disk": disk, "keep_free": KEEP_FREE,
        "bins": bins([e["at"] for e in entries], max(e["at"] for e in entries) if halted and entries else now),
    }


def last_lines(state):
    """The end of the log after a failure, since nobody can read it on a machine that is off."""
    if state == "setup_failed":
        command = ["tail", "-n", "25", SETUP_LOG]
    elif state in ("retrying", "failed_max_retries", "stopped_early", "stopped_unusual"):
        command = ["journalctl", "-u", "gaia-survey.service", "-n", "25", "-o", "cat", "--no-pager"]
    else:
        return ""
    try:
        return subprocess.run(command, capture_output=True, text=True, errors="replace", timeout=10).stdout[-5000:]
    except (OSError, subprocess.TimeoutExpired):
        return ""


def upload(bucket, name, page):
    token = json.loads(metadata("instance/service-accounts/default/token") or "{}").get("access_token")
    if not token:
        sys.exit("no access token from the metadata server; is this a Google Cloud machine?")
    query = urllib.parse.urlencode({"uploadType": "media", "name": name})
    request = urllib.request.Request(
        f"{STORAGE}/upload/storage/v1/b/{bucket}/o?{query}", data=page, method="POST",
        headers={"Authorization": f"Bearer {token}", "Content-Type": "text/html; charset=utf-8"},
    )
    with urllib.request.urlopen(request, timeout=15) as r:
        r.read()


PAGE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="robots" content="noindex">
<title>Gaia run</title>
<style>
:root {
  color-scheme: light dark;
  --page: #f6f6f5; --card: #fff; --ink: #191919; --soft: #666; --line: #e3e3e1;
  --blue: #257de0; --track: #cce3fd; --good: #0aac23; --warning: #fbb315; --critical: #dc3c3d;
}
@media (prefers-color-scheme: dark) {
  :root { --page: #111; --card: #191919; --ink: #efefef; --soft: #9c9c9c; --line: #333; --blue: #338ced; --track: #143256; }
}
* { box-sizing: border-box; }
body { margin: 0; background: var(--page); color: var(--ink); font: 16px/1.5 system-ui, sans-serif; }
main { max-width: 860px; margin: 0 auto; padding: 24px 16px 48px; }
h1 { font-size: 16px; font-weight: 600; margin: 0; }
h2 { font-size: 16px; font-weight: 600; margin: 0; }
p { margin: 0; }
.soft { color: var(--soft); font-size: 14px; }
.top { display: flex; flex-wrap: wrap; justify-content: space-between; gap: 4px 16px; margin-bottom: 16px; }
.card { background: var(--card); border: 1px solid var(--line); border-radius: 8px; padding: 20px; margin-bottom: 12px; }
.state { display: flex; gap: 12px; }
.state svg { flex: none; width: 24px; height: 24px; margin-top: 4px; }
.state strong { display: block; font-size: 22px; line-height: 1.4; font-weight: 600; }
code { display: block; margin-top: 12px; padding: 10px 12px; background: var(--page); border-radius: 6px; font: 13px/1.5 ui-monospace, monospace; overflow-wrap: anywhere; user-select: all; }
.big { display: flex; flex-wrap: wrap; align-items: baseline; justify-content: space-between; gap: 0 16px; }
.big b { font-size: 40px; line-height: 1.2; font-weight: 600; }
.meter { height: 8px; border-radius: 4px; background: var(--track); overflow: hidden; margin: 12px 0; }
.meter i { display: block; height: 100%; background: var(--blue); border-radius: 4px; }
.tiles { display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 12px; margin-bottom: 12px; }
.tiles .card { margin: 0; padding: 16px; }
.tiles b { display: block; font-size: 22px; font-weight: 600; }
ul { margin: 8px 0 0; padding-left: 20px; }
li { overflow-wrap: anywhere; }
#chart { position: relative; margin-top: 12px; }
#chart svg { display: block; width: 100%; height: 190px; }
#chart text { fill: var(--soft); font-size: 12px; }
#tip { position: absolute; top: 0; pointer-events: none; background: var(--ink); color: var(--card); border-radius: 6px; padding: 6px 10px; font-size: 13px; white-space: nowrap; }
details { margin-top: 12px; }
summary { cursor: pointer; }
table { border-collapse: collapse; margin-top: 8px; font-size: 14px; font-variant-numeric: tabular-nums; }
td, th { text-align: left; padding: 2px 24px 2px 0; font-weight: 400; }
th { color: var(--soft); }
a { color: inherit; }
[hidden] { display: none !important; }
</style>
</head>
<body>
<main>
<div class="top"><h1 id="title">Gaia run</h1><p class="soft"><span id="age">Last report __WHEN__</span> <a id="again" href="#" hidden>Refresh</a></p></div>
<section class="card state" role="status"><svg id="icon" viewBox="0 0 24 24" aria-hidden="true"></svg>
<div><strong id="head">__PLAIN__</strong><p id="text">If this page is much older than five minutes, the machine is off.</p><code id="command" hidden></code></div></section>
<section class="card"><div class="big"><b id="percent"></b><span id="files"></span></div>
<div class="meter"><i id="fill" style="width:0"></i></div><p class="soft" id="left"></p></section>
<section class="card" id="log" hidden><h2>End of the log</h2><code id="lines" style="white-space: pre-wrap"></code></section>
<div class="tiles" id="tiles"></div>
<section class="card" id="problems" hidden><h2>Needs attention</h2><ul></ul></section>
<section class="card" id="speed" hidden><h2 id="per"></h2><p class="soft">Gaps are times when the machine was off or waiting.</p><div id="chart"></div>
<details><summary class="soft">Show as a table</summary><table><thead><tr><th>From</th><th>Files finished</th></tr></thead><tbody></tbody></table></details></section>
</main>
<script type="application/json" id="data">__DATA__</script>
<script>
const d = JSON.parse(document.getElementById("data").textContent);
const $ = id => document.getElementById(id);
const say = (id, text) => { $(id).textContent = text; };
const count = n => n < 1e4 ? n.toLocaleString("en") : new Intl.NumberFormat("en", {notation: "compact", maximumFractionDigits: 1}).format(n);
const bytes = n => n < 1e12 ? `${(n / 1e9).toFixed(n < 1e10 ? 1 : 0)} GB` : `${(n / 1e12).toFixed(2)} TB`;
const plural = (n, word) => `${n.toLocaleString("en")} ${word}${n === 1 ? "" : "s"}`;
const span = s => s < 90 ? "a minute" : s < 5400 ? plural(Math.round(s / 60), "minute") : s < 172800 ? plural(Math.round(s / 3600), "hour") : plural(+(s / 86400).toFixed(s < 864000 ? 1 : 0), "day");
const when = t => new Date(t * 1000).toLocaleString(undefined, {weekday: "short", day: "numeric", month: "short", hour: "2-digit", minute: "2-digit"});
const icons = {
  good: '<circle cx="12" cy="12" r="11" fill="var(--good)"/><path d="M7 12.5l3.5 3.5L17 9" fill="none" stroke="#fff" stroke-width="2.5"/>',
  warning: '<path d="M12 2l11 20H1z" fill="var(--warning)"/><path d="M12 9v6m0 2v2.5" stroke="#191919" stroke-width="2.5"/>',
  critical: '<circle cx="12" cy="12" r="11" fill="var(--critical)"/><path d="M8 8l8 8m0-8l-8 8" stroke="#fff" stroke-width="2.5"/>',
};
const tool = `scripts/gcp_gaia_run.sh`, where = `--name ${d.name} --zone ${d.zone}`;

function start(now) {
  // A machine whose time limit is over, or nearly, cannot be started without a new one.
  const need = (d.left_s ?? 0) + 86400;
  const extend = d.deadline && d.deadline < now + need ? ` --extend-hours ${Math.ceil(need / 3600)}` : "";
  return `${tool} start ${where}${extend}`;
}

function status(now) {
  const age = now - d.now, quiet = age > 4 * d.every;
  const off = quiet ? " The machine is off." : "";
  const over = d.deadline && now >= d.deadline - 120;
  const fetch = `${tool} start ${where}${over ? " --extend-hours 4" : ""}\n${tool} export ${where}`;
  if (d.halted) switch (d.state) {
    case "completed": return ["good", "Finished", `Every file is searched.${off} To copy the results home:`, fetch];
    case "completed_with_failures": return ["warning", "Finished, but some files failed", `${plural(d.failed, "file")} could not be read.${off} To copy the results home:`, fetch];
    case "stopped_early": return ["warning", "Stopped early", `It reached its hour limit, ran low on disk space, or ten files in a row failed.${off} To see which:`, `${tool} start ${where}\n${tool} status ${where}`];
    case "stopped_unusual": return ["critical", "Stopped, because the results look strange", `The search checks itself, and that check failed.${off} To see why:`, `${tool} start ${where}\n${tool} status ${where}`];
    case "setup_failed": return ["critical", "Setup failed", `The search never started.${off} To see why:`, `${tool} start ${where}\n${tool} status ${where}`];
    default: return ["critical", "Stopped after repeated crashes", `The search crashed five times in a row.${off} To see why:`, `${tool} start ${where}\n${tool} status ${where}`];
  }
  if (d.state === "stopping" || d.state === "interrupted") {
    const why = d.taken ? "Google took the machine back" : over ? "The machine reached its time limit" : "The machine was told to stop";
    return ["critical", "Stopped", `${why} at ${when(d.now)}. Finished files are safe. If automatic restart is on, it comes back by itself within minutes. To start it by hand:`, start(now)];
  }
  if (quiet) return ["critical", "No report from the machine", `The last one came ${span(age)} ago. The machine is most likely off. Finished files are safe. If automatic restart is on, it comes back by itself within minutes. To start it by hand:`, start(now)];
  if (d.state === "retrying") return ["warning", "Restarting after a crash", `Crash ${d.failures} in a row. It gives up after five.`];
  if (d.state === "running") {
    const still = d.now - Math.max(d.last ?? 0, d.since ?? 0);
    if (still > Math.max(3600, 10 * (d.per ?? 0)) && d.done < d.goal && d.last) return ["warning", "Running, but no file has finished lately", `The last one was ${span(still)} ago. The download from ESA may be down; the search waits and carries on by itself.`];
    return ["good", "Searching", d.last ? `The last file finished ${when(d.last)}.` : "The first file is on its way."];
  }
  if (d.state === "setup") return ["good", "Setting up", "Installing and building the search. This takes about ten minutes."];
  return ["good", "Packing the results", "The search has ended. The machine turns itself off when the results are packed."];
}

function problems(now) {
  const out = [];
  const ended = d.halted;
  if (!ended && d.deadline > now && d.left_s && now + d.left_s > d.deadline) out.push(`The machine's time limit is ${when(d.deadline)}, before the search would finish. When the limit has stopped the machine, start it again with --extend-hours.`);
  if (!ended && d.disk && d.output_left > d.disk.free - d.keep_free) out.push(`The disk is too small: about ${bytes(d.output_left)} more is needed, and ${bytes(Math.max(0, d.disk.free - d.keep_free))} can still be used.`);
  if (d.outdated) out.push(`${plural(d.outdated, "file")} made with other settings or another version, and not counted here.`);
  if (d.failed) out.push(`${plural(d.failed, "file")} failed. The next start tries again. ${d.errors[0]}`);
  if (d.export === "failed") out.push("Packing the results failed.");
  if (d.upload === "failed") out.push("The last copy to Cloud Storage failed.");
  return out;
}

function draw() {
  const now = Date.now() / 1000, [level, head, text, command] = status(now);
  $("icon").innerHTML = icons[level];
  say("head", head); say("text", text);
  $("command").hidden = !command; $("command").style.whiteSpace = "pre-wrap"; say("command", command ?? "");
  say("age", `Last report ${when(d.now)}`);
  const list = problems(now);
  $("problems").hidden = !list.length;
  $("problems").querySelector("ul").replaceChildren(...list.map(t => Object.assign(document.createElement("li"), {textContent: t})));
  const alive = level !== "critical" && !d.halted;
  say("left", d.done >= d.goal && d.goal ? "Nothing left to search." : !d.per ? "The time left shows after the first few files."
    : alive ? `About ${span(d.left_s)} left, until ${when(d.now + d.left_s)}, at ${Math.round(d.per)} seconds per file.`
    : `About ${span(d.left_s)} of searching left once it runs again.`);
}

say("title", d.mode === "test" ? "Gaia search, 1% test" : "Gaia search, full run");
const share = d.goal ? d.done / d.goal : 0;
// Round down, so that 100% means all of them.
say("percent", d.goal ? `${(Math.floor(share * 1000) / 10).toFixed(1)}%` : "0%");
say("files", d.goal ? `${d.done.toLocaleString("en")} of ${plural(d.goal, "file")} done` : "No list of files yet");
$("fill").style.width = `${100 * share}%`;

const tile = (label, value, note) => {
  const box = document.createElement("div");
  box.className = "card";
  for (const [tag, cls, t] of [["span", "soft", label], ["b", "", value], ["span", "soft", note]]) box.append(Object.assign(document.createElement(tag), {className: cls, textContent: t}));
  $("tiles").append(box);
};
const c = d.counts;
if (c) {
  const part = (a, b) => b ? `${(100 * a / b).toFixed(1)}%` : "none";
  tile("Events that passed", count(c.events_passed), `of ${count(c.events)} found`);
  tile("Stars searched", count(c.stars), `${count(c.points)} measurements`);
  tile("Hidden test dips found", part(c.fake_dips_found, c.fake_dips), c.fake_periods ? `and ${part(c.fake_periods_found, c.fake_periods)} of test periods` : "a check that the search works");
}
if (d.disk) tile("Disk used", bytes(d.disk.used), `of ${bytes(d.disk.total)}` + (d.output_left && d.done < d.goal ? `, ${bytes(d.output_left)} to come` : ""));

const b = d.bins, unit = {600: "10 minutes", 1800: "30 minutes", 3600: "hour", 10800: "3 hours", 21600: "6 hours", 43200: "12 hours"}[b.width];
function chart() {
  const box = $("chart"), W = box.clientWidth, H = 190, L = 44, B = 24, T = 8, top = Math.max(...b.n);
  const raw = top / 3, ten = 10 ** Math.floor(Math.log10(raw)), step = Math.max(1, [1, 2, 5, 10].map(m => m * ten).find(s => s >= raw));
  const max = Math.ceil(top / step) * step, slot = (W - L) / b.n.length, w = Math.min(24, Math.max(1, slot - 2));
  const y = v => T + (H - T - B) * (1 - v / max), x = i => L + slot * i + (slot - w) / 2;
  let s = "";
  for (let v = 0; v <= max; v += step) s += `<line x1="${L}" x2="${W}" y1="${y(v)}" y2="${y(v)}" stroke="var(--line)"/><text x="${L - 8}" y="${y(v) + 4}" text-anchor="end">${v.toLocaleString("en")}</text>`;
  b.n.forEach((n, i) => {
    if (!n) return;
    const r = Math.min(4, w / 2, y(0) - y(n)), X = x(i), Y = y(n);
    s += `<path d="M${X} ${y(0)}V${Y + r}Q${X} ${Y} ${X + r} ${Y}H${X + w - r}Q${X + w} ${Y} ${X + w} ${Y + r}V${y(0)}z" fill="var(--blue)"/>`;
  });
  const long = b.width * b.n.length > 172800;
  const label = i => new Date((b.from + i * b.width) * 1000).toLocaleString(undefined, long ? {day: "numeric", month: "short"} : {hour: "2-digit", minute: "2-digit"});
  const every = Math.max(1, Math.ceil(80 / slot));
  for (let i = 0, was = ""; i < b.n.length; i += every) if (L + slot * i + 50 < W && label(i) !== was) s += `<text x="${L + slot * i}" y="${H - 6}">${was = label(i)}</text>`;
  box.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Files finished per ${unit}">${s}</svg><div id="tip" hidden></div>`;
  const tip = $("tip");
  box.onpointermove = e => {
    const i = Math.floor((e.clientX - box.getBoundingClientRect().left - L) / slot);
    tip.hidden = i < 0 || i >= b.n.length;
    if (tip.hidden) return;
    tip.textContent = `${when(b.from + i * b.width)}: ${plural(b.n[i], "file")}${i === b.n.length - 1 ? " so far" : ""}`;
    tip.style.left = `${Math.max(0, Math.min(W - tip.offsetWidth, L + slot * i - tip.offsetWidth / 2))}px`;
  };
  box.onpointerleave = () => { tip.hidden = true; };
}
if (b.n.length) {
  $("speed").hidden = false;
  say("per", `Files finished per ${unit}`);
  document.querySelector("tbody").replaceChildren(...b.n.map((n, i) => {
    const row = document.createElement("tr");
    for (const t of [when(b.from + i * b.width), n.toLocaleString("en")]) row.append(Object.assign(document.createElement("td"), {textContent: t}));
    return row;
  }).reverse());
  chart();
  addEventListener("resize", chart);
}
if (d.log) { $("log").hidden = false; say("lines", d.log); }
draw();
setInterval(draw, 30000);
if (d.url && location.protocol === "https:") {
  // Google serves the page from an address that soon expires, so load the lasting one again.
  $("again").href = d.url; $("again").hidden = false;
  setInterval(() => { if (!document.hidden) location.href = d.url; }, d.every * 1000);
}
</script>
</body>
</html>
"""


def render(data):
    # "<" cannot end the script element early when it is written as an escape.
    text = json.dumps(data, separators=(",", ":")).replace("<", "\\u003c")
    when = time.strftime("%d %B %Y, %H:%M UTC", time.gmtime(data["now"]))
    plain = f"{data['done']:,} of {data['goal']:,} files done"
    return PAGE.replace("__WHEN__", when).replace("__PLAIN__", plain).replace("__DATA__", text).encode()


def main():
    p = argparse.ArgumentParser(description="Write the progress page of a Gaia run on Google Cloud.")
    p.add_argument("--mount", default="/mnt/gaia", help="folder that holds run/ and the runner's state")
    p.add_argument("--mode", default="full", choices=["test", "full"])
    p.add_argument("--name", default="gaia-dr4-runner")
    p.add_argument("--zone", default="europe-north1-a")
    p.add_argument("--every", type=int, default=300, help="seconds between reports; four missed ones count as off")
    p.add_argument("--bucket", help="private bucket to store the page in")
    p.add_argument("--out", help="write the page to this file instead")
    a = p.parse_args()
    if not a.bucket and not a.out:
        p.error("give --bucket or --out")
    a.url = f"https://storage.cloud.google.com/{a.bucket}/{a.name}.html" if a.bucket else None
    # One at a time, so that an older report never replaces a newer one.
    with open(Path(a.mount) / ".progress.lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        page = render(collect(a, int(time.time())))
        if a.out:
            Path(a.out).write_bytes(page)
        else:
            upload(a.bucket, f"{a.name}.html", page)


if __name__ == "__main__":
    main()
