#!/usr/bin/env python3
"""Copies the DECam detector images that can show our Roman movers from NOIRLab's public archive to a Google Cloud bucket.

For Google Cloud Shell; needs only Python and gcloud. NOIRLab's archive does not answer our Claude cloud sessions, Google's storage does.
The bucket is readable by anyone who knows its name (everything in it is public data) and deletes its files after 30 days.
Safe to stop and run again: what is already copied is skipped.

  python3 decam_relay.py --list      only count images, creates nothing
  python3 decam_relay.py             copy them, 8 GB at most
  python3 decam_relay.py --older     the same for RXL0182 in images from 2012 to May 2024
"""
import argparse, bisect, collections, concurrent.futures as cf, csv, datetime as dt, gzip, io, json, os, pathlib, re, secrets, subprocess, sys, tempfile, threading, time
import urllib.request

ARCHIVE = os.environ.get("DECAM_ARCHIVE", "https://astroarchive.noirlab.edu")
PATHS = "https://raw.githubusercontent.com/pie-tras/astro-research/refs/heads/claude/project-thread-vc07wg/python/decam_paths.json.gz"
SEASONS = [("2024-06-01", "2024-08-31"), ("2024-09-01", "2024-10-31"), ("2024-11-01", "2025-03-31"),
           ("2025-06-01", "2025-08-31"), ("2025-09-01", "2025-10-31"), ("2025-11-01", "2026-03-31"), ("2026-06-01", "2026-12-30")]
OLDER = [(f"{y}-{a}", f"{y + (b < a)}-{b}") for y in range(2012, 2024) for a, b in (("06-01", "08-31"), ("09-01", "10-31"), ("11-01", "03-31"))]
FIELDS = ["md5sum", "dateobs_center", "caldat", "ifilter", "exposure", "proposal", "archive_filename", "release_date", "depth", "seeing",
          "hdu:hdu_idx", "hdu:ra_min", "hdu:ra_max", "hdu:dec_min", "hdu:dec_max"]
MARGIN = 0.004  # degrees


def http(url, data=None, tries=4, timeout=120):
    for n in range(tries):
        try:
            head = {"Content-Type": "application/json"} if data else {}
            with urllib.request.urlopen(urllib.request.Request(url, data, head), timeout=timeout) as r:
                return r.read()
        except OSError as e:
            if n == tries - 1:
                raise RuntimeError(f"{url[:90]}: {e}") from e
            time.sleep(3 * 2**n)


def mjd(iso):
    t = dt.datetime.fromisoformat(re.sub(r"(\.\d{1,6})\d*", r"\1", iso.rstrip("Z").replace("+00:00", "")))
    return (t - dt.datetime(1858, 11, 17)).total_seconds() / 86400


def places(grid, path, m):
    """Where each sampled orbit is at one time."""
    k = min(max(bisect.bisect(grid, m) - 1, 0), len(grid) - 2)
    f = (m - grid[k]) / (grid[k + 1] - grid[k])
    return [[a + f * (b - a) for a, b in zip(path[c][k], path[c][k + 1])] for c in ("ra", "dec")]


def listing(name, grid, path, season):
    lo, hi = season
    k = [i for i, g in enumerate(grid) if mjd(lo) - 5 <= g <= mjd(hi) + 5]
    if not k:
        return []
    ra, dec = ([v for i in k for v in path[c][i]] for c in ("ra", "dec"))
    ask = {"outfields": FIELDS, "search": [
        ["instrument", "decam"], ["proc_type", "instcal"], ["prod_type", "image"], ["caldat", lo, hi],
        ["hdu:ra_center", min(ra) - .18, max(ra) + .18], ["hdu:dec_center", min(dec) - .1, max(dec) + .1]]}
    rows = json.loads(http(f"{ARCHIVE}/api/adv_search/find/?rectype=hdu&limit=100000", json.dumps(ask).encode()))[1:]
    if len(rows) >= 99999:
        sys.exit(f"{name} {lo}: the archive cut the list off")
    # Reprocessed images are listed once per version: keep the newest.
    newest = {}
    for r in rows:
        v = int((re.search(r"_v(\d+)", r["archive_filename"]) or [0, "-1"])[1])
        newest[r["dateobs_center"]] = max(newest.get(r["dateobs_center"], (-9, "")), (v, r["md5sum"]))
    today, out, where = dt.date.today().isoformat(), [], {}
    for r in rows:
        when = r["dateobs_center"]
        band = r["ifilter"].split()[0]
        if newest[when][1] != r["md5sum"] or band not in ("g", "r", "i", "z", "VR") or float(r["exposure"]) < 30 or r["release_date"][:10] > today:
            continue
        if when not in where:
            where[when] = places(grid, path, mjd(when))
        x, y = where[when]
        a, b, c, d = (float(r[f"hdu:{q}"]) for q in ("ra_min", "ra_max", "dec_min", "dec_max"))
        share = sum(a - MARGIN < p < b + MARGIN and c - MARGIN < q < d + MARGIN for p, q in zip(x, y)) / len(x)
        if share >= 0.003:
            out.append({"object": name, "mjd": f"{mjd(when):.6f}", "band": band, "share": f"{share:.3f}", "file": f"{r['md5sum']}_{r['hdu:hdu_idx']}.fits",
                        **{f.replace("hdu:", ""): r[f] for f in FIELDS}})
    return out


def gcloud(*a, ok=False):
    r = subprocess.run(["gcloud", *a], capture_output=True, text=True, stdin=subprocess.DEVNULL)
    if r.returncode and not ok:
        sys.exit(f"gcloud {' '.join(a[:3])} failed:\n{r.stderr.strip()}")
    return r.stdout.strip() if r.returncode == 0 else ""


def bucket():
    project = gcloud("config", "get-value", "project")
    if not project or project == "(unset)":
        sys.exit("No project is set. Run: gcloud config set project YOUR_PROJECT_ID   and start this again.")
    old = [b for b in gcloud("storage", "buckets", "list", "--format=value(name)").split() if b.startswith("decam-relay-")]
    name = f"gs://{old[0]}" if old else f"gs://decam-relay-{secrets.token_hex(6)}"
    if not old:
        print(f"Making {name} in project {project}")
        gcloud("storage", "buckets", "create", name, "--location=us-central1", "--uniform-bucket-level-access")
    # Repeated on every run, in case an earlier one stopped half way.
    with tempfile.NamedTemporaryFile("w", suffix=".json") as f:
        json.dump({"rule": [{"action": {"type": "Delete"}, "condition": {"age": 30}}]}, f)
        f.flush()
        gcloud("storage", "buckets", "update", name, f"--lifecycle-file={f.name}")
    gcloud("storage", "buckets", "add-iam-policy-binding", name, "--member=allUsers", "--role=roles/storage.objectViewer")
    return name


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--list", action="store_true", help="only count the images")
    p.add_argument("--max-gb", type=float, default=8, help="stop after this much (default 8)")
    p.add_argument("--older", action="store_true", help="RXL0182 from 2012 to May 2024")
    p.add_argument("--paths", help="a local copy of the orbit file")
    a = p.parse_args()
    d = json.loads(gzip.decompress(pathlib.Path(a.paths).read_bytes() if a.paths else http(PATHS.replace(".json", "_older.json") if a.older else PATHS)))
    print("Asking the DECam archive which images cover the possible paths ...", flush=True)
    jobs = [(n, d["mjd"], q, s) for n, q in d["paths"].items() for s in (OLDER if a.older else SEASONS)]
    with cf.ThreadPoolExecutor(3) as ex:
        rows = [r for f in [ex.submit(listing, *j) for j in jobs] for r in f.result()]
    rows.sort(key=lambda r: (r["object"], r["mjd"]))
    for n in d["paths"]:
        q = [r for r in rows if r["object"] == n]
        print(f"{n}: {len(q)} detector images, {len({r['mjd'] for r in q})} exposures, {len({r['caldat'] for r in q})} nights,",
              dict(collections.Counter(r["band"] for r in q)))
    files = {r["file"]: r for r in rows}
    if a.list or not files:
        return
    to = bucket()
    here = {u.rsplit("/", 1)[1] for u in gcloud("storage", "ls", f"{to}/images/", ok=True).split() if u.endswith(".fits")}
    todo = [r for f, r in files.items() if f not in here]
    print(f"{len(files) - len(todo)} already copied, {len(todo)} to go", flush=True)
    size, done, lost, lock = 0, 0, [], threading.Lock()
    with tempfile.TemporaryDirectory(dir="/tmp") as tmp:
        table = pathlib.Path(tmp, "images_older.csv" if a.older else "images.csv")
        with table.open("w", newline="") as f:
            w = csv.DictWriter(f, rows[0].keys())
            w.writeheader()
            w.writerows(rows)
        gcloud("storage", "cp", str(table), f"{to}/{table.name}")

        def fetch(r):
            nonlocal size
            with lock:
                if size > a.max_gb * 1e9:
                    return None
            try:
                # hdu_idx does not count the primary header, so one more.
                b = http(f"{ARCHIVE}/api/retrieve/{r['md5sum']}/?hdus=0,{int(r['hdu_idx']) + 1}", timeout=180)
                if not b.startswith(b"SIMPLE") or len(b) % 2880:
                    raise RuntimeError("not a whole FITS file")
            except RuntimeError as e:
                with lock:
                    lost.append(f"{r['file']}: {e}")
                return None
            f = pathlib.Path(tmp, r["file"])
            f.write_bytes(b)
            with lock:
                size += len(b)
            return f

        # In batches, so that the small disk of Cloud Shell never fills up.
        with cf.ThreadPoolExecutor(4) as ex:
            for k in range(0, len(todo), 40):
                got = [f for f in ex.map(fetch, todo[k:k + 40]) if f]
                if got:
                    gcloud("storage", "cp", *map(str, got), f"{to}/images/")
                    for f in got:
                        f.unlink()
                done += len(got)
                print(f"{done} of {len(todo)} copied, {size / 1e9:.2f} GB", flush=True)
                if size > a.max_gb * 1e9:
                    print(f"Stopped at --max-gb {a.max_gb:g}")
                    break
    for x in lost[:10]:
        print("Missed", x)
    if done < len(todo):
        print(f"{len(todo) - done} not copied. Run the same command again to fetch the rest.")
    print(f"\nDone. Paste this line to Claude:\n{to}")


if __name__ == "__main__":
    main()
