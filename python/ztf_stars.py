"""Fetch the ZTF DR24 light curves of single stars without downloading the whole files.

    python ztf_stars.py stars.csv --out data/ztf-stars

stars.csv has the columns source_id, ra and dec (degrees, near 2018). A ZTF file holds one tile of the sky in one filter, 20 to 900 MB, and has no index of
its pages. This reads the list of stars in it (a few MB), then only the pages that hold the points of the stars asked for, about 1 MB each. How often each star
was seen is known, so the lengths of the light curves in a page tell which stars it holds.

It writes small files with the names and columns of ZTF's own, for `photdata import-ztf --no-images`, and matches.csv: which ZTF star is the nearest.
"""
import argparse
import csv
import io
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import requests

ROOT = "https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24"
TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
LISTS = {"hmjd": "<f8", "mag": "<f4", "magerr": "<f4", "clrcoeff": "<f4", "catflags": "<i4"}
ONE = ["objectid", "filterid", "fieldid", "rcid", "objra", "objdec", "nepochs"]
session = requests.Session()
count = [0, 0]


def get(url, start=None, size=None, head=False):
    """Bytes of a file. None if the file does not exist."""
    for attempt in range(5):
        try:
            if head:
                r = session.head(url, timeout=60)
            else:
                r = session.get(url, headers={"Range": f"bytes={start}-{start + size - 1}"}, timeout=120)
            if r.status_code == 404:
                return None
            r.raise_for_status()
            if head:
                return int(r.headers["Content-Length"])
            if r.status_code != 206:
                raise IOError("the server ignored the range")
            count[0] += 1
            count[1] += len(r.content)
            return r.content
        except (requests.RequestException, IOError):
            if attempt == 4:
                raise
            time.sleep(2**attempt)


# Page headers are Thrift in its compact form.


def varint(b, p):
    r = s = 0
    while True:
        c = b[p]
        p += 1
        r |= (c & 127) << s
        s += 7
        if c < 128:
            return r, p


def struct(b, p, depth=0):
    out, fid = {}, 0
    while True:
        h = b[p]
        p += 1
        if h == 0:
            return out, p
        kind = h & 15
        if h >> 4:
            fid += h >> 4
        else:
            v, p = varint(b, p)
            fid = (v >> 1) ^ -(v & 1)
        if kind in (1, 2):
            out[fid] = kind == 1
        elif kind in (4, 5, 6):
            v, p = varint(b, p)
            out[fid] = (v >> 1) ^ -(v & 1)
        elif kind == 8:
            n, p = varint(b, p)
            out[fid] = b[p : p + n]
            p += n
        elif kind == 12 and depth < 3:
            out[fid], p = struct(b, p, depth + 1)
        else:
            raise ValueError("not a page header")


def header(b, p):
    """(uncompressed size, compressed size, number of values, encoding, where the data starts) of the data page at p, or None."""
    try:
        h, q = struct(b, p)
        d = h[5]
        if h[1] == 0 and 0 < h[3] <= h[2] + 100_000 and h[2] < 1 << 27 and d[1] > 0 and d[2] in (0, 2, 8) and d[3] == d[4] == 3:
            return h[2], h[3], d[1], d[2], q
    except (ValueError, IndexError, KeyError):
        pass
    return None


def hybrid(b, width, n):
    """Parquet's mix of repeated and bit-packed integers."""
    values, times, have, p, size = [], [], 0, 0, (width + 7) // 8
    while have < n:
        h, p = varint(b, p)
        k = h >> 1
        if h & 1:
            bits = np.unpackbits(np.frombuffer(b, np.uint8, k * width, p), bitorder="little").reshape(k * 8, width)
            values += (bits @ (1 << np.arange(width))).tolist()
            times += [1] * (k * 8)
            p += k * width
            k *= 8
        else:
            values.append(int.from_bytes(b[p : p + size], "little"))
            times.append(k)
            p += size
        have += k
    return np.repeat(values, times)[:n]


def decode(raw, h, kind, dictionary):
    """(values, where light curves start) of one data page."""
    size, _, n, encoding, _ = h
    b = pa.Codec("snappy").decompress(raw, size).to_pybytes()
    k = int.from_bytes(b[:4], "little")
    starts = np.flatnonzero(hybrid(b[4 : 4 + k], 1, n) == 0)
    b = b[4 + k :]
    k = int.from_bytes(b[:4], "little")
    if (hybrid(b[4 : 4 + k], 2, n) != 3).any():
        raise ValueError("missing values, which ZTF's files should not have")
    b = b[4 + k :]
    if encoding == 0:
        return np.frombuffer(b, kind, n), starts
    return dictionary()[hybrid(b[1:], b[0], n)], starts


def locate(starts, lengths):
    """Index of the first point of a page among all points of the file, from the lengths of its light curves."""
    inner = np.diff(starts)
    first = np.concatenate([[0], np.cumsum(lengths)])
    if len(inner) < 3:
        return None
    ok = np.ones(len(lengths) - len(inner) + 1, bool)
    for i in range(min(len(inner), 400)):
        ok &= lengths[i : i + len(ok)] == inner[i]
        if ok.sum() == 0:
            return None
    k = [r for r in np.flatnonzero(ok) if (lengths[r : r + len(inner)] == inner).all()]
    # Two places can look the same only if the page holds very few stars.
    return int(first[k[0]] - starts[0]) if len(k) == 1 else None


def points(url, column, kind, lengths, wanted):
    """The points of the light curves `wanted` (rows) from one column."""
    first = np.concatenate([[0], np.cumsum(lengths)])
    offset = column.dictionary_page_offset or column.data_page_offset
    size, total = column.total_compressed_size, first[-1]
    cache = {}

    def dictionary():
        if "d" not in cache:
            b = get(url, offset, min(size, 1 << 16))
            h, q = struct(b, 0)
            while q + h[3] > len(b):
                b += get(url, offset + len(b), q + h[3] - len(b))
            cache["d"] = np.frombuffer(pa.Codec("snappy").decompress(b[q : q + h[3]], h[2]).to_pybytes(), kind, h[7][1])
        return cache["d"]

    if size < 6e6:  # not worth a search
        whole = get(url, offset, size)
        h, q = struct(whole, 0)
        cache["d"] = np.frombuffer(pa.Codec("snappy").decompress(whole[q : q + h[3]], h[2]).to_pybytes(), kind, h[7][1])
        p, parts = q + h[3], []
        while p < size:
            g = header(whole, p)
            parts.append(decode(whole[g[4] : g[4] + g[1]], g, kind, dictionary)[0])
            p = g[4] + g[1]
        v = np.concatenate(parts)
        if len(v) != total:
            raise ValueError("wrong number of points")
        return [v[first[r] : first[r + 1]] for r in wanted]

    pages = {}  # start among the points -> (values, offset in the file, end in the file)

    def read_at(position):
        """Decode the first page that starts at or after a place in the file, and find which points it holds."""
        b, step = b"", 1_300_000
        p, known = position, any(position == e for _, _, e in pages.values())
        while True:
            if position + len(b) >= offset + size:
                return None
            b += get(url, position + len(b), min(step, offset + size - position - len(b)))
            at = 0
            while True:
                if not known:
                    at = b.find(b"\x15\x00\x15", at)
                if at < 0 or at >= len(b):
                    break
                h = header(b, at)
                if h and h[4] + h[1] > len(b):
                    break
                if h:
                    try:
                        v, starts = decode(b[h[4] : h[4] + h[1]], h, kind, dictionary)
                    except (pa.ArrowException, OSError, ValueError, IndexError):
                        if known:
                            raise
                        at += 1
                        continue
                    s = [k for k, (_, _, e) in pages.items() if e == position]
                    s = s[0] + len(pages[s[0]][0]) if known else locate(starts, lengths)
                    if s is None:
                        raise ValueError("cannot tell which stars a page holds")
                    if starts.size and s + starts[0] not in first:
                        raise ValueError("a page does not line up with the light curves")
                    pages[s] = (v, position + at, position + h[4] + h[1])
                    return s
                if known:
                    raise ValueError("no page where one should be")
                at += 1

    out = []
    for r in wanted:
        a, z = int(first[r]), int(first[r + 1])
        got = np.full(z - a, np.nan if kind[1] == "f" else -1, kind)
        need = a
        for turn in range(100):
            hit = [s for s, (v, _, _) in pages.items() if s <= need < s + len(v)]
            if hit:
                v = pages[hit[0]][0]
                end = min(z, hit[0] + len(v))
                got[need - a : end - a] = v[need - hit[0] : end - hit[0]]
                need = end
                if need == z:
                    break
                continue
            below = max((s for s in pages if s < need), default=None)
            above = min((s for s in pages if s > need), default=None)
            lo = (below + len(pages[below][0]), pages[below][2]) if below is not None else (0, offset)
            hi = (above, pages[above][1]) if above is not None else (total, offset + size)
            if lo[0] == need or hi[1] - lo[1] < 1_600_000:
                place = lo[1]
            else:
                # Pages near the start can be packed tighter than the rest, so halve the range now and then.
                share = 0.5 if turn % 3 == 2 else (need - lo[0]) / (hi[0] - lo[0])
                guess = lo[1] + (hi[1] - lo[1]) * share
                place = int(max(lo[1], guess - 1_000_000))
            if place == offset:  # the dictionary comes first
                b = get(url, offset, 400)
                h, q = struct(b, 0)
                place = offset + q + h[3]
                pages[0] = (np.empty(0, kind), offset, place)
            if read_at(place) is None:
                raise ValueError("ran out of pages")
        if need != z:
            raise ValueError("points not found")
        out.append(got)
    return out


class Remote(io.RawIOBase):
    """Enough of a file for pyarrow to read the footer and the short columns."""

    def __init__(self, url, size):
        self.url, self.size, self.p, self.tail = url, size, 0, get(url, max(0, size - 65536), min(size, 65536))

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.p

    def seek(self, p, whence=0):
        self.p = p + (0, self.p, self.size)[whence]
        return self.p

    def read(self, n=-1):
        n = self.size - self.p if n < 0 else min(n, self.size - self.p)
        k = self.p - (self.size - len(self.tail))
        b = self.tail[k : k + n] if k >= 0 else get(self.url, self.p, n)
        self.p += len(b)
        return b


def one_file(job):
    (field, ccd, quarter), band, stars, out, radius = job
    name = f"ztf_{field:06d}_z{band}_c{ccd:02d}_q{quarter}_dr24.parquet"
    url = f"{ROOT}/{field // 1000}/field{field:06d}/{name}"
    saved = f"{out}/{name}.json"
    if os.path.exists(saved):
        return json.load(open(saved))
    size = get(url, head=True)
    rows = []
    if size:
        f = pq.ParquetFile(Remote(url, size))
        group = f.metadata.row_group(0)
        columns = {group.column(i).path_in_schema.split(".")[0]: group.column(i) for i in range(group.num_columns)}
        t = f.read_row_group(0, columns=ONE, use_threads=False)
        ra, dec, n = (t[c].to_numpy() for c in ("objra", "objdec", "nepochs"))
        for s, r, d in stars:
            x, y = (ra - r) * math.cos(math.radians(d)) * 3600, (dec - d) * 3600
            away = np.hypot(x, y)
            for k in np.flatnonzero(away < radius):
                rows.append([s, int(t["objectid"][int(k)].as_py()), band, name, round(float(away[k]), 3), int(n[k]), int(k)])
        wanted = sorted({r[-1] for r in rows})
        if wanted:
            data = {c: t[c].take(pa.array(wanted)).combine_chunks() for c in ONE}
            for c, kind in LISTS.items():
                v = points(url, columns[c], kind, n, wanted)
                data[c] = pa.array(v, pa.list_(pa.from_numpy_dtype(np.dtype(kind))))
            if any(np.any(np.diff(v) < 0) for v in data["hmjd"].to_pylist()):
                raise ValueError(f"{name}: times out of order")
            pq.write_table(pa.table(data), f"{out}/{name}")
    json.dump(rows, open(saved, "w"))
    return rows


def run(job):
    count[:] = [0, 0]
    try:
        return one_file(job), [], tuple(count)
    except Exception as e:
        return [], [(job[0], job[1], repr(e)[:200])], tuple(count)


def tiles(stars):
    """ZTF's tiles over each star, from its list of reference images."""
    if not os.path.exists(a.tiles):
        q = "SELECT field,ccdid,qid,ra,dec,ra1,dec1,ra2,dec2,ra3,dec3,ra4,dec4 FROM ztf.ztf_current_meta_ref WHERE fid=2"
        r = requests.get(TAP, params={"QUERY": q, "FORMAT": "csv"}, timeout=600)
        r.raise_for_status()
        open(a.tiles, "w").write(r.text)
    rows = list(csv.DictReader(open(a.tiles)))
    unit = lambda r, d: np.stack([np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))], -1)
    col = lambda c: np.array([float(r[c]) for r in rows])
    centre = unit(col("ra"), col("dec"))
    corner = [unit(col(f"ra{k}"), col(f"dec{k}")) for k in (1, 2, 3, 4)]
    out = {}
    for s, r, d in stars:
        u = unit(r, d)
        n = np.flatnonzero(centre @ u > math.cos(math.radians(1)))
        side = np.array([np.cross(corner[k][n], corner[(k + 1) % 4][n]) @ u for k in range(4)])
        for i in n[(side > 0).all(0) | (side < 0).all(0)]:
            out.setdefault(tuple(int(rows[i][c]) for c in ("field", "ccdid", "qid")), []).append((s, r, d))
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stars")
    p.add_argument("--out", default="data/ztf-stars")
    p.add_argument("--bands", default="g,r")
    p.add_argument("--radius", type=float, default=1.5, help="arcsec")
    p.add_argument("--tiles", default="ztf-tiles.csv", help="ZTF's list of tiles; downloaded if it is not there, 20 MB")
    p.add_argument("--connections", type=int, default=8)
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    stars = [(r["source_id"], float(r["ra"]), float(r["dec"])) for r in csv.DictReader(open(a.stars))]
    where = tiles(stars)
    jobs = [(k, b, v, a.out, a.radius) for k, v in sorted(where.items()) for b in a.bands.split(",")]
    print(f"{len({s[0] for v in where.values() for s in v})} of {len(stars)} stars are in {len(where)} tiles, {len(jobs)} files")
    began, failed, rows, requested, received = time.time(), [], [], 0, 0
    with ProcessPoolExecutor(a.connections) as pool:
        for i, (r, problem, (n, size)) in enumerate(pool.map(run, jobs), 1):
            rows += r
            failed += problem
            requested += n
            received += size
            if i % 25 == 0 or i == len(jobs):
                print(f"{i} files, {received / 1e9:.2f} GB in {requested} requests, {time.time() - began:.0f} s, {len(failed)} failed", flush=True)
    # The nearest ZTF star in each file, unless it is nearer to another of the stars.
    best = {}
    for r in sorted(rows, key=lambda r: r[4]):
        if (r[0], r[3]) not in best and all(b[1] != r[1] for b in best.values()):
            best[r[0], r[3]] = r
    with open(f"{a.out}/matches.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["source_id", "ztf_id", "band", "file", "arcsec", "n_points"])
        w.writerows(r[:6] for r in best.values())
    for x in failed:
        print("failed, run again:", *x)
    print(f"{len(best)} light curves of {len({k[0] for k in best})} stars")
