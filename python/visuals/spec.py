"""Reads the description of a finding. docs/visuals.md lists the fields."""
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from kepler import on_day


ROOT = Path(__file__).resolve().parents[2]


def slug(name):
    """A name that can be part of a file name."""
    return re.sub(r"[^A-Za-z0-9.-]+", "-", name).strip("-")


class Spec:
    def __init__(self, path, data):
        self.path, self.data = Path(path), Path(data)
        self.raw = json.loads(self.path.read_text())
        self.id, self.title = self.raw["id"], self.raw["title"]
        self.source = self.raw["source"]
        self.labels = {o["id"]: o.get("name", str(o["id"])) for o in self.raw["objects"]}
        self.notes = {o["id"]: o.get("note", "") for o in self.raw["objects"]}
        self.ids = list(self.labels)
        self.lead = self.raw.get("lead", self.ids[0])
        if self.lead not in self.labels:
            raise ValueError(f"lead {self.lead} is not among the objects")

    def file(self, name):
        """A path in the description: beside it, or under the data directory."""
        for base in (self.path.parent, self.data, ROOT):
            if (base / name).exists():
                return base / name
        raise FileNotFoundError(f"{name}: neither beside {self.path}, nor under {self.data}, nor in the repository")

    def table(self, name):
        f = self.file(name)
        return pd.read_parquet(f) if f.suffix == ".parquet" else pd.read_csv(f)

    def renamed(self, name):
        """A table with the column names that `columns` maps to ours. What already had one of those names gives way."""
        t, new = self.table(name), self.source.get("columns", {})
        new = {k: v for k, v in new.items() if k in t and k != v}
        return t.drop(columns=[v for v in new.values() if v in t]).rename(columns=new)

    def count(self, c):
        """A number, or the rows of a table, so that the chart cannot drift from the data."""
        if not isinstance(c, dict):
            return c
        t = self.table(c["rows"])
        return len(t.query(c["where"]) if "where" in c else t)

    def objects(self):
        """One row per object: id, name, note, ra, dec, mjd, distance_au, distance_err_au, orbit_au. Distance is missing for stars.

        distance_au comes from the images of the finding alone, orbit_au from the orbit, for those that have one."""
        if self.source["kind"] == "movers":
            t = self.table(self.source["movers"]).rename(columns={"mjd_utc": "mjd"})
        elif self.source["kind"] == "periodic":
            t = self.renamed(self.source["stars"]).rename(columns={"source_id": "id", "ra_deg": "ra", "dec_deg": "dec"})
            t["mjd"] = self.table(self.source["exposures"]).mjd_utc.median()
        else:
            run = self.source["run"]
            t = self.table(f"{run}/events.parquet").rename(columns={"event_id": "id"})
            t["mjd"] = self.table(f"{run}/images.parquet").set_index("epoch").mjd_utc.reindex(t.peak_epoch).values
        t = t[t.id.isin(self.ids)].set_index("id")
        if missing := set(self.ids) - set(t.index):
            raise ValueError(f"objects not in the source: {sorted(missing)}")
        t = t.loc[self.ids].reset_index()
        for c in ("distance_au", "distance_err_au"):
            if c not in t:
                t[c] = np.nan
        t["name"], t["note"] = t.id.map(self.labels), t.id.map(self.notes)
        t["orbit_au"] = np.nan
        if self.raw.get("orbits"):
            for w in self.table(self.raw["orbits"]).itertuples():
                t.loc[t.name == w.name, "orbit_au"] = np.linalg.norm(on_day(w, t.mjd.median())[1])
        return t
