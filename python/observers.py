"""Positions of Gaia and of the Earth every 5 days, from JPL Horizons, for the `correlate` crate.

    python observers.py > ../crates/correlate/src/observers.csv
"""
import urllib.parse
import urllib.request

EPOCH = 2455197.5


def horizons(body):
    """Rows of time, position and velocity relative to the barycentre of the solar system, on ICRS axes."""
    q = {"format": "text", "COMMAND": f"'{body}'", "CENTER": "'500@0'", "EPHEM_TYPE": "VECTORS", "START_TIME": "'2014-07-20'",
         "STOP_TIME": "'2025-02-04'", "STEP_SIZE": "'5 d'", "VEC_TABLE": "2", "OUT_UNITS": "AU-D", "REF_PLANE": "FRAME", "CSV_FORMAT": "YES"}
    with urllib.request.urlopen("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q), timeout=120) as r:
        text = r.read().decode()
    rows = text.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    return [[float(x.split(",")[0]) - EPOCH, *map(float, x.split(",")[2:8])] for x in rows]


print("# Barycentric position (au) and velocity (au/day) on ICRS axes, from JPL Horizons (Gaia -139479, geocentre 399). time is TDB, days since JD 2455197.5.")
print("time," + ",".join(f"{o}_{c}" for o in ("gaia", "earth") for c in ("x", "y", "z", "vx", "vy", "vz")))
for gaia, earth in zip(horizons("-139479"), horizons("399"), strict=True):
    assert gaia[0] == earth[0]
    print(f"{gaia[0]:g}," + ",".join(f"{x:.8f}" if i % 6 < 3 else f"{x:.10f}" for i, x in enumerate(gaia[1:] + earth[1:])))
