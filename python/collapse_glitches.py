"""How often do known glitches of one detector fit a collapse shape better than an ordinary event?

    python collapse_glitches.py LIST.csv H1=FILE.hdf5 [H1=FILE.hdf5 ...] [--kinds Blip Repeating_Blips] [--out x.csv]

LIST is a Gravity Spy list (doi.org/10.5281/zenodo.5649212). See docs/collapse-bursts.md.
"""
import argparse
import csv

import numpy as np

from collapse_bursts import FS, Bank, Judge, Strain, fit, library


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("list")
    p.add_argument("files", nargs="+", help="detector=file")
    p.add_argument("--kinds", nargs="+", default=["Blip", "Repeating_Blips"])
    p.add_argument("--snr", type=float, nargs=2, default=(12, 70))
    p.add_argument("--out")
    a = p.parse_args()
    rows, spectra = library()
    judge = Judge(rows)
    listed = {round(float(g["event_time"]), 2): g for g in csv.DictReader(open(a.list))}  # some are listed many times
    out = []
    for f in a.files:
        det = Strain(*f.split("=", 1))
        bank = Bank(spectra, det.psd)
        for t, g in listed.items():
            if not (det.start + 20 < t < det.start + 4076 and g["ml_label"] in a.kinds and float(g["ml_confidence"]) > 0.9
                    and a.snr[0] < float(g["snr"]) < a.snr[1]):
                continue
            y = det.white(t)
            if y is not None:
                s = fit([bank], [y], 0, int(0.06 * FS))[0]
                best = s.argmax()
                out.append((t, g["ml_label"], round(float(np.sqrt(s[best])), 1), rows[best][0], round(float(judge.lead(s)), 1),
                            round(float(judge.lead(s) / s[best]), 3)))
                print(*out[-1], flush=True)
    lead = np.array([o[4] for o in out])
    print(f"{len(out)} glitches, {(lead > 0).sum()} fit a collapse shape better; lead / squared SNR, highest: "
          f"{sorted((o[5] for o in out), reverse=True)[:5]}")
    if a.out:
        with open(a.out, "w", newline="") as f:
            csv.writer(f).writerows([("gps", "kind", "snr", "best", "lead", "lead_over_snr2"), *out])


if __name__ == "__main__":
    main()
