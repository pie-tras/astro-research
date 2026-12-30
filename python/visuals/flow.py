"""How a finding was made: where the data came from, what ran, what was left after each step."""
import textwrap

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

import methods
from style import FAINT, FIND, GROUND, INK, KNOWN, SOFT, save

STEP_W, SIDE_W, GAP, LINE = 5.4, 3.7, 0.62, 0.21
PANEL = "#171920"


def number(n):
    if isinstance(n, str):
        return n
    return f"{n / 1e6:,.0f} million" if n >= 1e7 else f"{n:,}"


def steps(spec):
    """The steps with every count looked up."""
    out = []
    for s in spec.raw["flow"]:
        s = dict(s)
        if "count" in s:
            s["count"] = number(spec.count(s["count"]))
        s["out"] = [{**o, "count": number(spec.count(o["count"])) if "count" in o else ""} for o in s.get("out", [])]
        s["methods"] = methods.named(s.get("methods", []))
        out.append(s)
    return out


def run(spec, out, skydex):
    todo = steps(spec)
    wrap = lambda t, n: textwrap.wrap(t, n)
    rows = []
    for s in todo:
        text, tool = wrap(s["text"], 68), wrap(s.get("tool", ""), 66)
        left = [x for f in s.get("from", []) for x in wrap(f, 38)]
        right = [x for o in s["out"] for x in wrap(f"{o['count']} {o['why']}".strip(), 38)]
        rows.append((s, text, tool, left, right, max(0.62 + LINE * (len(text) + len(tool)) + (0.42 if "count" in s else 0), 0.3 + 0.23 * max(len(left), len(right)))))
    tall = sum(r[-1] for r in rows) + GAP * (len(rows) - 1) + 1.75
    wide = 2 * SIDE_W + STEP_W + 1.9
    fig = plt.figure(figsize=(wide, tall))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, wide), ylim=(-tall, 0))
    ax.axis("off")
    x1, x2, x3 = 0.35, 0.35 + SIDE_W + 0.6, 0.35 + SIDE_W + STEP_W + 1.2
    ax.text(x1, -0.35, spec.raw.get("flow_title", "How this was found"), fontsize=17, weight="bold", va="top")
    for x, t in ((x1, "Where the data came from"), (x2, "What we ran, and what was left"), (x3, "What was set aside")):
        ax.text(x, -1.2, t, fontsize=10.5, color=SOFT, va="top")
    y = -1.6

    def box(x, w, h, edge, face):
        ax.add_patch(FancyBboxPatch((x + 0.08, y - h + 0.08), w - 0.16, h - 0.16, boxstyle="round,pad=0.08,rounding_size=0.09", ec=edge, fc=face, lw=1.2, zorder=2))

    def arrow(a, b, colour):
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=12, color=colour, lw=1.3, shrinkA=0, shrinkB=0, zorder=1))

    for k, (s, text, tool, left, right, h) in enumerate(rows):
        last = k == len(rows) - 1
        mid = y - h / 2
        box(x2, STEP_W, h, FIND if last else FAINT, PANEL)
        at = y - 0.17
        ax.text(x2 + 0.2, at, s["step"], fontsize=11.5, weight="bold", va="top")
        at -= 0.3
        ax.text(x2 + 0.2, at, "\n".join(text), fontsize=9.3, color=INK, va="top", linespacing=1.35)
        at -= LINE * len(text)
        if tool:
            ax.text(x2 + 0.2, at, "\n".join(tool), fontsize=8.6, color=SOFT, va="top", linespacing=1.35, family="DejaVu Sans Mono")
            at -= LINE * len(tool)
        if "count" in s:
            t = ax.text(x2 + 0.2, at - 0.08, s["count"], fontsize=14, weight="bold", color=FIND if last else INK, va="top")
            w = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
            ax.text(x2 + 0.32 + w, at - 0.14, s["unit"], fontsize=10, color=SOFT, va="top")
        if left:
            hh = 0.24 + 0.23 * len(left)
            ax.add_patch(FancyBboxPatch((x1 + 0.08, mid - hh / 2 + 0.08), SIDE_W - 0.16, hh - 0.16, boxstyle="round,pad=0.08,rounding_size=0.09", ec=KNOWN, fc=GROUND, lw=1.1, zorder=2))
            ax.text(x1 + 0.17, mid, "\n".join(left), fontsize=9, va="center", linespacing=1.4, zorder=3)
            arrow((x1 + SIDE_W, mid), (x2 - 0.02, mid), KNOWN)
        if right:
            ax.text(x3 + 0.08, mid, "\n".join(right), fontsize=9, color=SOFT, va="center", linespacing=1.4)
            arrow((x2 + STEP_W, mid), (x3 - 0.02, mid), FAINT)
        y -= h
        if not last:
            arrow((x2 + STEP_W / 2, y), (x2 + STEP_W / 2, y - GAP + 0.02), SOFT)
        y -= GAP
    save(fig, out, "flow", skydex)
    return todo
