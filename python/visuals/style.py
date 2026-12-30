"""Colours and lettering shared by every picture. One accent marks the finding, everything else is grey."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import ImageFont

GROUND, INK, SOFT, FAINT = "#0c0d10", "#f2f1ec", "#a5a8b0", "#3a3e48"
FIND = "#ff7a52"  # the finding
KNOWN = "#5fa8e8"  # an orbit, or anything else that is catalogued
FIND_RGB = (255, 122, 82)
NIGHT_RGB = ((95, 168, 232), (233, 207, 141))  # KNOWN and a yellow: the second and third night of one light curve
plt.rcParams.update({
    "figure.facecolor": GROUND, "axes.facecolor": GROUND, "savefig.facecolor": GROUND, "text.color": INK, "axes.edgecolor": FAINT,
    "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "font.size": 11, "font.family": "DejaVu Sans"})


def font(size):
    """The lettering of the animations. matplotlib brings the file, so no system font is needed."""
    return ImageFont.truetype(matplotlib.get_data_path() + "/fonts/ttf/DejaVuSans.ttf", size)


def save(fig, out, name, skydex=None):
    """PNG and SVG, and a WebP small enough for Skydex."""
    import io

    from PIL import Image

    fig.savefig(out / f"{name}.svg")
    b = io.BytesIO()
    fig.savefig(b, dpi=200)
    plt.close(fig)
    im = Image.open(b).convert("RGB")
    im.save(out / f"{name}.png", optimize=True)
    if skydex:
        small_webp(im.resize((1600, round(im.height * 1600 / im.width)), Image.LANCZOS), skydex / f"{name}.webp")


def small_webp(im, path, limit=150_000):
    """Skydex takes at most 150 KB per image."""
    for quality in range(90, 20, -8):
        im.save(path, "WEBP", quality=quality, method=6)
        if path.stat().st_size <= limit:
            return
    raise ValueError(f"{path} stays over {limit} bytes")
