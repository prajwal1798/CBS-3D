#!/usr/bin/env python3
# ================================
# FILE      : cbs_plotstyle.py
# PURPOSE   : ONE PLOT STYLE FOR EVERY CBS3D FIGURE (NASA TECHNICAL-REPORT
#             STYLE): ARIAL, REGULAR WEIGHT, BLACK AND WHITE, THIN LINES, OPEN
#             MARKERS, FULL BOX WITH INWARD MAJOR AND MINOR TICKS ON ALL FOUR
#             SIDES, NO GRID, OPAQUE LEGEND, NOTHING CROPPED.
#
# USAGE     : import cbs_plotstyle as cps
#             plt = cps.setup()                    # (cps.apply() IS THE SAME)
#             fig, ax = cps.figure()               # 3.5 x 3.0 in
#             ax.plot(x, y, **cps.line(0), label="CBS3D")
#             ax.plot(xr, yr, **cps.marker(0), label="Ghia et al. (1982)")
#             ax.set_xlabel(cps.label("x", "m"))   # NASA CONVENTION "x, m"
#             cps.legend(ax)
#             cps.save(fig, "name")                # name.pdf AND name.png
#
# RULES     : SERIES ARE TOLD APART BY LINE STYLE AND MARKER, NEVER BY COLOUR.
#             AXIS LABELS ARE SHORT WITH UNITS; NO EQUATIONS.
#             save() ALSO RECORDS THE FIGURE IN THE INDEX.md OF A
#             POST-PROCESSING FOLDER (tools/postproc_layout.py), IF ANY.
# ================================

import datetime
import os
import subprocess
import sys

# ================================
# FONT: ARIAL, ELSE A METRIC-COMPATIBLE SUBSTITUTE
# ================================
FONTS = ["Arial", "Liberation Sans", "Helvetica", "Nimbus Sans", "DejaVu Sans"]

# MARKER ORDER: STAR, SQUARE, CIRCLE, RIGHT TRIANGLE, LEFT TRIANGLE, DIAMOND
MARKERS = ["*", "s", "o", ">", "<", "D", "^", "v"]
MARKER_SIZE = {"*": 6.5, "s": 4.2, "o": 4.4, ">": 4.6, "<": 4.6, "D": 3.8, "^": 4.6, "v": 4.6}

# LINE ORDER: SOLID, DASHED, DOTTED, DASH-DOT, LONG DASH
LINES = ["-", (0, (5, 2.5)), (0, (1, 1.6)), (0, (6, 2, 1, 2)), (0, (10, 3))]


def _add_windows_arial(font_manager):
    # WSL AND WINDOWS: USE THE REAL ARIAL FROM THE WINDOWS FONT FOLDER
    for folder in ("/mnt/c/Windows/Fonts", "C:/Windows/Fonts"):
        for name in ("arial.ttf", "ariali.ttf", "arialbd.ttf", "arialbi.ttf"):
            path = os.path.join(folder, name)
            if os.path.isfile(path):
                try:
                    font_manager.fontManager.addfont(path)
                except Exception:
                    pass


def setup():
    # ================================
    # GLOBAL MATPLOTLIB SETTINGS; RETURNS pyplot
    # ================================
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    _add_windows_arial(font_manager)
    have = {f.name for f in font_manager.fontManager.ttflist}
    family = next((f for f in FONTS if f in have), "DejaVu Sans")

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": [family],
        "font.weight": "normal",
        "mathtext.fontset": "custom",
        "mathtext.rm": family,
        "mathtext.it": family + ":italic",
        "mathtext.bf": family + ":bold",
        "mathtext.cal": family,
        "mathtext.sf": family,
        "font.size": 9,
        "axes.labelsize": 10,
        "axes.labelweight": "normal",
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "axes.linewidth": 0.6,
        "axes.edgecolor": "black",
        "axes.labelcolor": "black",
        "axes.facecolor": "white",
        "figure.facecolor": "white",
        "xtick.color": "black",
        "ytick.color": "black",
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "xtick.major.size": 4.0,
        "ytick.major.size": 4.0,
        "xtick.minor.size": 2.0,
        "ytick.minor.size": 2.0,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.5,
        "ytick.minor.width": 0.5,
        "lines.linewidth": 0.8,
        "lines.color": "black",
        "axes.prop_cycle": matplotlib.cycler(color=["black"]),
        "legend.frameon": True,
        "legend.framealpha": 1.0,
        "legend.fancybox": False,
        "legend.edgecolor": "0.55",
        "legend.facecolor": "white",
        "patch.linewidth": 0.5,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.04,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    return plt


def figure(width=3.5, height=3.0):
    # ================================
    # ONE STYLED AXES
    # ================================
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(width, height))
    return fig, ax


def line(k):
    # ================================
    # k-TH LINE SERIES (CBS3D RESULTS): THIN BLACK, STYLE BY ORDER
    # ================================
    return {"color": "black", "linewidth": 0.8, "linestyle": LINES[k % len(LINES)]}


def marker(k, every=None):
    # ================================
    # k-TH MARKER SERIES (REFERENCE DATA): OPEN BLACK MARKERS, NO LINE
    # ================================
    m = MARKERS[k % len(MARKERS)]
    style = {"color": "black", "linestyle": "none", "marker": m,
             "markersize": MARKER_SIZE[m], "markerfacecolor": "white",
             "markeredgecolor": "black", "markeredgewidth": 0.7,
             "clip_on": False, "zorder": 4}
    if every:
        style["markevery"] = every
    return style


def legend(ax, loc="best", ncol=1):
    # ================================
    # OPAQUE LEGEND WITH A THIN GREY FRAME
    # ================================
    return ax.legend(loc=loc, ncol=ncol, handlelength=2.4, borderpad=0.5,
                     labelspacing=0.35, handletextpad=0.6)


# COMPATIBILITY NAMES USED BY THE POST-PROCESSING TOOLS
COLORS = ["black"] * 6
MARKERS_OPEN = MARKERS
DASHES = LINES


def apply():
    return setup()


def label(name, unit=None):
    # ================================
    # NASA CONVENTION "x, m"; DIMENSIONLESS QUANTITIES HAVE NO UNIT
    # ================================
    return name if not unit else "%s, %s" % (name, unit)


def symbol(i, size=None):
    # ================================
    # REFERENCE OR EXPERIMENT i: OPEN BLACK SYMBOL, NO LINE
    # ================================
    style = marker(i)
    # THE CALLER MAY SET ITS OWN DRAWING ORDER AND CLIPPING
    style.pop("zorder")
    style.pop("clip_on")
    if size:
        style["markersize"] = size
    return style


def colour_axis(ax, colour, side="left"):
    # TITLE, TICKS AND TICK LABELS OF ONE y-AXIS IN ONE COLOUR (BLACK BY DEFAULT)
    ax.yaxis.label.set_color(colour)
    ax.tick_params(axis="y", which="both", colors=colour)
    ax.spines[side].set_color(colour)


def twin_y(ax, colour="black"):
    # SECOND y-AXIS ON THE RIGHT; THE LEFT AXIS KEEPS ITS TICKS
    ax2 = ax.twinx()
    ax.tick_params(axis="y", which="both", right=False)
    ax2.tick_params(axis="y", which="both", direction="in", left=False, right=True)
    colour_axis(ax2, colour, "right")
    return ax2


def _git_commit():
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        return subprocess.run(["git", "-C", here, "rev-parse", "--short", "HEAD"], capture_output=True,
                              text=True, timeout=5).stdout.strip() or "unknown"
    except Exception:
        return "unknown"


def _postproc_root(path):
    d = os.path.dirname(os.path.abspath(path))
    while d and d != os.path.dirname(d):
        if os.path.exists(os.path.join(d, ".postproc_root")):
            return d
        d = os.path.dirname(d)
    return None


def save(fig, path, source=None):
    # ================================
    # path WITHOUT EXTENSION (A .png/.pdf EXTENSION IS STRIPPED): WRITES A
    # VECTOR PDF (MANUAL) AND A 300 dpi PNG (WEBSITE)
    # ================================
    stem = os.path.splitext(path)[0] if path.lower().endswith((".png", ".pdf")) else path
    os.makedirs(os.path.dirname(os.path.abspath(stem)) or ".", exist_ok=True)
    fig.savefig(stem + ".png", dpi=300)
    fig.savefig(stem + ".pdf")
    root = _postproc_root(stem)
    if root:
        rel = os.path.relpath(stem, root)
        line_ = "| `%s` | %s | %s | `%s` | %s |\n" % (
            rel, datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), source or "-",
            " ".join(os.path.basename(a) if i == 0 else a for i, a in enumerate(sys.argv)), _git_commit())
        # ONE ROW PER FIGURE: A RE-RUN REPLACES ITS OLD ROW
        index = os.path.join(root, "INDEX.md")
        rows = open(index).readlines() if os.path.exists(index) else []
        rows = [r for r in rows if not r.startswith("| `%s` |" % rel)]
        with open(index, "w") as f:
            f.writelines(rows + [line_])
    print("WROTE  : %s.png, %s.pdf" % (stem, stem))
    return stem
