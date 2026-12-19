#!/usr/bin/env python3
# ================================
# FILE      : cbs_pgfplots.py
# PURPOSE   : PGFPLOTS FIGURES FOR CBS3D REPORTS. ONE FIGURE = ONE SPEC (dict):
#             render() WRITES
#               <out>.tex      STANDALONE PGFPLOTS SOURCE (EDIT, RECOMPILE, OR
#                              COPY THE tikzpicture INTO A PAPER)
#               <out>_sN.csv   THE DATA OF SERIES N, READ BY THE .tex
#               <out>.pdf      pdflatex OF THE .tex, WHEN pdflatex EXISTS
#               <out>.png      MATPLOTLIB PREVIEW IN THE SAME STYLE (ALWAYS)
#
#   STYLE     : TIMES; FULL BOX, TICKS INSIDE ON ALL SIDES, MINOR TICKS, NO GRID.
#               CBS3D       BLACK, SOLID LINE, OPEN MARKERS: CIRCLE, SQUARE,
#                           RIGHT TRIANGLE, UP TRIANGLE (IN THIS ORDER)
#               REFERENCE   RED (TEXTBOOK, DNS, EXPERIMENT): SOLID LINE AND/OR
#                           FILLED RED MARKERS (CIRCLE, SQUARE, DIAMOND, PENTAGON)
#               NEVER DASHED, DOTTED OR HATCHED. BANDS / WINDOWS ARE LIGHT FILLS.
#               LEGEND ABOVE THE AXES IN ONE ROW (TWO IF LONG), NO FRAME.
#
# SPEC      : dict(xlabel, ylabel, xmode="normal"|"log", ymode, xmin, xmax, ymin,
#                  ymax, width_cm=8, height_cm=6, legend_columns=None,
#                  series=[dict(kind="cbs"|"ref", k=0, x=[...], y=[...],
#                               label=None, line=True, marks=True, every=None)],
#                  hbands=[(y0, y1, "red")], vbands=[(x0, x1)],
#                  extra_tex=[...], extra_mpl=callable(ax))
#             LABELS ARE LaTeX (MATHS IN $...$); THE PREVIEW USES MATHTEXT.
# ================================

from __future__ import print_function

import csv
import os
import shutil
import subprocess

import numpy as np

PGF_CBS = [("o", 0), ("square", 0), ("triangle", -90), ("triangle", 0)]
PGF_REF = ["*", "square*", "diamond*", "pentagon*"]
MPL_CBS = ["o", "s", ">", "^"]
MPL_REF = ["o", "s", "D", "p"]
RED = "#d62728"

PREAMBLE = r"""\documentclass[border=3pt]{standalone}
\usepackage{mathptmx}
\usepackage{pgfplots}
\pgfplotsset{compat=1.18}
\usetikzlibrary{arrows.meta}
\begin{document}
"""


def _style_pgf(s):
    k = s.get("k", 0)
    if s["kind"] == "cbs":
        m, rot = PGF_CBS[k % len(PGF_CBS)]
        mo = "solid, fill=white" + (", rotate=%d" % rot if rot else "")
        colour = "black"
    else:
        m, mo, colour = PGF_REF[k % len(PGF_REF)], "solid, fill=red", "red"
    opt = [colour]
    opt.append("solid" if s.get("line", True) else "only marks")
    if s.get("marks", True):
        opt += ["mark=%s" % m, "mark options={%s}" % mo]
        if s.get("every"):
            opt.append("mark repeat=%d" % s["every"])
    else:
        opt.append("no markers")
    if not s.get("label"):
        opt.append("forget plot")
    return ", ".join(opt)


def _write_csv(path, x, y):
    with open(path, "w") as handle:
        w = csv.writer(handle)
        w.writerow(["x", "y"])
        for a, b in zip(x, y):
            if a is None or b is None:
                handle.write("\n")
            elif np.isfinite(a) and np.isfinite(b):
                w.writerow(["%.8g" % a, "%.8g" % b])


def nice_log_ticks(lo, hi):
    # TICKS AT 1, 2, 5 x 10^N INSIDE [LO, HI] (DENSER MANTISSAS IF THAT GIVES < 3);
    # USED WHEN A LOG AXIS SPANS < 2 DECADES, WHERE PGFPLOTS WOULD PRINT 10^2.8 STYLE LABELS
    for mantissas in ((1.0, 2.0, 5.0), (1.0, 2.0, 3.0, 5.0, 7.0), (1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0)):
        ticks = []
        for e in range(int(np.floor(np.log10(lo))) - 1, int(np.ceil(np.log10(hi))) + 1):
            for m in mantissas:
                v = m * 10.0 ** e
                if lo * 0.999 <= v <= hi * 1.001:
                    ticks.append(v)
        if len(ticks) >= 3:
            break
    return ticks


def _axis_range(spec, a):
    lo, hi = spec.get(a + "min"), spec.get(a + "max")
    vals = []
    for s in spec.get("series", []):
        v = np.array([np.nan if q is None else q for q in s[a]], float)
        vals.append(v[np.isfinite(v) & (v > 0)])
    vals = np.concatenate(vals) if vals else np.array([])
    if lo is None and vals.size:
        lo = float(vals.min())
    if hi is None and vals.size:
        hi = float(vals.max())
    return lo, hi


def _short_log_ticks(spec, a):
    if spec.get(a + "mode") != "log":
        return None
    lo, hi = _axis_range(spec, a)
    if lo is None or hi is None or lo <= 0 or np.log10(hi / lo) >= 2.0:
        return None
    t = nice_log_ticks(lo, hi)
    return t if len(t) >= 2 else None


def tex_axis(spec, out):
    base = os.path.basename(out)
    keys = ["width=%gcm" % spec.get("width_cm", 8.0), "height=%gcm" % spec.get("height_cm", 6.0),
            "scale only axis", "tick align=inside", "tick pos=both", "minor tick num=1",
            "tick label style={font=\\small}", "label style={font=\\normalsize}",
            "line width=0.6pt", "mark size=2.0pt", "unbounded coords=jump",
            "legend style={at={(0.5,1.02)}, anchor=south, draw=none, fill=none, font=\\small, "
            "/tikz/every even column/.append style={column sep=8pt}}",
            "legend cell align=left",
            "xlabel={%s}" % spec.get("xlabel", ""), "ylabel={%s}" % spec.get("ylabel", "")]
    nlab = sum(1 for s in spec.get("series", []) if s.get("label"))
    cols = spec.get("legend_columns") or (nlab if nlab <= 4 else (nlab + 1) // 2)
    keys.append("legend columns=%d" % max(cols, 1))
    for k in ("xmode", "ymode"):
        if spec.get(k) == "log":
            keys.append("%s=log" % k)
            keys.append("log basis %s=10" % k[0])
            t = _short_log_ticks(spec, k[0])
            if t:
                keys.append("%stick={%s}" % (k[0], ",".join("%g" % v for v in t)))
                keys.append("%sticklabels={%s}" % (k[0], ",".join("%g" % v for v in t)))
    for k in ("xmin", "xmax", "ymin", "ymax"):
        if spec.get(k) is not None:
            keys.append("%s=%g" % (k, spec[k]))
    keys += spec.get("axis_keys", [])
    lines = [r"\begin{tikzpicture}", r"\begin{axis}[" + ",\n  ".join(keys) + "]"]
    for y0, y1, colour in spec.get("hbands", []):
        lines.append(r"\fill[%s!12] ({rel axis cs:0,0} |- {axis cs:0,%g}) rectangle ({rel axis cs:1,0} |- {axis cs:0,%g});"
                     % ("red" if colour == "red" else "black", y0, y1))
    for x0, x1 in spec.get("vbands", []):
        lines.append(r"\fill[black!8] ({axis cs:%g,0} |- {rel axis cs:0,0}) rectangle ({axis cs:%g,0} |- {rel axis cs:0,1});"
                     % (x0, x1))
    for i, s in enumerate(spec.get("series", [])):
        name = "%s_s%d.csv" % (base, i)
        _write_csv(os.path.join(os.path.dirname(os.path.abspath(out)), name), s["x"], s["y"])
        lines.append(r"\addplot[%s] table[x=x, y=y, col sep=comma, empty line=jump] {%s};" % (_style_pgf(s), name)
                     + (r" \addlegendentry{%s}" % s["label"] if s.get("label") else ""))
    lines += spec.get("extra_tex", [])
    lines += [r"\end{axis}", r"\end{tikzpicture}"]
    return "\n".join(lines) + "\n"


def _pdflatex(out):
    if shutil.which("pdflatex") is None:
        return None
    folder = os.path.dirname(os.path.abspath(out))
    r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", os.path.basename(out) + ".tex"],
                       cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        print("WARNING: pdflatex FAILED FOR %s.tex (SEE %s.log)" % (out, out))
        return None
    for ext in (".aux", ".log"):
        if os.path.exists(out + ext):
            os.remove(out + ext)
    return out + ".pdf"


def mpl_setup():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["Times New Roman", "Nimbus Roman", "Liberation Serif",
                                               "DejaVu Serif"],
        "mathtext.fontset": "stix", "font.size": 10, "axes.labelsize": 11, "legend.fontsize": 9,
        "xtick.labelsize": 9, "ytick.labelsize": 9, "axes.linewidth": 0.6, "lines.linewidth": 0.8,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "xtick.minor.visible": True, "ytick.minor.visible": True, "legend.frameon": False,
        "savefig.dpi": 300, "savefig.bbox": "tight", "pdf.fonttype": 42})
    return plt


def _mpl_label(t):
    return t.replace(r"\,", " ").replace(r"\%", "%") if t else t


def mpl_axis(spec, ax):
    for y0, y1, colour in spec.get("hbands", []):
        ax.axhspan(y0, y1, color=(RED if colour == "red" else "black"), alpha=0.12, lw=0, zorder=0)
    for x0, x1 in spec.get("vbands", []):
        ax.axvspan(x0, x1, color="black", alpha=0.08, lw=0, zorder=0)
    for s in spec.get("series", []):
        k = s.get("k", 0)
        ref = s["kind"] != "cbs"
        st = dict(color=RED if ref else "black", linestyle="-" if s.get("line", True) else "none", lw=0.8)
        if s.get("marks", True):
            st.update(marker=(MPL_REF if ref else MPL_CBS)[k % 4], markersize=4.5,
                      markerfacecolor=RED if ref else "white", markeredgecolor=RED if ref else "black",
                      markeredgewidth=0.7, markevery=s.get("every"))
        x = np.array([np.nan if v is None else v for v in s["x"]], float)
        y = np.array([np.nan if v is None else v for v in s["y"]], float)
        ax.plot(x, y, label=_mpl_label(s.get("label")), **st)
    if spec.get("xmode") == "log":
        ax.set_xscale("log")
    if spec.get("ymode") == "log":
        ax.set_yscale("log")
    for a in ("x", "y"):
        t = _short_log_ticks(spec, a)
        if t:
            getattr(ax, "set_%sticks" % a)(t)
            getattr(ax, "set_%sticklabels" % a)(["%g" % v for v in t])
            from matplotlib.ticker import NullFormatter
            getattr(ax, "%saxis" % a).set_minor_formatter(NullFormatter())
    ax.set_xlim(spec.get("xmin"), spec.get("xmax"))
    ax.set_ylim(spec.get("ymin"), spec.get("ymax"))
    ax.set_xlabel(_mpl_label(spec.get("xlabel", "")))
    ax.set_ylabel(_mpl_label(spec.get("ylabel", "")))
    nlab = sum(1 for s in spec.get("series", []) if s.get("label"))
    if nlab:
        cols = spec.get("legend_columns") or (nlab if nlab <= 4 else (nlab + 1) // 2)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=cols, handlelength=2.2,
                  columnspacing=1.2, borderaxespad=0.0)
    if spec.get("extra_mpl"):
        spec["extra_mpl"](ax)


def render(spec, out):
    with open(out + ".tex", "w") as handle:
        handle.write(PREAMBLE + tex_axis(spec, out) + r"\end{document}" + "\n")
    pdf = _pdflatex(out)
    plt = mpl_setup()
    fig, ax = plt.subplots(figsize=(spec.get("width_cm", 8.0) / 2.54 + 0.9, spec.get("height_cm", 6.0) / 2.54 + 0.9))
    mpl_axis(spec, ax)
    fig.savefig(out + ".png")
    if pdf is None:
        fig.savefig(out + ".pdf")
    plt.close(fig)
    return out
