#!/usr/bin/env python3
# ================================
# FILE      : plot_tmax_history.py
# PURPOSE   : PUBLICATION FIGURES FROM THE MAXIMUM-TEMPERATURE HISTORY OF A
#             PULSED-HEATING RUN (CSV: time_s,iteration,dt_s,Tmax_K).
#
#             FIGURE 1  HEATING FACTOR f(t) AND T_max(t), WITH THE PULSE
#                       PHASES, THE STARTING STEADY STATE, THE FINAL PLATEAU
#                       AND THE COLDEST POINT OF THE DWELL MARKED.
#             FIGURE 2  NORMALISED COOLING AND REHEATING RESPONSES WITH
#                       SINGLE-EXPONENTIAL FITS (TIME CONSTANTS).
#
#             THE FITS T(t) = T_inf + A exp(-(t - t_s)/tau) USE THE DATA FROM
#             10 s AFTER THE POWER REACHES ITS NEW LEVEL (t_s) TO THE END OF
#             THE PHASE, SO THE SHORT LAG RIGHT AFTER THE SWITCH IS EXCLUDED.
#
# USAGE     : python3 tools/plot_tmax_history.py Tmax_history.csv
#                 [--pulse cases/blanket_slice/pulse_600s.txt]
#                 [--t-steady 437.06] [--t-inlet 298.15]
#                 (--postproc ROOT | --out figures/tmax)
#
# OUTPUT    : --postproc ROOT (postproc_layout.py, CASE blanket):
#               ROOT/D_engineering/D1_tmax_history.png/.pdf
#               ROOT/D_engineering/D1b_tmax_time_constants.png/.pdf
#               ROOT/data/D1_tmax_summary.txt (NUMBERS QUOTED IN THE FIGURES)
#             --out STEM: STEM_history, STEM_time_constants, STEM_summary.txt
#             STYLE: cbs_plotstyle.py (NASA / TECPLOT)
# ================================

from __future__ import print_function

import argparse
import os

import sys

import numpy as np
from scipy.optimize import curve_fit

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cbs_plotstyle as ps  # noqa: E402
import postproc_layout as layout  # noqa: E402

plt = ps.apply()
INK = ps.COLORS[0]
RED = ps.COLORS[1]
BLUE = ps.COLORS[2]
DWELL = "#e6e6e6"
RAMP = "#f3f3f3"


def read_history(path):
    d = np.genfromtxt(path, delimiter=",", names=True)
    t = np.asarray(d["time_s"], float)
    T = np.asarray(d["Tmax_K"], float)
    o = np.argsort(t, kind="stable")
    t, T = t[o], T[o]
    keep = np.r_[True, np.diff(t) > 0.0]
    return t[keep], T[keep]


def read_pulse(path):
    rows = []
    for line in open(path):
        s = line.split("#")[0].strip()
        if s:
            rows.append([float(v) for v in s.split()[:2]])
    return np.array(rows)


def fit_phase(t, T, t_switch, t_end, lag=10.0, p0=None):
    m = (t >= t_switch + lag) & (t <= t_end)

    def model(tt, Tinf, A, tau):
        return Tinf + A * np.exp(-(tt - t_switch) / tau)

    p, _ = curve_fit(model, t[m], T[m], p0=p0, maxfev=20000)
    r = T[m] - model(t[m], *p)
    return dict(Tinf=p[0], A=p[1], tau=p[2], rms=float(np.sqrt(np.mean(r ** 2))),
                maxres=float(np.abs(r).max()), model=model, p=p,
                t_switch=t_switch, t_end=t_end, lag=lag)


def shade_phases(ax, pulse):
    # RAMP DOWN, DWELL, RAMP UP FROM THE PULSE TABLE (f = 1 -> 0 -> 1)
    tt, ff = pulse[:, 0], pulse[:, 1]
    for i in range(len(tt) - 1):
        a, b = tt[i], tt[i + 1]
        if ff[i] == 0.0 and ff[i + 1] == 0.0:
            ax.axvspan(a, b, color=DWELL, lw=0, zorder=0)
        elif ff[i] != ff[i + 1]:
            ax.axvspan(a, b, color=RAMP, lw=0, zorder=0)


def figure_history(t, T, pulse, cool, heat, T_steady, T_inlet, out):
    t_end = pulse[-1, 0]
    i_min = int(np.argmin(T))
    plateau = heat["Tinf"]

    fig, (ax0, ax1) = plt.subplots(
        2, 1, figsize=(8.0, 6.4), sharex=True,
        gridspec_kw=dict(height_ratios=[1, 3.0], hspace=0.06))

    # ---- (a) HEATING FACTOR
    shade_phases(ax0, pulse)
    ax0.plot(pulse[:, 0], pulse[:, 1], color=INK, lw=2.0, solid_joinstyle="miter")
    ax0.set_ylim(-0.15, 1.35)
    ax0.set_yticks([0, 1])
    ax0.minorticks_off()
    ax0.tick_params(axis="x", which="minor", bottom=True, top=True)
    ax0.set_ylabel("f")
    ax0.text(5, 1.1, "full power", ha="left", va="bottom", fontsize=10)
    ax0.text(150, 0.1, "dwell, no heating", ha="center", va="bottom", fontsize=10)
    ax0.text(435, 1.1, "full power", ha="center", va="bottom", fontsize=10)
    ax0.text(0.5, 0.93, "(a)", transform=ax0.transAxes, fontsize=12, ha="center", va="top")

    # ---- (b) MAXIMUM TEMPERATURE
    shade_phases(ax1, pulse)
    ax1.axhline(T_steady, color=INK, lw=1.0, ls=(0, (6, 3)), zorder=1)
    ax1.axhline(plateau, color=INK, lw=1.0, ls=(0, (2, 2)), zorder=1)
    ax1.axhline(T_inlet, color=BLUE, lw=1.0, ls=(0, (8, 3, 2, 3)), zorder=1)
    ax1.plot(t, T, color=RED, lw=2.0, zorder=3, solid_joinstyle="round")

    ax1.text(44, T_steady + 1.8, "start: steady state of run 30102, %.0f K" % T_steady,
             ha="left", va="bottom", fontsize=10)
    ax1.text(t_end - 4, plateau + 2.2, "pulsed-run plateau, %.0f K" % plateau,
             ha="right", va="bottom", fontsize=10)
    ax1.text(t_end - 4, T_inlet + 1.8, "coolant inlet, %.2f K" % T_inlet,
             ha="right", va="bottom", fontsize=10, color=BLUE)

    # COLDEST POINT OF THE DWELL
    ax1.plot(t[i_min], T[i_min], **ps.symbol(1, 8.0))
    ax1.annotate("minimum %.0f K at t = %.0f s" % (T[i_min], t[i_min]),
                 xy=(t[i_min], T[i_min]), xytext=(t[i_min] + 52, T[i_min] + 12),
                 ha="left", va="center", fontsize=10,
                 arrowprops=dict(arrowstyle="-", color=INK, lw=1.0, shrinkA=2, shrinkB=5))

    # TIME CONSTANTS ON THE CURVE
    ax1.text(100, 372, r"cooling, $\tau \approx %.0f$ s" % cool["tau"], ha="left", va="center", fontsize=10)
    ax1.text(318, 372, r"reheating, $\tau \approx %.0f$ s" % heat["tau"], ha="left", va="center", fontsize=10)

    # OFFSET BETWEEN THE START AND THE PLATEAU
    x_arrow = 586.0
    ax1.annotate("", xy=(x_arrow, plateau), xytext=(x_arrow, T_steady),
                 arrowprops=dict(arrowstyle="<->", color=INK, lw=1.2, shrinkA=0, shrinkB=0))
    ax1.text(x_arrow - 6, 0.5 * (plateau + T_steady), "+%.0f K" % (plateau - T_steady),
             ha="right", va="center", fontsize=11)

    ax1.set_xlim(0, t_end)
    ax1.set_ylim(290, 465)
    ax1.set_xticks(np.arange(0, t_end + 1, 60))
    ax1.set_xlabel(ps.label("t", "s"))
    ax1.set_ylabel(ps.label(r"T$_\mathrm{max}$", "K"))
    ax1.text(0.012, 0.975, "(b)", transform=ax1.transAxes, fontsize=12, va="top")

    ps.save(fig, out[0], source="T_max history")
    plt.close(fig)


def figure_time_constants(t, T, cool, heat, out):
    fig, ax = ps.figure(7.0, 5.2)

    e = np.exp(-1.0)
    rows = [(cool, 2, "cooling, heating off at t = %.0f s" % cool["t_switch"]),
            (heat, 1, "reheating, full power from t = %.0f s" % heat["t_switch"])]
    for ph, k, lab in rows:
        m = (t >= ph["t_switch"]) & (t <= ph["t_end"])
        s = t[m] - ph["t_switch"]
        theta = (T[m] - ph["Tinf"]) / ph["A"]
        ax.plot(s, theta, color=ps.COLORS[k], lw=2.0, zorder=3, label=lab)
        sf = np.linspace(ph["lag"], ph["t_end"] - ph["t_switch"], 200)
        ax.plot(sf, np.exp(-sf / ph["tau"]), color=INK, lw=1.2, ls=(0, (6, 3)), zorder=4)
        # THE TIME CONSTANT: WHERE THE FIT HAS FALLEN BY A FACTOR e
        ax.plot([ph["tau"], ph["tau"]], [-0.04, e], color=ps.COLORS[k], lw=1.0, ls=(0, (2, 2)), zorder=2)
        ax.plot(ph["tau"], e, **ps.symbol(k, 8.0))

    ax.plot([], [], color=INK, lw=1.2, ls=(0, (6, 3)), label=r"fit, exp(-s/$\tau$)")
    ax.text(cool["tau"] - 3, 0.03, r"$\tau$ = %.0f s" % cool["tau"], ha="right", va="bottom", fontsize=10)
    ax.text(heat["tau"] + 3, 0.03, r"$\tau$ = %.0f s" % heat["tau"], ha="left", va="bottom", fontsize=10)
    ax.axhline(e, color=INK, lw=0.8, ls=(0, (1, 2)), zorder=1)
    ax.text(312, e + 0.015, "1/e", ha="right", va="bottom", fontsize=10)

    ax.set_xlim(0, 330)
    ax.set_ylim(-0.04, 1.12)
    ax.set_xticks(np.arange(0, 331, 60))
    ax.set_xlabel(ps.label(r"t - t$_\mathrm{s}$", "s"))
    ax.set_ylabel(r"(T$_\mathrm{max}$ - T$_\infty$) / $\Delta$T")
    ax.legend(loc="upper right")

    ps.save(fig, out[1], source="T_max history")
    plt.close(fig)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--pulse", default=os.path.join(here, "..", "cases", "blanket_slice", "pulse_600s.txt"))
    ap.add_argument("--t-steady", type=float, default=None,
                    help="T_max OF THE STARTING STEADY STATE [K] (DEFAULT: FIRST SAMPLE)")
    ap.add_argument("--t-inlet", type=float, default=298.15)
    ap.add_argument("--postproc", default=None, help="POST-PROCESSING ROOT (postproc_layout.py, CASE blanket)")
    ap.add_argument("--out", default="tmax", help="FILE STEM WHEN --postproc IS NOT GIVEN")
    args = ap.parse_args()

    t, T = read_history(args.csv)
    pulse = read_pulse(args.pulse)
    T_steady = args.t_steady if args.t_steady is not None else T[0]

    # PHASE TIMES FROM THE PULSE TABLE: HEATING REACHES 0, THEN REACHES 1 AGAIN
    tp, fp = pulse[:, 0], pulse[:, 1]
    i0 = int(np.where(fp == 0.0)[0][0])
    i1 = int(np.where((fp == 1.0) & (np.arange(len(fp)) > i0))[0][0])
    t_off, t_dwell_end, t_on = tp[i0], tp[i1 - 1], tp[i1]

    cool = fit_phase(t, T, t_off, t_dwell_end, p0=(args.t_inlet, 90.0, 50.0))
    heat = fit_phase(t, T, t_on, t[-1], p0=(T.max(), -100.0, 60.0))

    if args.postproc:
        out = (layout.path("blanket", args.postproc, "D1"), layout.path("blanket", args.postproc, "D1b"))
        summary = os.path.join(args.postproc, "data", "D1_tmax_summary.txt")
    else:
        out = (args.out + "_history", args.out + "_time_constants")
        summary = args.out + "_summary.txt"
    os.makedirs(os.path.dirname(os.path.abspath(summary)), exist_ok=True)
    figure_history(t, T, pulse, cool, heat, T_steady, args.t_inlet, out)
    figure_time_constants(t, T, cool, heat, out)

    i_min = int(np.argmin(T))
    with open(summary, "w") as f:
        f.write("samples                 %d  (t = %.3f to %.3f s)\n" % (len(t), t[0], t[-1]))
        f.write("T_max at t = 0          %.1f K\n" % T[0])
        f.write("T_max, starting steady  %.2f K\n" % T_steady)
        f.write("T_max minimum           %.1f K at t = %.1f s\n" % (T[i_min], t[i_min]))
        f.write("T_max, last 60 s        mean %.2f K, range %.0f-%.0f K\n" % (
            T[t >= t[-1] - 60].mean(), T[t >= t[-1] - 60].min(), T[t >= t[-1] - 60].max()))
        for name, ph in (("cooling", cool), ("reheating", heat)):
            f.write("%-10s fit window %.0f-%.0f s: tau = %.1f s, T_inf = %.2f K, "
                    "rms residual %.2f K, max %.2f K\n" % (
                        name, ph["t_switch"] + ph["lag"], ph["t_end"], ph["tau"],
                        ph["Tinf"], ph["rms"], ph["maxres"]))
    print(open(summary).read())


if __name__ == "__main__":
    main()
