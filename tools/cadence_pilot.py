#!/usr/bin/env python3
# ================================
# FILE      : cadence_pilot.py
# PURPOSE   : TIME-STEP AND SAVING-INTERVAL PILOT FOR THE FROZEN-FLOW PULSE
#             (blanket.sh pulse-pilot): THE SAME PULSE AT SEVERAL dt, PROBES
#             AT EVERY ACCEPTED STEP.
#
#   1. INTEGRATION   THE FINEST RUN IS THE REFERENCE. FOR EVERY OTHER dt, AT
#                    ITS OWN STEP TIMES: e = max |T_dt - T_ref| PER PROBE,
#                    RELATIVE TO THAT PROBE'S RANGE OVER THE PULSE; OBSERVED
#                    ORDER p = log2(e(2 dt) / e(dt)).
#   2. TIME SCALES   FORCING: SHORTEST RAMP OF THE POWER FACTOR; RESPONSE:
#                    PER PROBE THE 10-90 % RISE TIME AFTER THE LAST RAMP UP
#                    (THE FASTEST PROBE SETS tau_resp).
#   3. SAVING        ON THE RUN WITH THE PRODUCTION dt (--production-dt,
#                    DEFAULT THE COARSEST WHOSE INTEGRATION ERROR <= --gate):
#                    KEEP EVERY m-TH STEP (m = 1, 2, 4, ...), REBUILD THE OTHERS
#                    BY LINEAR INTERPOLATION, e_m = max ERROR / RANGE OVER ALL
#                    PROBES. CANDIDATE = LARGEST m dt WITH e_m <= --gate AND
#                    m dt <= min(tau_ramp, tau_resp) / 10.
#   ONLY ACTUAL CFD STATES ARE EVER KEPT; THE INTERPOLATION IS A TEST ONLY.
#
# OUTPUT    : <out>/pilot_report.md, pilot_dt.csv, pilot_cadence.csv,
#             pilot_probe.{tex,pdf,png} (THE FASTEST PROBE AT EVERY dt)
#
# USAGE     : python3 tools/cadence_pilot.py RUN_A RUN_B [RUN_C ...] --case blanket
#                 --out DIR [--gate 0.01] [--production-dt 0.1]
#                 [--bytes-per-step B] [--duration 600]
# ================================
import argparse
import csv
import os
import re
import sys

import numpy as np


def run_dt(run):
    text = open(os.path.join(run, "solver.out"), errors="replace").read()
    m = re.search(r"steps\s*:\s*\d+\s*\(dt\s*([0-9.eE+-]+)\s*s", text)
    if not m:
        raise SystemExit(f"ERROR: {run}/solver.out HAS NO 'steps : N (dt X s' LINE (UNFINISHED RUN?)")
    return float(m.group(1))


def read_probes(run, case):
    path = os.path.join(run, "output", case, f"{case}_probes.csv")
    with open(path) as handle:
        rows = list(csv.reader(handle))
    head = rows[0]
    data = np.array([[float(x) for x in r] for r in rows[1:] if r], dtype=float)
    t = data[:, head.index("time")]
    f = data[:, head.index("heat_scale")]
    cols = {h[:-2]: data[:, i] for i, h in enumerate(head) if h.endswith("_T")}
    order = np.argsort(t, kind="stable")
    keep = np.concatenate(([True], np.diff(t[order]) > 0))
    idx = order[keep]
    return t[idx], f[idx], {k: v[idx] for k, v in cols.items()}


def rise_time(t, y, t0):
    """10-90 % RISE TIME OF y AFTER t0 (NaN IF NO CLEAR RISE)."""
    sel = t >= t0
    if sel.sum() < 3:
        return np.nan
    tt, yy = t[sel], y[sel]
    lo, hi = yy[0], yy[-1]
    if not abs(hi - lo) > 1e-9:
        return np.nan
    frac = (yy - lo) / (hi - lo)
    try:
        t10 = tt[np.argmax(frac >= 0.1)]
        t90 = tt[np.argmax(frac >= 0.9)]
    except ValueError:
        return np.nan
    return t90 - t10 if t90 > t10 else np.nan


def ramps(t, f):
    """(START, DURATION, SIGN) OF EVERY LINEAR RAMP OF THE POWER FACTOR."""
    df = np.diff(f)
    moving = np.abs(df) > 1e-12
    out = []
    i = 0
    while i < len(df):
        if moving[i]:
            j = i
            while j + 1 < len(df) and moving[j + 1] and np.sign(df[j + 1]) == np.sign(df[i]):
                j += 1
            out.append((t[i], t[j + 1] - t[i], np.sign(df[i])))
            i = j + 1
        else:
            i += 1
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("runs", nargs="+")
    p.add_argument("--case", default="blanket")
    p.add_argument("--out", default="pilot")
    p.add_argument("--gate", type=float, default=0.01, help="max error / probe range")
    p.add_argument("--production-dt", type=float, default=None)
    p.add_argument("--bytes-per-step", type=float, default=None, help="measured fields.h5 growth per step")
    p.add_argument("--duration", type=float, default=None)
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)

    runs = sorted(((run_dt(r), r) for r in a.runs), key=lambda x: x[0])
    data = {dt: read_probes(r, a.case) for dt, r in runs}
    dts = [dt for dt, _ in runs]
    ref_dt = dts[0]
    t_ref, f_ref, p_ref = data[ref_dt]
    names = sorted(p_ref)
    ranges = {k: max(np.ptp(p_ref[k]), 1e-12) for k in names}
    duration = a.duration or float(t_ref[-1])

    # 1. INTEGRATION ERROR AGAINST THE FINEST RUN
    dt_rows = []
    for dt in dts[1:]:
        t, _, pr = data[dt]
        worst, worst_probe = 0.0, ""
        for k in names:
            ref = np.interp(t, t_ref, p_ref[k])
            e = np.max(np.abs(pr[k] - ref)) / ranges[k]
            if e > worst:
                worst, worst_probe = e, k
        dt_rows.append(dict(dt=dt, max_rel_error=worst, probe=worst_probe))
    for i, r in enumerate(dt_rows):
        r["observed_order"] = (np.log2(dt_rows[i + 1]["max_rel_error"] / r["max_rel_error"])
                               if i + 1 < len(dt_rows) and r["max_rel_error"] > 0 else np.nan)

    # 2. TIME SCALES
    rs = ramps(t_ref, f_ref)
    tau_ramp = min((d for _, d, _ in rs), default=np.nan)
    up = [s for s, _, sg in rs if sg > 0]
    t_up = up[-1] if up else (rs[-1][0] if rs else 0.0)
    rises = {k: rise_time(t_ref, p_ref[k], t_up) for k in names}
    finite = {k: v for k, v in rises.items() if np.isfinite(v)}
    fast_probe = min(finite, key=finite.get) if finite else names[0]
    tau_resp = finite.get(fast_probe, np.nan)

    # 3. SAVING INTERVAL ON THE PRODUCTION dt
    if a.production_dt is not None:
        prod_dt = min(dts, key=lambda d: abs(d - a.production_dt))
    else:
        ok = [r["dt"] for r in dt_rows if r["max_rel_error"] <= a.gate]
        prod_dt = max(ok) if ok else ref_dt
    t, _, pr = data[prod_dt]
    cad_rows = []
    m = 1
    while m * prod_dt <= duration / 4:
        idx = np.arange(0, len(t), m)
        if idx[-1] != len(t) - 1:
            idx = np.append(idx, len(t) - 1)
        worst, worst_probe = 0.0, ""
        for k in names:
            rec = np.interp(t, t[idx], pr[k][idx])
            e = np.max(np.abs(rec - pr[k])) / ranges[k]
            if e > worst:
                worst, worst_probe = e, k
        limit = np.nanmin([tau_ramp, tau_resp]) / 10.0
        cad_rows.append(dict(m=m, interval=m * prod_dt, max_rel_error=worst, probe=worst_probe,
                             passes=bool(worst <= a.gate and m * prod_dt <= limit + 1e-12)))
        m *= 2
    passing = [r for r in cad_rows if r["passes"]]
    best = passing[-1] if passing else cad_rows[0]

    with open(os.path.join(a.out, "pilot_dt.csv"), "w") as h:
        w = csv.DictWriter(h, fieldnames=["dt", "max_rel_error", "observed_order", "probe"])
        w.writeheader()
        w.writerows(dt_rows)
    with open(os.path.join(a.out, "pilot_cadence.csv"), "w") as h:
        w = csv.DictWriter(h, fieldnames=["m", "interval", "max_rel_error", "probe", "passes"])
        w.writeheader()
        w.writerows(cad_rows)

    frames = int(np.floor(duration / best["interval"])) + 1
    lines = ["# Saving-interval pilot", "",
             f"Runs: {', '.join(f'dt {dt:g} s' for dt in dts)}; reference dt {ref_dt:g} s; "
             f"{len(names)} probes; gate {a.gate:.1%} of each probe's range.", "",
             "## 1. Time integration (against the finest dt)", "",
             "| dt [s] | max error / range | observed order | worst probe |", "|---|---|---|---|"]
    lines += [f"| {r['dt']:g} | {r['max_rel_error']:.2e} | {r['observed_order']:.2f} | {r['probe']} |"
              for r in dt_rows]
    lines += ["", "## 2. Time scales", "",
              f"- Shortest power ramp: {tau_ramp:g} s ({len(rs)} ramps).",
              f"- Fastest 10-90 % response after the last ramp up: {tau_resp:.3g} s at {fast_probe}.",
              f"- Upper bound from scales: min/10 = {np.nanmin([tau_ramp, tau_resp]) / 10:.3g} s.", "",
              f"## 3. Saving interval (production dt {prod_dt:g} s)", "",
              "| keep every | interval [s] | max error / range | worst probe | passes |", "|---|---|---|---|---|"]
    lines += [f"| {r['m']} | {r['interval']:g} | {r['max_rel_error']:.2e} | {r['probe']} | "
              f"{'yes' if r['passes'] else 'no'} |" for r in cad_rows]
    lines += ["", f"**Candidate saving interval: {best['interval']:g} s** (every {best['m']} step(s) at "
              f"dt {prod_dt:g} s), {frames} frames over {duration:g} s."]
    if a.bytes_per_step:
        lines.append(f"Estimated archive: {frames * a.bytes_per_step / 2**30:.1f} GiB "
                     f"({a.bytes_per_step / 2**20:.2f} MiB per frame, measured).")
    if not passing:
        lines.append("NO CANDIDATE PASSED: save every step and refine dt.")
    with open(os.path.join(a.out, "pilot_report.md"), "w") as h:
        h.write("\n".join(lines) + "\n")
    print("\n".join(lines))

    try:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import cbs_pgfplots as pgf
        series = []
        for i, dt in enumerate(dts):
            t, _, pr = data[dt]
            every = max(1, len(t) // 40)
            series.append(dict(kind="cbs", k=i % 4, x=t, y=pr[fast_probe], label=f"dt = {dt:g} s", every=every))
        pgf.render(dict(xlabel="Time (s)", ylabel=f"Temperature at {fast_probe} (K)".replace("_", r"\_"),
                        series=series), os.path.join(a.out, "pilot_probe"))
    except Exception as exc:  # FIGURE IS OPTIONAL; THE REPORT IS THE RESULT
        print(f"NOTE: no figure ({exc})")


if __name__ == "__main__":
    main()
