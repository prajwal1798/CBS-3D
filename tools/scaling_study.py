#!/usr/bin/env python3
# ================================
# FILE      : scaling_study.py
# PURPOSE   : STRONG SCALING OF cbs3d_parallel ON ONE MESH: THE SAME CASE AND
#             THE SAME NUMBER OF ITERATIONS ON P = P1, P2, ... RANKS.
#
#   PER RUN     P            = NUMBER OF rank_* FOLDERS IN RUN/partitions
#               t_loop       = "loop time" OF solver.out (ITERATION LOOP ONLY,
#                              MAX OVER RANKS; NO SET-UP, NO FINAL OUTPUT)
#               t_it         = t_loop / ITERATIONS (MEAN COST, INCLUDING LTS
#                              REFRESHES AND THE RESIDUAL LOG)
#               t_it,med     = MEDIAN OF iteration_wall_seconds OVER THE
#                              LOGGED ITERATIONS AFTER --skip (PLAIN STEP COST)
#               CG           = MEAN PRESSURE CG ITERATIONS PER STEP (A
#                              PRECONDITIONER THAT WEAKENS WITH P SHOWS HERE)
#               N/P          = TETRAHEDRA PER RANK (N FROM serial/mesh_summary.json)
#   BASELINE    THE SMALLEST P: SPEEDUP S = t_it(P0) / t_it(P),
#               EFFICIENCY E = S P0 / P  (1 = IDEAL; RELATIVE TO P0, NOT TO ONE CORE)
#   VERDICT     FASTEST P (SMALLEST t_it), AND THE LARGEST P WITH E >= 0.7 AND
#               E >= 0.5: THE PRACTICAL LIMIT OF THIS MESH ON THIS MACHINE
#
# OUTPUT    : <out>.csv, <out>_time.{pdf,png} (t_it AND IDEAL AGAINST P),
#             <out>_efficiency.{pdf,png} (E AGAINST N/P)
#
# USAGE     : python3 tools/scaling_study.py RUN_DIR [RUN_DIR ...] --out PREFIX
#                 [--mesh-summary serial/mesh_summary.json] [--skip 50] [--no-plots]
#             RUNS WITH THE SAME P: THE FASTEST IS KEPT (LEAST DISTURBED)
#
# STATUS    : STANDARD LIBRARY + NUMPY; MATPLOTLIB FOR THE PLOTS.
# ================================

from __future__ import print_function

import argparse
import csv
import glob
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def find_key(obj, key):
    if isinstance(obj, dict):
        if key in obj and isinstance(obj[key], (int, float)):
            return obj[key]
        for v in obj.values():
            r = find_key(v, key)
            if r is not None:
                return r
    return None


def run_info(run, skip):
    ranks = len(glob.glob(os.path.join(run, "partitions", "rank_*")))
    text = open(os.path.join(run, "solver.out"), errors="replace").read()
    m_loop = re.search(r"loop time\s*:\s*([0-9.eE+-]+)", text)
    m_it = re.search(r"iterations\s*:\s*([0-9]+)", text)
    if not (ranks and m_loop and m_it):
        return None
    out = dict(run=run, ranks=ranks, iterations=int(m_it.group(1)), t_loop=float(m_loop.group(1)))
    out["t_it"] = out["t_loop"] / out["iterations"]
    res = glob.glob(os.path.join(run, "output", "*", "*_distributed_residuals.csv"))
    out["t_it_median"], out["cg_mean"] = np.nan, np.nan
    if res:
        with open(res[0]) as handle:
            rows = [r for r in csv.DictReader(handle) if int(r["iteration"]) > skip]
        if rows:
            out["t_it_median"] = float(np.median([float(r["iteration_wall_seconds"]) for r in rows]))
            out["cg_mean"] = float(np.mean([float(r["cg_iterations"]) for r in rows]))
    nodes = re.search(r"job\s*:\s*\S+\s+(\d+) node", open(os.path.join(run, "run_record.txt")).read()) \
        if os.path.exists(os.path.join(run, "run_record.txt")) else None
    out["nodes"] = int(nodes.group(1)) if nodes else 0
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--out", default="scaling")
    ap.add_argument("--mesh-summary", default=None)
    ap.add_argument("--skip", type=int, default=50)
    ap.add_argument("--no-plots", action="store_true")
    a = ap.parse_args()

    best = {}
    for r in a.runs:
        info = run_info(os.path.abspath(r), a.skip)
        if info is None:
            print("SKIP   : %s (UNFINISHED OR NO solver.out)" % r)
            continue
        p = info["ranks"]
        if p not in best or info["t_it"] < best[p]["t_it"]:
            best[p] = info
    if len(best) < 2:
        raise SystemExit("ERROR: NEED AT LEAST TWO FINISHED RUNS WITH DIFFERENT P")
    rows = [best[p] for p in sorted(best)]

    ntet = None
    summ = a.mesh_summary
    if summ is None:
        cand = os.path.join(os.path.dirname(rows[0]["run"]), "serial", "mesh_summary.json")
        summ = cand if os.path.exists(cand) else None
    if summ:
        ntet = find_key(json.load(open(summ)), "tetrahedra")
    p0, t0 = rows[0]["ranks"], rows[0]["t_it"]
    for r in rows:
        r["speedup"] = t0 / r["t_it"]
        r["efficiency"] = r["speedup"] * p0 / r["ranks"]
        r["tets_per_rank"] = ntet / r["ranks"] if ntet else np.nan

    print("MESH   : %s TETRAHEDRA; BASELINE P0 = %d" % (ntet if ntet else "?", p0))
    print("%7s %6s %10s %10s %10s %8s %7s %7s %6s" % ("P", "nodes", "N/P", "t_it[s]", "t_med[s]",
                                                       "speedup", "eff", "CG", "iters"))
    for r in rows:
        print("%7d %6d %10.0f %10.4g %10.4g %8.2f %7.2f %7.1f %6d" % (
            r["ranks"], r["nodes"], r["tets_per_rank"], r["t_it"], r["t_it_median"], r["speedup"],
            r["efficiency"], r["cg_mean"], r["iterations"]))
    fastest = min(rows, key=lambda r: r["t_it"])
    print("FASTEST: P = %d (%.4g s per iteration, %.0f tets per rank)"
          % (fastest["ranks"], fastest["t_it"], fastest["tets_per_rank"]))
    for lim in (0.7, 0.5):
        ok = [r for r in rows if r["efficiency"] >= lim]
        if ok:
            r = ok[-1]
            print("E >= %.1f: UP TO P = %d (%.0f tets per rank, %.4g s per iteration)"
                  % (lim, r["ranks"], r["tets_per_rank"], r["t_it"]))

    keys = ["ranks", "nodes", "tets_per_rank", "iterations", "t_loop", "t_it", "t_it_median",
            "speedup", "efficiency", "cg_mean", "run"]
    with open(a.out + ".csv", "w") as handle:
        w = csv.DictWriter(handle, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow(dict((k, r[k]) for k in keys))
    print("WROTE  : %s.csv" % a.out)
    if a.no_plots:
        return

    import cbs_plotstyle as cps
    plt = cps.setup()
    P = np.array([r["ranks"] for r in rows], float)
    t = np.array([r["t_it"] for r in rows])
    E = np.array([r["efficiency"] for r in rows])

    fig, ax = cps.figure()
    both = dict(cps.marker(0))
    both.update(cps.line(0))
    ax.loglog(P, t, label="CBS3D", **both)
    ax.loglog(P, t0 * p0 / P, label="Ideal", **cps.line(1))
    ax.set_xlabel(cps.label("MPI ranks"))
    ax.set_ylabel(cps.label("Time per iteration", "s"))
    cps.legend(ax)
    cps.save(fig, a.out + "_time")
    plt.close(fig)

    if ntet:
        fig, ax = cps.figure()
        npr = np.array([r["tets_per_rank"] for r in rows])
        both = dict(cps.marker(0))
        both.update(cps.line(0))
        ax.semilogx(npr, E, **both)
        ax.axhline(1.0, **cps.line(1))
        ax.axhline(0.7, **cps.line(2))
        ax.axhline(0.5, **cps.line(3))
        for x, y, p in zip(npr, E, P):
            ax.annotate("%d" % p, (x, y), textcoords="offset points", xytext=(3, 4), fontsize=6)
        ax.invert_xaxis()
        ax.set_xlabel(cps.label("Tetrahedra per rank"))
        ax.set_ylabel(cps.label("Parallel efficiency"))
        cps.save(fig, a.out + "_efficiency")
        plt.close(fig)


if __name__ == "__main__":
    main()
