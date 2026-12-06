#!/usr/bin/env python3
"""Quantitative Ghia et al. (1982) Re=100 validation for the 2D-equivalent CBS3D cavity.

Input is the output of tools/plot_ldc_centerlines.py:
    four comma-separated columns: y, u(x=0.5), x, v(y=0.5).

Only the spanwise-symmetry slab is eligible for comparison to Ghia's 2D data.
This script never generates synthetic CFD measurements.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools"))
from plot_ldc_centerlines import GHIA  # source tabulation, not duplicated


def comparison(coordinates, predicted, reference, label):
    coordinates = np.asarray(coordinates, dtype=float)
    predicted = np.asarray(predicted, dtype=float)
    reference = np.asarray(reference, dtype=float)
    if coordinates.ndim != 1 or predicted.shape != coordinates.shape:
        raise ValueError(f"{label}: sampled coordinate/value shape mismatch")
    if not np.all(np.isfinite(coordinates)) or not np.all(np.isfinite(predicted)):
        raise ValueError(f"{label}: nonfinite or missing line samples")
    if len(coordinates) < 2 or not np.all(np.diff(coordinates) > 0):
        raise ValueError(f"{label}: sampled coordinates must be strictly increasing")
    if reference.ndim != 2 or reference.shape[1] != 2:
        raise ValueError(f"{label}: invalid reference table")
    if not np.all(np.isfinite(reference)):
        raise ValueError(f"{label}: nonfinite reference")
    if len(np.unique(reference[:, 0])) != len(reference):
        raise ValueError(f"{label}: duplicate reference positions")

    # Sampler deliberately offsets endpoints by ~1e-9 of the cavity length.
    # Accept that tiny offset, but never silently extrapolate missing interior data.
    dx = float(coordinates[-1] - coordinates[0])
    tol = 1e-7 * max(1.0, dx)
    if reference[:, 0].min() < coordinates[0] - tol or reference[:, 0].max() > coordinates[-1] + tol:
        raise ValueError(f"{label}: reference coordinates exceed sampled domain")
    positions = np.clip(reference[:, 0], coordinates[0], coordinates[-1])
    recovered = np.interp(positions, coordinates, predicted)
    error = recovered - reference[:, 1]
    rmse = math.sqrt(float(np.mean(error * error)))
    ref_norm = float(np.linalg.norm(reference[:, 1]))
    rel_l2 = float(np.linalg.norm(error) / ref_norm) if ref_norm > 0 else None
    idx = int(np.argmax(np.abs(error)))
    return {
        "reference_points": int(len(reference)),
        "rmse": rmse,
        "relative_l2": rel_l2,
        "max_absolute_error": float(abs(error[idx])),
        "max_error_coordinate": float(reference[idx, 0]),
        "reference_min": float(reference[:, 1].min()),
        "reference_max": float(reference[:, 1].max()),
        "solution_at_reference_min": float(recovered.min()),
        "solution_at_reference_max": float(recovered.max()),
    }


def validate(csv_path: Path, re: int = 100):
    if re != 100:
        raise ValueError("This validation package is scoped to Re=100")
    a = np.loadtxt(csv_path, delimiter=",", comments="#", ndmin=2)
    if a.shape[1] != 4 or a.shape[0] < 2:
        raise ValueError("Expected sampled CSV columns: y,u,x,v")
    ref = GHIA[re]
    return {
        "status": "COMPARISON_ONLY_NOT_ACCEPTED",
        "benchmark": "2D-equivalent slab lid-driven cavity",
        "reference": "Ghia, Ghia & Shin, J. Comput. Phys. 48 (1982), 387-411, Tables I-II",
        "reference_reynolds_number": re,
        "sampled_profiles": str(csv_path),
        "sampled_profiles_sha256": hashlib.sha256(csv_path.read_bytes()).hexdigest(),
        "u_vertical_centerline": comparison(a[:, 0], a[:, 1], ref["u"], "u"),
        "v_horizontal_centerline": comparison(a[:, 2], a[:, 3], ref["v"], "v"),
        "notes": (
            "Numerical reference comparison only. Requires independent solver convergence, "
            "mesh/time-step refinement, input verification, and MPI parity before PASS."
        ),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("profiles_csv", type=Path)
    p.add_argument("--re", type=int, default=100)
    p.add_argument("--out", type=Path, default=Path("metrics.json"))
    args = p.parse_args()
    metrics = validate(args.profiles_csv, args.re)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "status": metrics["status"],
        "u_rmse": metrics["u_vertical_centerline"]["rmse"],
        "v_rmse": metrics["v_horizontal_centerline"]["rmse"],
        "u_rel_l2": metrics["u_vertical_centerline"]["relative_l2"],
        "v_rel_l2": metrics["v_horizontal_centerline"]["relative_l2"],
    }, indent=2))


if __name__ == "__main__":
    main()
