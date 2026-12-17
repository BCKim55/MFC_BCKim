#!/usr/bin/env python3
"""Compare the IB moments of sphere_shear_case.py runs with the unbounded Stokes / conduction references.

Usage: python3 analyze_sphere.py <run dir> [<run dir> ...]   (each run dir holds case.py's D/ib_forces.dat, D/ib_moments.dat
and an "args" file with the case arguments, e.g. "--cpd 20 --H 4"). Averages over the last --tail fraction of the records.

ib_forces.dat columns: gid, t, F(3), T(3), ...   ib_moments.dat columns: gid, t, Q_cond, Q_total, then for the face-centre
lever arm and for the projected one: S xx yy zz xy xz yz, H x y z, K xx yy zz xy xz yz (all fluid on body)."""
import argparse, math, os, shlex
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("runs", nargs="+")
ap.add_argument("--tail", type=float, default=0.2)
a = ap.parse_args()

gam, rho, D, gdot, nu = 1.4, 1.0, 1.0, 0.005, 0.02
mu, R = rho * nu, 0.5 * D
S_ref = 10.0 / 3.0 * math.pi * mu * R**3 * gdot
T_ref = -4.0 * math.pi * mu * R**3 * gdot


def tail_mean(path):
    d = np.loadtxt(path, ndmin=2)
    n = max(int(len(d) * a.tail), 1)
    return d[-n:].mean(axis=0), len(d)


print(f"{'run':28s} {'S_xy/Stokes':>12s} {'S_xy proj':>10s} {'T_z/Stokes':>11s} {'trS/|S_xy|':>11s} {'Nu':>7s} {'trK/a2Q raw':>12s}")
for r in a.runs:
    args = open(os.path.join(r, "args")).read().split() if os.path.exists(os.path.join(r, "args")) else []
    p = argparse.ArgumentParser(); p.add_argument("--cpd", type=int, default=20); p.add_argument("--H", type=float, default=4.0)
    p.add_argument("--tw", type=float, default=0.0)
    c, _ = p.parse_known_args(args)
    f, nf = tail_mean(os.path.join(r, "D", "ib_forces.dat"))
    m, nm = tail_mean(os.path.join(r, "D", "ib_moments.dat"))
    raw, proj = m[4:19], m[19:34]
    line = f"{os.path.basename(r.rstrip('/')):28s} {raw[3] / S_ref:12.4f} {proj[3] / S_ref:10.4f} {f[7] / T_ref:11.4f}"
    line += f" {(proj[0] + proj[1] + proj[2]) / abs(proj[3]):11.3e}"
    if c.tw > 0:
        T0 = (1.0 / gam) / ((gam - 1.0) * rho)
        k = rho * nu * gam / 0.7
        Q = -m[2]  # heat out of the sphere into the fluid
        Nu = Q / (math.pi * D * k * (c.tw - 1.0) * T0)
        line += f" {Nu:7.4f} {(raw[9] + raw[10] + raw[11]) / (R**2 * m[2]):12.4f}"
    print(line + f"   ({nm} records)")
print(f"\nStokes: S_xy = {S_ref:.4e}, T_z = {T_ref:.4e}; walls raise both by O((D/H)^3), so extrapolate in H.")
