#!/usr/bin/env python3
"""Fixed no-slip sphere (D = 1) at the center of a plane Couette flow: periodic in x and z (period H), no-slip walls at
y = +-H/2 moving at +-U, u = gdot y. Stokes reference (unbounded), fluid on body: stresslet S_xy = (20/3) pi mu a^3 E_xy
= (10/3) pi mu a^3 gdot, torque T_z = -4 pi mu a^3 gdot (the fluid rotates at -gdot/2, the sphere is held fixed).
With --tw the sphere is isothermal at tw*T0 and the walls at T0 (Pr 0.7): conduction at low Peclet, Nu -> 2 as H grows.
Starts from the exact Couette profile."""
import argparse, json, math

ap = argparse.ArgumentParser()
ap.add_argument("--mfc", type=json.loads, default="{}")
ap.add_argument("--cpd", type=int, default=20, help="cells per diameter")
ap.add_argument("--H", type=float, default=4.0, help="wall gap / D (also the periodic length in x and z)")
ap.add_argument("--tnu", type=float, default=0.15, help="run length in H^2/nu")
ap.add_argument("--gdot", type=float, default=0.005)
ap.add_argument("--nu", type=float, default=0.02)
ap.add_argument("--c0", type=float, default=1.0e-9, help="centroid offset (keeps it off a rank boundary)")
ap.add_argument("--steps", type=int, default=0, help="> 0: fixed step count (short tests)")
ap.add_argument("--tw", type=float, default=0.0, help="> 0: isothermal sphere at tw*T0, isothermal walls at T0, Pr 0.7")
a = ap.parse_args()

gam, rho, D = 1.4, 1.0, 1.0
p0 = rho / gam  # c = 1
dx = D / a.cpd
N = round(a.H * a.cpd)
L = N * dx
U = 0.5 * a.gdot * L
dt = min(0.3 * dx / (1.0 + U), 0.12 * dx**2 / a.nu)  # 0.2 is unstable in 3D (checkerboard at D/dx = 40)
steps = math.ceil(a.tnu * L**2 / a.nu / dt)
stride = max(steps // 400, 1)
steps = stride * math.ceil(steps / stride)
case = {
    "run_time_info": "T", "x_domain%beg": -L / 2, "x_domain%end": L / 2, "y_domain%beg": -L / 2, "y_domain%end": L / 2,
    "z_domain%beg": -L / 2, "z_domain%end": L / 2,
    "m": N - 1, "n": N - 1, "p": N - 1, "dt": dt, "t_step_start": 0, "t_step_stop": steps, "t_step_save": steps,
    "num_patches": 1, "num_fluids": 1, "model_eqns": 2, "mpp_lim": "F", "mixture_err": "T", "time_stepper": 3,
    "weno_order": 5, "weno_eps": 1.0e-10, "weno_Re_flux": "T", "weno_avg": "T", "avg_state": 2, "mapped_weno": "T",
    "null_weights": "F", "mp_weno": "F", "riemann_solver": 2, "wave_speeds": 1, "viscous": "T", "fd_order": 4,
    "bc_x%beg": -1, "bc_x%end": -1, "bc_z%beg": -1, "bc_z%end": -1,
    "bc_y%beg": -16, "bc_y%end": -16, "bc_y%vb1": -U, "bc_y%ve1": U,
    "patch_icpp(1)%geometry": 9, "patch_icpp(1)%x_centroid": 0.0, "patch_icpp(1)%y_centroid": 0.0,
    "patch_icpp(1)%z_centroid": 0.0, "patch_icpp(1)%length_x": L, "patch_icpp(1)%length_y": L, "patch_icpp(1)%length_z": L,
    "patch_icpp(1)%vel(1)": f"{a.gdot}*y", "patch_icpp(1)%vel(2)": 0.0, "patch_icpp(1)%vel(3)": 0.0,
    "patch_icpp(1)%pres": p0, "patch_icpp(1)%alpha_rho(1)": rho, "patch_icpp(1)%alpha(1)": 1.0,
    "fluid_pp(1)%gamma": 1.0 / (gam - 1.0), "fluid_pp(1)%eos": "ideal_gas", "fluid_pp(1)%Re(1)": 1.0 / (rho * a.nu),
    "ib": "T", "num_ibs": 1, "ib_force_wrt": "T", "ib_force_stride": stride,
    "patch_ib(1)%geometry": 8, "patch_ib(1)%x_centroid": a.c0, "patch_ib(1)%y_centroid": a.c0, "patch_ib(1)%z_centroid": a.c0,
    "patch_ib(1)%radius": 0.5 * D, "patch_ib(1)%slip": "F",
    "format": 1, "precision": 2, "prim_vars_wrt": "T", "parallel_io": "T",
}
if a.tw > 0:
    cv = 1.0
    T0 = p0 / ((gam - 1.0) * cv * rho)
    case.update({"fluid_pp(1)%cv": cv, "fluid_pp(1)%k_therm": rho * a.nu * gam * cv / 0.7,
                 "patch_ib(1)%thermal_bc": 1, "patch_ib(1)%Twall": a.tw * T0,
                 "bc_y%isothermal_in": "T", "bc_y%isothermal_out": "T", "bc_y%Twall_in": T0, "bc_y%Twall_out": T0})
    case["dt"] = dt = min(dt, 0.15 * dx**2 * 0.7 / (a.nu * gam))
    steps = math.ceil(a.tnu * L**2 / a.nu / dt); stride = max(steps // 400, 1); steps = stride * math.ceil(steps / stride)
    case.update({"t_step_stop": steps, "t_step_save": steps, "ib_force_stride": stride})
if a.steps > 0:
    case.update({"t_step_stop": a.steps, "t_step_save": a.steps, "ib_force_stride": 1})
print(json.dumps(case))
