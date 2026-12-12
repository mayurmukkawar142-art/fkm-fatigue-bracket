"""
parameter_study.py
==================
STEP 2 + 3 of the automated fatigue assessment:
for every combination of plate thickness t and fillet radius r
    1. build + solve the bracket in MAPDL (bracket_model.py)          -> sigma per kN, G
    2. scale to the design load and run the FKM assessment (fkm_fatigue.py) -> a_BK
then plot a_BK over r and find the minimum fillet radius with a_BK <= 1.

STEP 2 check: for t = 10, r = 4 and F_a = 2 kN the FKM result must be a_BK ~ 0.28
(the value from run_bracket.py with the Workbench stress).
"""

import os
import sys
import time
import numpy as np
import matplotlib.pyplot as plt
from ansys.mapdl.core import launch_mapdl

from bracket_model import build_and_solve

# make the FKM tool in ../fkm importable
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "fkm"))
from fkm_fatigue import Material, Component, fkm_fatigue      # noqa: E402

# =============================================================================
# SETTINGS
# =============================================================================
THICKNESSES = [6.0, 8.0, 10.0]                          # plate thickness t [mm]
RADII = [2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0]      # fillet radius r [mm]
QUICK = False            # True -> only t = 10 mm (fast first test of the loop)
F_A = 7.0                # load amplitude [kN] for the study
F_M = 0.5 * F_A          # mean load [kN] (constant ratio -> FKM overload case F2)

SIZE_GLOBAL = 3.0        # element size away from the fillet [mm]
FILLET_ELEMS = 8.0       # fillet element size = r / FILLET_ELEMS  (r = 4 -> 0.5 mm)

S355JR = Material("S355JR (1.0045)", Rm_N=470.0, Rp_N=355.0, A_N=0.22, f_W_sigma=0.45)
BRACKET = Component(Rz=25.0, b_wall=None)    # machined fillet, K~f = 1 (conservative)
J_S, J_F = 1.0, 1.5                          # safe load assumption, high consequence / no inspection


def assess(sigma_1kN, G, F_a, F_m):
    """FKM assessment for one FEM result (linear scaling of the 1 kN stress)."""
    r = fkm_fatigue(sigma_1kN * F_a, sigma_1kN * F_m, G, S355JR, BRACKET,
                    support="material", j_S=J_S, j_F=J_F, verbose=False)
    return r["a_BK"]


def min_radius(radii, a_values):
    """Smallest radius where a_BK drops below 1 (linear interpolation)."""
    for i in range(1, len(radii)):
        if a_values[i - 1] > 1.0 >= a_values[i]:
            r0, r1, a0, a1 = radii[i - 1], radii[i], a_values[i - 1], a_values[i]
            return r0 + (a0 - 1.0) * (r1 - r0) / (a0 - a1)
    if a_values[0] <= 1.0:
        return f"<= {radii[0]}"            # passes everywhere
    return f"> {radii[-1]}"                # fails everywhere


if __name__ == "__main__":
    work_dir = os.path.join(HERE, "mapdl_work")
    res_dir = os.path.join(HERE, "..", "results")
    os.makedirs(work_dir, exist_ok=True)
    os.makedirs(res_dir, exist_ok=True)
    thicknesses = [10.0] if QUICK else THICKNESSES

    print("Starting MAPDL ...")
    mapdl = launch_mapdl(run_location=work_dir, override=True)
    rows = []
    try:
        for t in thicknesses:
            for r in RADII:
                t0 = time.time()
                try:
                    fem = build_and_solve(mapdl, t=t, r=r, force=1000.0,
                                          size_global=SIZE_GLOBAL,
                                          size_fillet=r / FILLET_ELEMS)
                except Exception as err:          # one failed case must not stop the loop
                    print(f"t = {t:4.1f}  r = {r:4.1f}  FAILED: {str(err).splitlines()[0][:80]}")
                    continue
                a_design = assess(fem["sigma_max"], fem["G"], F_A, F_M)
                a_check = assess(fem["sigma_max"], fem["G"], 2.0, 1.0)
                rows.append([t, r, fem["sigma_max"], fem["G"], fem["angle"],
                             fem["n_nodes"], a_check, a_design])
                print(f"t = {t:4.1f}  r = {r:4.1f}  sigma = {fem['sigma_max']:6.2f} MPa/kN  "
                      f"G = {fem['G']:.3f}  a_BK({F_A:.0f} kN) = {a_design:.3f}  "
                      f"nodes = {fem['n_nodes']}  ({time.time() - t0:.0f} s)")
    finally:
        mapdl.exit()

    data = np.array(rows)
    header = "t_mm,r_mm,sigma_per_kN_MPa,G_1_per_mm,hotspot_angle_deg,nodes,a_BK_2kN,a_BK_design"
    np.savetxt(os.path.join(res_dir, "parameter_study.csv"), data, delimiter=",",
               header=header, comments="", fmt="%.4f")

    # ------------------------------------------------------------- STEP 2 check
    ref = data[(data[:, 0] == 10.0) & (data[:, 1] == 4.0)]
    if len(ref):
        print(f"\nSTEP 2 check (t = 10, r = 4, F_a = 2 kN): a_BK = {ref[0, 6]:.3f}   "
              f"(run_bracket.py with Workbench stress: 0.277)")

    # ------------------------------------------------------- results per thickness
    print(f"\nMinimum fillet radius for a_BK <= 1 at F_a = {F_A} kN, F_m = {F_M} kN:")
    plt.figure(figsize=(7, 4.5))
    for t in thicknesses:
        sub = data[data[:, 0] == t]
        if not len(sub):
            continue
        r_min = min_radius(sub[:, 1], sub[:, 7])
        txt = f"{r_min:.1f} mm" if isinstance(r_min, float) else f"{r_min} mm"
        print(f"  t = {t:4.1f} mm  ->  r_min = {txt}")
        plt.plot(sub[:, 1], sub[:, 7], "o-", label=f"t = {t:.0f} mm")
    plt.axhline(1.0, color="k", ls="--", lw=1)
    plt.text(RADII[-1], 1.02, "a_BK = 1 (limit)", ha="right", va="bottom")
    plt.xlabel("Fillet radius r [mm]")
    plt.ylabel("Degree of utilisation a_BK [-]")
    plt.title(f"FKM fatigue utilisation vs. fillet radius (F_a = {F_A} kN, F_m = {F_M} kN)")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(res_dir, "utilisation_vs_radius.png"), dpi=150)
    plt.show()
