"""
bracket_model.py
================
Parametric L-bracket in MAPDL, driven from Python (PyMAPDL).

STEP 1 of the parameter study: rebuild the Workbench model in code for
t = 10 mm, r = 4 mm, and check that it reproduces the Workbench results:
    max. principal stress at fillet (F = 1 kN):  18.36 MPa
    relative stress gradient G:                  ~0.54 1/mm

Coordinate system used in this script (differs from Workbench, that is fine):
    x = along the horizontal leg  (0 ... 50 mm)
    y = vertical, up              (0 ... 50 mm), bottom face at y = 0
    z = across the width          (0 ... 100 mm)

Units: mm, N, MPa.
"""

import os
import math
import numpy as np
import matplotlib.pyplot as plt
from ansys.mapdl.core import launch_mapdl


# =============================================================================
# GEOMETRY / MODEL DATA (everything that does not change in the study)
# =============================================================================
LEG = 50.0          # outer leg length [mm]
WIDTH = 100.0       # width [mm]
D_HOLE = 10.0       # hole diameter [mm]
HOLE_EDGE = 20.0    # hole centre distance from free edge [mm]
HOLE_Z = (20.0, 50.0, 80.0)   # hole positions across the width [mm]
E_MOD = 210_000.0   # Young's modulus [MPa]
NU = 0.3            # Poisson's ratio


def build_and_solve(mapdl, t=10.0, r=4.0, force=1000.0,
                    size_global=2.5, size_fillet=None, path_length=2.0, path_div=20):
    """Build the bracket, mesh, apply BCs, solve, and extract fillet results.

    t           plate thickness [mm]
    r           inner fillet radius [mm]
    force       total force on the vertical-leg holes [N] (pulls the L open, -x)
    size_global element size away from the fillet [mm]
    size_fillet element size on the fillet face [mm] (default: min(0.5, r/8))
    Returns a dict with sigma_max, hot-spot location, G, node count, path data.
    """
    if size_fillet is None:
        size_fillet = min(0.5, r / 8.0)
    if t + r > LEG - HOLE_EDGE - D_HOLE / 2:
        raise ValueError("Fillet would run into the holes - choose smaller t + r.")

    mapdl.clear()
    mapdl.prep7()

    # ---------------------------------------------------------------- material
    mapdl.et(1, "SOLID187")                 # 10-node quadratic tetrahedron
    mapdl.mp("EX", 1, E_MOD)
    mapdl.mp("PRXY", 1, NU)

    # ------------------------------------------- 2D L-profile with inner fillet
    # Keypoints go counter-clockwise -> area normal points to +z
    mapdl.k(1, 0.0, 0.0)            # outer (sharp) corner
    mapdl.k(2, LEG, 0.0)            # end of horizontal leg, bottom
    mapdl.k(3, LEG, t)              # end of horizontal leg, top
    mapdl.k(4, t + r, t)            # fillet start on horizontal leg
    mapdl.k(5, t, t + r)            # fillet end on vertical leg
    mapdl.k(6, t, LEG)              # top of vertical leg, inner
    mapdl.k(7, 0.0, LEG)            # top of vertical leg, outer
    mapdl.k(8, t + r, t + r)        # fillet centre (only used to define the arc)

    mapdl.l(1, 2)
    mapdl.l(2, 3)
    mapdl.l(3, 4)
    mapdl.larc(4, 5, 8, r)          # fillet arc, centre of curvature on the side of KP 8
    mapdl.l(5, 6)
    mapdl.l(6, 7)
    mapdl.l(7, 1)
    mapdl.al("ALL")                 # area from all lines

    # ------------------------------------------------- extrude across the width
    mapdl.vext(1, "", "", 0, 0, WIDTH)

    # -------------------------------------------------------------- bolt holes
    # Cylinders are created in the working plane (WP) along its z-axis,
    # so the WP is rotated so that its z-axis points along the hole axis.
    depth = t + 2.0
    # horizontal leg: hole axis = global y; WP x = global z, WP y = global x
    mapdl.wplane(-1, 0, -1, 0,   0, -1, 1,   1, -1, 0)
    for z in HOLE_Z:
        mapdl.cyl4(z, LEG - HOLE_EDGE, D_HOLE / 2, "", "", "", depth)
    # vertical leg: hole axis = global x; WP x = global y, WP y = global z
    mapdl.wplane(-1, -1, 0, 0,   -1, 1, 0,   -1, 0, 1)
    for z in HOLE_Z:
        mapdl.cyl4(LEG - HOLE_EDGE, z, D_HOLE / 2, "", "", "", depth)
    mapdl.wpcsys(-1, 0)             # reset working plane to global

    mapdl.vsel("S", "VOLU", "", 2, 7)
    mapdl.cm("HOLES", "VOLU")
    mapdl.allsel()
    mapdl.vsbv(1, "HOLES")          # bracket minus the 6 cylinders

    # ---------------------------------------------------------------- meshing
    tol = 0.01
    select_fillet_areas(mapdl, t, r, tol)
    n_fillet_areas = int(mapdl.get_value("AREA", 0, "COUNT"))
    mapdl.aesize("ALL", size_fillet)   # fine elements on the fillet only
    mapdl.allsel()
    mapdl.esize(size_global)
    mapdl.mshape(1, "3D")
    mapdl.mshkey(0)                    # free (tetrahedral) mesh
    mapdl.vmesh("ALL")
    n_nodes = int(mapdl.get_value("NODE", 0, "COUNT"))

    # ------------------------------------------------- boundary conditions
    # fixed bottom face (bracket bolted onto a rigid frame)
    mapdl.nsel("S", "LOC", "Y", 0.0)
    mapdl.d("ALL", "ALL", 0)
    # force on the 3 hole surfaces of the vertical leg, direction -x (opens the L)
    mapdl.asel("S", "LOC", "X", tol, t - tol)
    mapdl.asel("R", "LOC", "Y", LEG - HOLE_EDGE - D_HOLE, LEG - HOLE_EDGE + D_HOLE)
    mapdl.nsla("S", 1)
    n_load = int(mapdl.get_value("NODE", 0, "COUNT"))
    mapdl.f("ALL", "FX", -force / n_load)   # equal nodal forces, resultant = force
    mapdl.allsel()

    # ------------------------------------------------------------------ solve
    mapdl.slashsolu()
    mapdl.antype("STATIC")
    mapdl.solve()
    mapdl.finish()

    # ------------------------------------------------------------ results
    mapdl.post1()
    mapdl.set("LAST")

    # max. principal stress on the fillet face
    select_fillet_areas(mapdl, t, r, tol)
    mapdl.nsla("S", 1)
    mapdl.nsort("S", "1")
    sigma_max = mapdl.get_value("SORT", 0, "MAX")
    n_max = int(mapdl.get_value("SORT", 0, "IMAX"))
    x0 = mapdl.get_value("NODE", n_max, "LOC", "X")
    y0 = mapdl.get_value("NODE", n_max, "LOC", "Y")
    z0 = mapdl.get_value("NODE", n_max, "LOC", "Z")
    mapdl.allsel()

    # direction into the material: from the fillet centre through the hot spot
    cx = cy = t + r
    ux, uy = x0 - cx, y0 - cy
    length = math.hypot(ux, uy)
    ux, uy = ux / length, uy / length
    angle = math.degrees(math.atan2(-uy, -ux))   # 0° = vertical leg side, 90° = horizontal leg side

    # stress path from the hot spot into the material
    mapdl.path("GRAD", 2, 30, path_div)
    mapdl.ppath(1, "", x0, y0, z0)
    mapdl.ppath(2, "", x0 + path_length * ux, y0 + path_length * uy, z0)
    mapdl.pdef("S1", "S", "1")
    s_path, sig_path = get_path_data(mapdl)

    G_2pt, G_fit = stress_gradient(s_path, sig_path)
    mapdl.finish()

    return dict(t=t, r=r, force=force, sigma_max=sigma_max,
                hot_spot=(x0, y0, z0), angle=angle,
                G_2pt=G_2pt, G=G_fit, n_nodes=n_nodes,
                n_fillet_areas=n_fillet_areas, n_load_nodes=n_load,
                s_path=s_path, sig_path=sig_path)


def select_fillet_areas(mapdl, t, r, tol=0.01):
    """Select the fillet surface: area centroid inside the fillet box,
    away from the two end faces (z = 0 and z = WIDTH)."""
    mapdl.asel("S", "LOC", "X", t - tol, t + r + tol)
    mapdl.asel("R", "LOC", "Y", t - tol, t + r + tol)
    mapdl.asel("R", "LOC", "Z", 1.0, WIDTH - 1.0)


def get_path_data(mapdl):
    """Read distance s and S1 along the current path into Python.
    Method 1: PAGET into an array parameter (name must not be an ANSYS label
              like PRES, TEMP, UX ... -> we use PTAB).
              Columns of the table: XG, YG, ZG, S, S1.
    Method 2 (fallback): print the path with PRPATH and read the numbers from the text."""
    try:
        mapdl.paget("PTAB", "TABLE")
        table = np.array(mapdl.parameters["PTAB"])
        return table[:, 3], table[:, 4]
    except Exception as err:
        print(f"PAGET failed ({type(err).__name__}), using PRPATH text output instead.")
        text = mapdl.prpath("S1")
        rows = []
        for line in text.splitlines():
            parts = line.split()
            if len(parts) == 2:
                try:
                    rows.append([float(parts[0]), float(parts[1])])
                except ValueError:
                    pass                    # header or text line
        data = np.array(rows)
        return data[:, 0], data[:, 1]


def stress_gradient(s, sig, n_fit=4):
    """Relative stress gradient G [1/mm] at the surface.
    G_2pt : book method (WME 5.11) with the first two path points
    G_fit : straight-line fit through the first n_fit points (less sensitive to noise)"""
    G_2pt = (1.0 - sig[1] / sig[0]) / (s[1] - s[0])
    slope = np.polyfit(s[:n_fit], sig[:n_fit], 1)[0]
    G_fit = -slope / sig[0]
    return G_2pt, G_fit


# =============================================================================
# STEP 1: reproduce the Workbench model (t = 10 mm, r = 4 mm, F = 1 kN)
# =============================================================================
if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    work_dir = os.path.join(here, "mapdl_work")
    res_dir = os.path.join(here, "..", "results")
    os.makedirs(work_dir, exist_ok=True)
    os.makedirs(res_dir, exist_ok=True)

    print("Starting MAPDL ...")
    mapdl = launch_mapdl(run_location=work_dir, override=True)
    try:
        res = build_and_solve(mapdl, t=10.0, r=4.0, force=1000.0)
    finally:
        mapdl.exit()

    WB_SIGMA, WB_G = 18.36, 0.54     # Workbench results for comparison
    x0, y0, z0 = res["hot_spot"]
    print("\n" + "=" * 60)
    print("STEP 1 - PyMAPDL model vs. Workbench (t = 10 mm, r = 4 mm, F = 1 kN)")
    print("=" * 60)
    print(f"Nodes in model          : {res['n_nodes']}")
    print(f"Fillet areas found      : {res['n_fillet_areas']}   (expected 1-2)")
    print(f"Nodes carrying the load : {res['n_load_nodes']}")
    print(f"Hot spot (x, y, z)      : ({x0:.2f}, {y0:.2f}, {z0:.2f}) mm,  angle {res['angle']:.0f}°")
    print("-" * 60)
    dev_s = (res['sigma_max'] - WB_SIGMA) / WB_SIGMA * 100
    dev_g = (res['G'] - WB_G) / WB_G * 100
    print(f"sigma_max at fillet     : {res['sigma_max']:6.2f} MPa   Workbench {WB_SIGMA:.2f}  ({dev_s:+.1f} %)")
    print(f"G (fit, first 4 points) : {res['G']:6.3f} 1/mm  Workbench {WB_G:.2f}   ({dev_g:+.1f} %)")
    print(f"G (2-point, book)       : {res['G_2pt']:6.3f} 1/mm")
    print("=" * 60)

    # save the stress path and a plot
    np.savetxt(os.path.join(res_dir, "step1_path_R4_t10.csv"),
               np.column_stack([res["s_path"], res["sig_path"]]),
               delimiter=",", header="s_mm,sigma1_MPa", comments="")
    plt.figure(figsize=(6, 4))
    plt.plot(res["s_path"], res["sig_path"], "o-", ms=3)
    plt.xlabel("Distance from fillet surface [mm]")
    plt.ylabel("Max. principal stress [MPa]")
    plt.title("Stress along path into material (R4, t = 10 mm, 1 kN)")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(res_dir, "step1_path_R4_t10.png"), dpi=150)
    plt.show()
