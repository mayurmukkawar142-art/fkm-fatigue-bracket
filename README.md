# Automated FKM Fatigue Assessment of an L-Bracket

Static FEM → hand-calculation check → FKM fatigue assessment (local stresses, 7th ed. 2020) → automated parameter study with PyMAPDL, for a machined S355JR L-bracket.

![Utilisation vs. fillet radius](results/utilisation_vs_radius.png)

## Key results

| Result | Value |
| --- | --- |
| Fatigue utilisation, base design (t = 10 mm, R4, F_a = 2 kN, F_m = 1 kN) | **a_BK = 0.28** |
| Static utilisation, base design | a_SK = 0.13 |
| Minimum fillet radius at F_a = 7 kN, t = 10 mm | **3.7 mm** → R5 recommended (a_BK = 0.86) |
| Minimum fillet radius at F_a = 7 kN, t = 8 mm | 8.8 mm → R10 (a_BK = 0.92) |
| t = 6 mm at F_a = 7 kN | fails for every radius up to 12 mm |
| FKM code vs. textbook (Wächter/Müller/Esderts 2021) | **39 of 39 values within 0.05 %** |
| PyMAPDL model vs. Workbench (peak stress at fillet) | +1.7 % |

## Method

1. **Hand calculation:** beam theory at the fillet, σ_nom = 12.0 MPa per kN, Kt ≈ 1.5.
2. **Static FEM (ANSYS Workbench):** boundary-condition study (fixed holes vs. fixed bottom face), mesh convergence at the fillet (< 0.3 % change below 1 mm), stress gradient from a path normal to the surface (G = 0.54 1/mm).
3. **FKM assessment (Python):** local-stress concept with the material-mechanical support factor n = n_st · n_vm · n_bm, roughness, mean stress (overload case F2) and safety factors. Validated against the worked examples in the textbook.
4. **Parameter study (PyMAPDL):** the bracket is built, meshed, solved and post-processed in code; the hot spot and the gradient path are found automatically. 24 cases: t = 6, 8, 10 mm × r = 2 … 12 mm.

## Repository structure

```
fkm/
    fkm_fatigue.py        FKM procedure, one function per step (book equation numbers in comments)
    validate_book.py      recomputes the textbook examples, 39 checks
    run_bracket.py        assessment of the base design + sensitivity studies
model/
    bracket_model.py      parametric bracket in PyMAPDL (geometry, mesh, BCs, solve, hot spot, gradient)
    parameter_study.py    loop over thickness and fillet radius, FKM assessment, plot
results/
    parameter_study.csv   all 24 cases (stress per kN, G, hot-spot angle, nodes, a_BK)
    utilisation_vs_radius.png
    step1_path_R4_t10.png stress along the path into the material
report.pdf                full report: hand calculation, FEM, FKM, parameter study, limitations
```

## How to run

Requires Python 3.11, Ansys MAPDL (tested with 2022 R1 Student) and the packages in `requirements.txt`.

```bash
pip install -r requirements.txt
cd fkm
python validate_book.py      # should print "39 of 39 checks passed"
python run_bracket.py        # base design
cd ../model
python bracket_model.py      # single case, compare with Workbench
python parameter_study.py    # full study (about 1 h; set QUICK = True for t = 10 mm only)
```

## Limitations

- Learning implementation of the FKM procedure, **not a certified FKM verification**.
- Constant-amplitude loading, uniaxial stress at the hot spot, room temperature, no welds.
- Linear-elastic FEM; rigid mounting idealised by a fixed bottom face; no bolt preload or contact.
- S355JR standard values (Rm,N = 470 MPa, Rp,N = 355 MPa) and Rz = 25 µm are assumptions; the highly stressed surface was not computed (n_st = 1, conservative).
- Mesh scatter between free tetrahedral meshes is about ±2 %.

## References

- FKM-Richtlinie: Rechnerischer Festigkeitsnachweis für Maschinenbauteile, 7th ed., VDMA 2020.
- Wächter, M., Müller, C., Esderts, A.: Angewandter Festigkeitsnachweis nach FKM-Richtlinie, 2nd ed., Springer Vieweg 2021.
- PyMAPDL (ansys-mapdl-core) documentation.
