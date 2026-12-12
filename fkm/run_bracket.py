"""
run_bracket.py
==============
FKM fatigue + static assessment of the L-bracket (S355JR, t = 10 mm, fillet R4).

FEM input (ANSYS Mechanical, mesh 0.25 mm at fillet, bottom face fixed,
force on vertical-leg holes, opening the L):
  - max. principal stress at fillet for F = 1 kN : 18.36 MPa
  - relative stress gradient G (path at 30°, Y = 0): 0.54 1/mm
"""

from fkm_fatigue import Material, Component, fkm_fatigue, fkm_static

# ---- material: S355JR (1.0045), values to be confirmed in FKM Annex 5.1 ----
S355JR = Material("S355JR (1.0045)", Rm_N=470.0, Rp_N=355.0, A_N=0.22,
                  f_W_sigma=0.45)          # "Stahl außer diesen" (FKM Tab. 4.2.1)

# ---- component ----
bracket = Component(
    K_d_m=1.0, K_d_p=1.0,   # d_eff = 10 mm < d_eff,N -> K_d = 1
    Rz=25.0,                # machined fillet, same assumption as the book's shaft (to confirm)
    b_wall=None,            # None -> K~f = 1 (book: conservative choice "im Zweifelsfall")
)

# ---- FEM results and loads ----
sigma_1kN = 18.36           # MPa per kN
G = 0.54                    # 1/mm
F_a, F_m = 2.0, 1.0         # kN

sigma_a = sigma_1kN * F_a
sigma_m = sigma_1kN * F_m

# ---- safety: safe load assumption (j_S = 1), high consequences, no inspection (j_F = 1.5) ----
j_S, j_F = 1.0, 1.5

print("\n### MAIN RESULT: material-mechanical support concept (book's method),")
print("### A_sigma,st not yet computed -> 500 mm² assumed (n_st = 1, conservative)\n")
res = fkm_fatigue(sigma_a, sigma_m, G, S355JR, bracket, A_sigma_st=None,
                  support="material", j_S=j_S, j_F=j_F)

print("\n### COMPARISON: Stieler support concept (only needs G)\n")
res_st = fkm_fatigue(sigma_a, sigma_m, G, S355JR, bracket, support="stieler",
                     j_S=j_S, j_F=j_F)

print("\n### SENSITIVITY: highly stressed surface A_sigma,st")
for A in (50, 100, 200, 500):
    r = fkm_fatigue(sigma_a, sigma_m, G, S355JR, bracket, A_sigma_st=A,
                    support="material", j_S=j_S, j_F=j_F, verbose=False)
    print(f"  A = {A:4d} mm²  ->  n = {r['n']:.3f},  a_BK = {r['a_BK']:.3f}")

print("\n### SENSITIVITY: roughness Rz")
for Rz in (6.3, 12.5, 25.0, 50.0):
    c = Component(Rz=Rz)
    r = fkm_fatigue(sigma_a, sigma_m, G, S355JR, c, support="material",
                    j_S=j_S, j_F=j_F, verbose=False)
    print(f"  Rz = {Rz:5.1f} µm  ->  K_R = {r['K_R']:.3f},  a_BK = {r['a_BK']:.3f}")

# ---- load at which a_BK = 1 (same ratio F_m/F_a, linear model) ----
print(f"\nF_a for a_BK = 1 (F_m = 0.5*F_a): approx. {F_a / res['a_BK']:.1f} kN")

# ---- static check (von Mises ~ max. principal for this near-uniaxial hot spot) ----
st = fkm_static(sigma_a + sigma_m, S355JR, bracket, K_p=1.5, j_S=j_S)
print(f"\nStatic check: sigma_max = {sigma_a + sigma_m:.1f} MPa, n_pl = {st['n_pl']:.3f}, "
      f"j_ges = {st['j_ges']:.3f}, a_SK = {st['a_SK']:.3f}")
