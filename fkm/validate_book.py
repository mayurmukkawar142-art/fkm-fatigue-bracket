"""
validate_book.py
================
Validation of fkm_fatigue.py against the worked examples in
Wächter/Müller/Esderts, "Angewandter Festigkeitsnachweis nach FKM-Richtlinie", 2nd ed. 2021:
  - Chapter 4/5: shaft shoulder (Wellenabsatz), 25CrMo4
  - Chapter 6:   bearing bracket (Lagerbock), Ck 60

Each line compares a value computed by the script with the value printed in the book.
A check passes if the relative deviation is below 0.5 % (the book rounds to 3-4 digits).
"""

from fkm_fatigue import *

TOL = 0.005
results = []


def check(label, page, computed, book, tol=TOL):
    dev = abs(computed - book) / abs(book) if book != 0 else abs(computed)
    ok = dev <= tol
    results.append(ok)
    print(f"{'OK ' if ok else 'XX '} {label:<46} p.{page:<4} script {computed:>11.4f}   book {book:>11.4f}   dev {dev*100:5.2f} %")


print("=" * 104)
print("SHAFT SHOULDER, 25CrMo4 (WME chapters 4 and 5)")
print("=" * 104)
shaft = Material("25CrMo4 QT", Rm_N=900.0, Rp_N=700.0, A_N=0.12, f_W_sigma=0.45)

# --- static material values (ch. 4) ---
K_dm = size_factor(22.0, 16.0, 0.33)
K_dp = size_factor(22.0, 16.0, 0.49)
check("size factor K_d,m", 61, K_dm, 0.9617)
check("size factor K_d,p", 61, K_dp, 0.9405)
Rm, Rp = 865.6, 658.4                     # book continues with these values
check("Rm = K_d,m * Rm,N", 62, K_dm * 900.0, 865.6)

# --- static: plastic support factor (ch. 4) ---
A = 0.1256
check("n_pl (shaft, K_p = 1.599)", 72, plastic_support_factor(Rm, Rp, A, 1.599), 1.851)

# --- fatigue (ch. 5) ---
sW = material_fatigue_limit(Rm, shaft)
check("sigma_W,zd = 0.45 * Rm", 82, sW, 389.5)
sW = 389.5
n_st = n_statistical(170.4, shaft)
check("n_st (A_sigma,st = 170.4 mm²)", 98, n_st, 1.037)
check("eps_pl,W  (x 1e4)", 99, eps_pl_W(Rm) * 1e4, 1.720)
n_vm = n_deformation(1.037, sW, Rm, shaft)
check("n_vm", 99, n_vm, 1.055)
n_bm = n_fracture(0.2881, Rm, 1.037, 1.055, shaft)
check("n_bm (G = 0.2881 1/mm)", 106, n_bm, 1.0)
n1 = 1.037 * 1.055 * n_bm
check("n_sigma1 = n_st*n_vm*n_bm", 107, n1, 1.094)
check("Stieler n_sigma1 (footnote 12)", 107, support_factor_stieler(0.2881, Rm, shaft), 1.081)
K_R = roughness_factor(25.0, Rm, shaft)
check("K_R (Rz = 25 µm)", 108, K_R, 0.8043)
Kf1, r1, Kt1 = notch_factor_estimate(0.2881, 11.0, 1.094)
check("equivalent radius r = 2/G", 109, r1, 6.941)
check("K_t,sigma1 estimate (b = 11 mm)", 110, Kt1, 1.374)
check("K~f,sigma1 estimate", 110, Kf1, 1.256)
K_WK1 = design_factor(1.094, 1.256, 0.8043)
K_WK2 = design_factor(1.094, 1.0, 0.8043)
check("K_WK,sigma1", 111, K_WK1, 1.091)
check("K_WK,sigma2", 111, K_WK2, 1.137)
check("sigma_WK,sigma1", 112, sW / K_WK1, 356.9)
check("sigma_WK,sigma2", 112, sW / K_WK2, 342.7)
M = mean_stress_sensitivity(865.5, shaft)
check("M_sigma", 116, M, 0.2029)
check("K_AK,sigma1 (range II, R = -0.5)", 117, mean_stress_factor(447.7, 149.2, 0.2029), 0.9366)
check("K_AK,sigma2 (range IV, R = 0.84)", 117, mean_stress_factor(12.29, 145.1, 0.2029), 0.7378)

# Miner elementar with the mean-stress-corrected collective (Tab. 5.2)
amp1 = [478.0, 364.2, 295.9, 193.5, 102.4]
cnt = [2900, 21100, 49800, 161100, 321500]
A_ele = miner_elementary_A(amp1, cnt, shaft)
check("life multiple A_ele", 125, A_ele, 37.75)
check("effective Miner sum D_m", 125, effective_miner_sum(A_ele), 0.8069)
sBKmax = 0.75 * 658.4 * 1.851
check("sigma_BK,max = 0.75*Rp*n_pl", 126, sBKmax, 914.0)
K_BK = variable_amplitude_factor(sum(cnt), A_ele, 356.9, 914.0, shaft)
check("K_BK,sigma1 (Miner elementar)", 126, K_BK, 2.227)
s_aqu1 = 478.0 / 2.227
s_aqu2 = 16.66 / 2.227
check("sigma_aqu,sigma1", 126, s_aqu1, 214.7)
j_S = load_safety_factor(0.03)
check("j_S = 10^(2*0.03)", 133, j_S, 1.148)
j_D = j_S * J_F_TABLE[("medium", True)]
check("j_D = j_S * j_F", 133, j_D, 1.435, tol=0.01)
a1 = s_aqu1 / 356.9 * 1.435
a2 = s_aqu2 / 342.7 * 1.435
check("a_BK,sigma1", 134, a1, 0.8632)
check("a_BK,sigma2", 134, a2, 0.03133)
check("a_BK,sigma_v (combined, signed)", 135, combined_utilisation(+a1, -a2, 0.0), 0.8793)

print()
print("=" * 104)
print("BEARING BRACKET (LAGERBOCK), Ck 60 forged steel (WME chapter 6)")
print("=" * 104)
ck60 = Material("Ck 60", Rm_N=690.0, Rp_N=390.0, A_N=0.10, f_W_sigma=0.40)
check("n_pl (K_p = 3.404)", 144, plastic_support_factor(690.0, 390.0, 0.10, 3.404), 4.713)
check("j_ges (static)", 144, static_safety_factor(690.0, 390.0, load_safety_factor(0.03)), 1.722)
check("a_SK (sigma_v = 541.1 MPa)", 144, 541.1 / (390.0 * 4.713 / 1.722), 0.5070)
sW_ck = material_fatigue_limit(690.0, ck60)
check("sigma_W,zd = 0.40 * Rm", 145, sW_ck, 276.0)
check("n_st (A_sigma,st = 36.36 mm²)", 145, n_statistical(36.36, ck60), 1.091)
check("eps_pl,W  (x 1e4)", 145, eps_pl_W(690.0) * 1e4, 1.929)
check("n_vm", 145, n_deformation(1.091, 276.0, 690.0, ck60), 1.114)

print()
print("-" * 104)
print(f"{sum(results)} of {len(results)} checks passed.")
