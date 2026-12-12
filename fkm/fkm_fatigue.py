"""
fkm_fatigue.py
==============
Learning implementation of the FKM fatigue assessment with LOCAL stresses
(Ermüdungsfestigkeitsnachweis mit örtlichen Spannungen) for non-welded steel
components, following the 7th edition of the FKM guideline (2020) as presented in

    Wächter, Müller, Esderts: "Angewandter Festigkeitsnachweis nach FKM-Richtlinie",
    2nd ed., Springer Vieweg 2021 (cited below as [WME], chapter 5).

Equation numbers in comments:  (WME 5.x)  = book equation,  (FKM 4.x.x) = guideline.

Scope / limitations
-------------------
- Steel only (non-austenitic, S-N curve type I), room temperature, no welds.
- Stress components assessed one by one; combined utilisation by von Mises (WME 5.39).
- Mean stress: overload case F2 (constant stress ratio), as in the book.
- Constant amplitude (fatigue limit, K_BK = 1) or a load spectrum with Miner elementar.
- This is a learning tool, NOT a certified FKM verification.

All functions were checked against the book's worked examples in validate_book.py.
"""

import math
from dataclasses import dataclass, field

E_STEEL = 210_000.0      # Young's modulus steel [MPa] (FKM Tab. 3.3.1)


# =============================================================================
# 1. MATERIAL
# =============================================================================

@dataclass
class Material:
    """Standard values (Normwerte) from FKM Annex 5.1 plus steel group constants."""
    name: str
    Rm_N: float                 # standard tensile strength [MPa]
    Rp_N: float                 # standard yield strength [MPa]
    A_N: float = 0.0            # standard elongation at fracture [-] (static check only)
    f_W_sigma: float = 0.45     # FKM Tab. 4.2.1: 0.45 "Stahl außer diesen", 0.40 e.g. forged steel
    # steel group constants (fixed for steel in FKM)
    a_R: float = 0.22           # roughness, FKM Tab. 4.3.5
    Rm_N_min: float = 400.0     # roughness, FKM Tab. 4.3.5 [MPa]
    k_st: float = 30.0          # Weibull exponent, FKM Tab. 4.3.3
    n_prime: float = 0.15       # cyclic hardening exponent (n_vm)
    Rm_bm: float = 680.0        # constant in n_bm [MPa]
    a_M: float = 0.35           # mean stress sensitivity, FKM Tab. 4.4.1
    b_M: float = -0.1           # mean stress sensitivity, FKM Tab. 4.4.1
    a_G: float = 0.5            # Stieler support concept (alternative)
    b_G: float = 2700.0         # Stieler support concept (alternative) [MPa]
    k_sigma: float = 5.0        # S-N slope (steel)
    N_D: float = 1e6            # knee point cycles (steel)
    E: float = E_STEEL


def size_factor(d_eff, d_eff_N, a_d):
    """Technological size factor K_d (WME 4.4 context, FKM 3.2.x) for d_eff_N < d_eff < 250 mm.
    For d_eff <= d_eff_N: K_d = 1."""
    if d_eff <= d_eff_N:
        return 1.0
    num = 1.0 - 0.7686 * a_d * math.log10(d_eff / 7.5)
    den = 1.0 - 0.7686 * a_d * math.log10(d_eff_N / 7.5)
    return num / den


def material_fatigue_limit(Rm, mat: Material):
    """sigma_W,zd = f_W,sigma * Rm   (WME 5.1, FKM 4.2.1)"""
    return mat.f_W_sigma * Rm


# =============================================================================
# 2. SUPPORT FACTOR n  (material-mechanical concept, FKM 4.3.1.3.2)
# =============================================================================

def n_statistical(A_sigma_st, mat: Material, A_ref=500.0):
    """Statistical support factor n_st = (A_ref / A_sigma,st)^(1/k_st)   (WME 5.7)
    A_sigma_st = highly stressed surface [mm²] from the stress integral (WME 5.6)."""
    return (A_ref / A_sigma_st) ** (1.0 / mat.k_st)


def eps_pl_W(Rm):
    """Cyclic plastic strain tolerable at the fatigue limit   (WME 5.9)"""
    if Rm <= 630.0:
        return 2e-4
    return 2e-4 * (1.0 - 0.375 * (Rm / 630.0 - 1.0))


def n_deformation(n_st, sigma_W_zd, Rm, mat: Material):
    """Deformation-mechanical support factor (Neuber macro support)   (WME 5.8)
    n_vm = sqrt( 1 + E*eps_pl,W / sigma_W,zd * n_st^(1/n' - 1) )"""
    return math.sqrt(1.0 + mat.E * eps_pl_W(Rm) / sigma_W_zd * n_st ** (1.0 / mat.n_prime - 1.0))


def n_fracture(G, Rm, n_st, n_vm, mat: Material):
    """Fracture-mechanical support factor   (WME 5.10)
    G in 1/mm. For G <= 0 the book sets n_bm = 1."""
    if G <= 0:
        return 1.0
    sG = math.sqrt(G)  # sqrt(G * mm)
    denom = 5.0 * n_vm * n_st + Rm / mat.Rm_bm * math.sqrt((7.5 + sG) / (1.0 + 0.2 * sG))
    return max((5.0 + sG) / denom, 1.0)


def support_factor_material_mech(G, A_sigma_st, sigma_W_zd, Rm, mat: Material):
    """n_sigma = n_st * n_vm * n_bm   (WME 5.3, FKM 4.3.10). Returns (n, n_st, n_vm, n_bm)."""
    n_st = n_statistical(A_sigma_st, mat)
    n_vm = n_deformation(n_st, sigma_W_zd, Rm, mat)
    n_bm = n_fracture(G, Rm, n_st, n_vm, mat)
    return n_st * n_vm * n_bm, n_st, n_vm, n_bm


def support_factor_stieler(G, Rm, mat: Material):
    """Alternative: Stieler support concept (FKM 4.3.1.3.1), needs only G.
    Book footnote 12 (WME p.107) gives n = 1.081 for the shaft example."""
    if G <= 0:
        return 1.0
    if G <= 0.1:
        return 1.0 + G * 10 ** (-(mat.a_G - 0.5 + Rm / mat.b_G))
    if G <= 1.0:
        return 1.0 + math.sqrt(G) * 10 ** (-(mat.a_G + Rm / mat.b_G))
    return 1.0 + G ** 0.25 * 10 ** (-(mat.a_G + Rm / mat.b_G))


# =============================================================================
# 3. DESIGN FACTOR K_WK
# =============================================================================

def roughness_factor(Rz, Rm, mat: Material):
    """K_R,sigma = 1 - a_R * lg(Rz/µm) * lg(2*Rm / Rm_N,min)   (WME 5.12, FKM 4.3.22)"""
    return 1.0 - mat.a_R * math.log10(Rz) * math.log10(2.0 * Rm / mat.Rm_N_min)


def notch_factor_estimate(G, b, n):
    """Estimated notch factor K~f for the roughness term   (WME 5.14 - 5.16)
    r = 2/G,  K_t = max(1.164*(b/r)^0.36, 1),  K_f = max(K_t/n, 1).
    b = wall thickness derived from d_eff. If in doubt use K_f = 1 (conservative, WME p.109)."""
    if G <= 0:
        return 1.0, math.inf, 1.0
    r = 2.0 / G
    K_t = max(1.164 * (b / r) ** 0.36, 1.0)
    return max(K_t / n, 1.0), r, K_t


def design_factor(n, K_f, K_R, K_V=1.0, K_S=1.0):
    """K_WK = 1/n * [1 + 1/K_f * (1/K_R - 1)] * 1/(K_V*K_S)   (WME 5.17, FKM 4.3.1)"""
    return (1.0 / n) * (1.0 + (1.0 / K_f) * (1.0 / K_R - 1.0)) / (K_V * K_S)


# =============================================================================
# 4. MEAN STRESS
# =============================================================================

def mean_stress_sensitivity(Rm, mat: Material):
    """M_sigma = max(a_M * 1e-3 * Rm + b_M, 0)   (WME 5.26, FKM 4.4.6)"""
    return max(mat.a_M * 1e-3 * Rm + mat.b_M, 0.0)


def mean_stress_factor(sigma_a, sigma_m, M):
    """K_AK for overload case F2 (constant R)   (WME 5.22 - 5.25, FKM 4.4.8 - 4.4.11)"""
    if sigma_a <= 0:
        raise ValueError("sigma_a must be > 0")
    if sigma_m + sigma_a == 0:          # sigma_max = 0  -> R = -inf
        R = -math.inf
    else:
        R = (sigma_m - sigma_a) / (sigma_m + sigma_a)
    if R > 1.0:                                         # range I (compressive, sigma_max < 0)
        return 1.0 / (1.0 - M)
    if R <= 0.0:                                        # range II
        return 1.0 / (1.0 + M * sigma_m / sigma_a)
    if R < 0.5:                                         # range III
        return (3.0 + M) / ((1.0 + M) * (3.0 + M * sigma_m / sigma_a))
    return (3.0 + M) / (3.0 * (1.0 + M) ** 2)           # range IV


# =============================================================================
# 5. VARIABLE AMPLITUDE FACTOR K_BK
# =============================================================================

def miner_elementary_A(amplitudes, counts, mat: Material):
    """Life multiple A_ele for Miner elementar   (WME 5.31)
    amplitudes: list of (mean-stress-corrected) amplitudes, counts: cycles per step."""
    N = sum(counts)
    s1 = max(amplitudes)
    return 1.0 / sum(n / N * (s / s1) ** mat.k_sigma for s, n in zip(amplitudes, counts))


def effective_miner_sum(A, D_m_min=0.3):
    """D_m = min(max(D_m_min, 2/A^0.25), 1)   (WME 5.32)"""
    return min(max(D_m_min, 2.0 / A ** 0.25), 1.0)


def variable_amplitude_factor(N, A, sigma_AK, sigma_BK_max, mat: Material):
    """K_BK = min( (N_D*A*D_m/N)^(1/k), sigma_BK,max/sigma_AK )   (WME 5.33)"""
    D_m = effective_miner_sum(A)
    return min((mat.N_D * A * D_m / N) ** (1.0 / mat.k_sigma), sigma_BK_max / sigma_AK)


# =============================================================================
# 6. SAFETY FACTORS
# =============================================================================

J_F_TABLE = {  # FKM Tab. 4.5.1 / WME Tab. 5.3: (consequence, regular inspection) -> j_F
    ("high", False): 1.5, ("medium", False): 1.4, ("low", False): 1.3,
    ("high", True): 1.35, ("medium", True): 1.25, ("low", True): 1.2,
}


def load_safety_factor(LSD_S=None, x_S=2.0):
    """j_S = 10^(x_S * LSD_S); safe (conservative) load assumption -> j_S = 1   (WME p.133)"""
    return 1.0 if LSD_S is None else 10 ** (x_S * LSD_S)


# =============================================================================
# 7. FULL ASSESSMENT – one stress component, constant amplitude
# =============================================================================

@dataclass
class Component:
    K_d_m: float = 1.0          # size factor for Rm (S355, d_eff = 10 mm < d_eff,N -> 1)
    K_d_p: float = 1.0          # size factor for Rp
    K_A: float = 1.0            # anisotropy factor
    Rz: float = 25.0            # mean roughness Rz [µm] at the hot spot
    K_V: float = 1.0            # surface treatment (none)
    K_S: float = 1.0            # coating (none)
    b_wall: float = None        # wall thickness b for K~f estimate [mm]; None -> K_f = 1 (conservative)


def fkm_fatigue(sigma_a, sigma_m, G, mat: Material, comp: Component,
                A_sigma_st=None, support="material", j_S=1.0, j_F=1.5, verbose=True):
    """FKM fatigue assessment with local stresses for one stress component,
    constant amplitude, fatigue-limit check (K_BK = 1).

    sigma_a, sigma_m : local amplitude / mean stress at the hot spot [MPa] (FEM)
    G                : relative stress gradient at the hot spot [1/mm] (FEM path)
    A_sigma_st       : highly stressed surface [mm²] (stress integral). Needed for
                       support="material"; if None, 500 mm² is used -> n_st = 1 (conservative).
    support          : "material" (n_st*n_vm*n_bm, book's method) or "stieler"
    j_S, j_F         : load and material safety factors, j_D = j_S * j_F
    """
    Rm = comp.K_d_m * comp.K_A * mat.Rm_N
    sigma_W_zd = material_fatigue_limit(Rm, mat)

    if support == "material":
        A_used = 500.0 if A_sigma_st is None else A_sigma_st
        n, n_st, n_vm, n_bm = support_factor_material_mech(G, A_used, sigma_W_zd, Rm, mat)
    elif support == "stieler":
        A_used, n_st, n_vm, n_bm = None, None, None, None
        n = support_factor_stieler(G, Rm, mat)
    else:
        raise ValueError("support must be 'material' or 'stieler'")

    K_R = roughness_factor(comp.Rz, Rm, mat)
    if comp.b_wall is None:
        K_f, r_eq, K_t = 1.0, None, None
    else:
        K_f, r_eq, K_t = notch_factor_estimate(G, comp.b_wall, n)
    K_WK = design_factor(n, K_f, K_R, comp.K_V, comp.K_S)
    sigma_WK = sigma_W_zd / K_WK

    M = mean_stress_sensitivity(Rm, mat)
    K_AK = mean_stress_factor(sigma_a, sigma_m, M)
    sigma_AK = K_AK * sigma_WK
    K_BK = 1.0                      # constant amplitude, fatigue limit (Dauerfestigkeitsnachweis)
    sigma_BK = K_BK * sigma_AK

    j_D = j_S * j_F
    a_BK = sigma_a * j_D / sigma_BK

    res = dict(Rm=Rm, sigma_W_zd=sigma_W_zd, support=support, A_sigma_st=A_used,
               n_st=n_st, n_vm=n_vm, n_bm=n_bm, n=n, K_R=K_R, K_f=K_f, r_eq=r_eq, K_t=K_t,
               K_WK=K_WK, sigma_WK=sigma_WK, M=M, K_AK=K_AK, sigma_AK=sigma_AK,
               K_BK=K_BK, sigma_BK=sigma_BK, j_D=j_D, sigma_a_allow=sigma_BK / j_D, a_BK=a_BK)
    if verbose:
        print_report(sigma_a, sigma_m, G, res)
    return res


def combined_utilisation(a1, a2, a3=0.0):
    """Combined degree of utilisation (von Mises)   (WME 5.39/5.40).
    Pass signed values: sign of the transfer factor * a_BK."""
    return math.sqrt(0.5 * ((a1 - a2) ** 2 + (a2 - a3) ** 2 + (a3 - a1) ** 2))


# =============================================================================
# 8. STATIC ASSESSMENT (local stresses, FKM chapter 3) – simplified
# =============================================================================

def plastic_support_factor(Rm, Rp, A, K_p, h_lt_third=True, E=E_STEEL):
    """n_pl = min( sqrt(eps_ertr*E/Rp), f_R*K_p )   (WME 4.9, FKM 3.3.2)
    eps_ertr = eps_ref = A + Rp/E for multiaxiality h < 1/3; f_R = 0.5*(1 + Rm/Rp).
    K_p = plastic notch factor (limit load / load at first yield), e.g. from
    elastic-ideal-plastic FEM; 1.5 = unnotched rectangle in bending (conservative estimate)."""
    if not h_lt_third:
        raise NotImplementedError("h >= 1/3 not implemented")
    eps_ertr = A + Rp / E
    f_R = 0.5 * (1.0 + Rm / Rp)
    return min(math.sqrt(eps_ertr * E / Rp), f_R * K_p)


def static_safety_factor(Rm, Rp, j_S=1.0, j_m=2.0, j_p=1.5):
    """j_ges = j_S * max(j_m * Rp/Rm, j_p)   (WME 4.10, FKM 3.5.4)"""
    return j_S * max(j_m * Rp / Rm, j_p)


def fkm_static(sigma_v_max, mat: Material, comp: Component, K_p=1.5, j_S=1.0):
    """Static assessment: a_SK = sigma_v / (n_pl * Rp / j_ges)"""
    Rm = comp.K_d_m * comp.K_A * mat.Rm_N
    Rp = comp.K_d_p * comp.K_A * mat.Rp_N
    n_pl = plastic_support_factor(Rm, Rp, mat.A_N, K_p)
    j_ges = static_safety_factor(Rm, Rp, j_S)
    sigma_SK = n_pl * Rp
    return dict(Rp=Rp, n_pl=n_pl, sigma_SK=sigma_SK, j_ges=j_ges,
                a_SK=sigma_v_max / (sigma_SK / j_ges))


# =============================================================================
# 9. OUTPUT
# =============================================================================

def print_report(sigma_a, sigma_m, G, r):
    f = lambda v, d=3: "-" if v is None else f"{v:.{d}f}"
    print("=" * 64)
    print("FKM fatigue assessment, local stresses (7th ed.) – learning tool")
    print("=" * 64)
    print(f"Input: sigma_a = {sigma_a:.1f} MPa, sigma_m = {sigma_m:.1f} MPa, G = {G:.3f} 1/mm")
    print("-" * 64)
    print(f"Rm                         = {r['Rm']:9.1f} MPa")
    print(f"sigma_W,zd                 = {r['sigma_W_zd']:9.1f} MPa")
    print(f"support concept            = {r['support']}"
          + (f"  (A_sigma,st = {r['A_sigma_st']:.1f} mm²)" if r['A_sigma_st'] else ""))
    print(f"  n_st / n_vm / n_bm       = {f(r['n_st'])} / {f(r['n_vm'])} / {f(r['n_bm'])}")
    print(f"  n (support factor)       = {r['n']:9.3f}")
    print(f"K_R (roughness)            = {r['K_R']:9.3f}")
    print(f"K~f (est. notch factor)    = {r['K_f']:9.3f}")
    print(f"K_WK (design factor)       = {r['K_WK']:9.3f}")
    print(f"sigma_WK                   = {r['sigma_WK']:9.1f} MPa")
    print(f"M_sigma                    = {r['M']:9.4f}")
    print(f"K_AK (mean stress, F2)     = {r['K_AK']:9.4f}")
    print(f"sigma_AK = sigma_BK        = {r['sigma_AK']:9.1f} MPa   (K_BK = 1, const. amplitude)")
    print(f"j_D                        = {r['j_D']:9.3f}")
    print(f"sigma_a,allow = BK/j_D     = {r['sigma_a_allow']:9.1f} MPa")
    print("-" * 64)
    status = "PASSED" if r['a_BK'] <= 1.0 else "FAILED"
    print(f"Degree of utilisation a_BK = {r['a_BK']:.3f}  ->  {status}")
    print("=" * 64)
