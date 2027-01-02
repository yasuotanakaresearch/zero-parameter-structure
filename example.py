"""
End-to-end minimal example for Zero Parameter Structure.

This script shows that the minimal causal-inheritance construction generates
R and S, after which cosmological density ratios, electron-sector quantities,
gravity, quark masses, neutrino masses, and weak-boson mass
relations are computed from the same fixed structural definitions.
SNR v1.1 is evaluated separately using its Fano response prescriptions.
Gravity v1.1 and Weak-Boson Masses v1.0 compare the electromagnetic and
SNR charged-sector inputs.

The file is organized into independent sections so that each section can later
be transferred to a separate Jupyter Notebook cell with minimal modification.

No free parameters. No tuning. Only structure.

For full theory-vs-observation comparisons, run:

    python -m code.paper1_cosmology
    python -m code.paper2_electron
    python -m code.paper3_gravity
    python -m code.paper4_quark_mass
    python -m code.paper5_neutrino
    python -m code.paper6_higgs_electroweak
    python -m code.paper7_cosmological_kinematics
    python -m code.paper_snr_fano_response
"""

from fractions import Fraction
from decimal import Decimal, localcontext
import math


# =========================================================
# Physical constants
# =========================================================

c = 299792458       # exact, m/s
h = 6.62607015e-34  # exact, J s
hbar = h / (2 * math.pi)
AU_M = 149597870700


# =========================================================
# Common structural definitions
# =========================================================

# Minimal causal-inheritance pair selected by the foundational construction.
q = 2
q_sharp = q + 1

def X(n: int, s: int = 0) -> int:
    """Generated X-sequence: X(n,s) = q_sharp * q^n + s."""
    return q_sharp * q**n + s

def Y(n: int) -> int:
    """Generated Y-sequence: Y(n) = q^(n+1) - 1."""
    return q**(n + 1) - 1

def P(n: int) -> int:
    """Unit-normalized product map: P(n) = X(n)Y(n)/q_sharp."""
    numerator = X(n) * Y(n)
    assert numerator % q_sharp == 0
    return numerator // q_sharp

def I(x: int | Fraction, y: int | Fraction) -> Fraction:
    """Part IV (v1.3) coefficient function."""
    return Fraction(q_sharp, q) * x + Fraction(q, q_sharp) * y

# Distinguished product-map values.
P1 = P(1)       # 6
P2 = P(q)       # 28
P3 = P(q**2)    # 496

# Structural ratios derived directly from the X/Y hierarchy.
R = Fraction(X(q, +1), X(1))
S = Fraction(Y(q**2), X(q_sharp))

# Core structural checks.
assert (q, q_sharp) == (2, 3)
assert (P1, P2, P3) == (6, 28, 496)
assert X(q**2) == q * X(q_sharp)
assert Fraction(q, 1) / S == Fraction(X(q**2), Y(q**2))
assert R == Fraction(q, 1) + Fraction(1, P1)
assert S == Fraction(P3, P1 * q**P1)
assert R - S == Fraction(P2, q**(P1 - 1))

# Legacy downstream interface retained unchanged for sector formulas.
# These labels are not the same objects as P1, P2, P3 above.
P_MIN = 2
P_MID = 5
P_MAX = 7

# 3R^2 structural family
B_alpha = 3 * R**2 / S
B_q     = 3 * R**2 * S

# 8R structural family
A_d     = 8 * R / S
A_tau   = 8 * R * S
A_u     = math.pi * R * A_d


# =========================================================
# Shared helpers
# =========================================================

def alpha2_transfer(alpha_value: float, i: int, j: int) -> float:
    """Return alpha^2_[i->j] = alpha^(2(i-j))."""
    return alpha_value ** (2 * (i - j))


def print_rows(rows: list[tuple[str, float, str, str]]) -> None:
    """Print rows as name, formatted value, and optional unit."""
    for name, value, unit, number_format in rows:
        value_text = format(float(value), number_format)
        print(f"{name:<18} = {value_text:>20} {unit:<8}")


# =========================================================
# Cosmology
# =========================================================

# Paper 1 starts from the finite L1 candidate set
#   R(1..4), S(1..4)
# and reduces it directly to R(q) and S(q^2) by exact
# rational square-root closure.  The rest of this end-to-end
# example continues with the R(q) survivor, as before.

def R_map(n: int) -> Fraction:
    return Fraction(q * X(n, +1), X(n))


def S_map(n: int) -> Fraction:
    return Fraction(q * Y(n), X(n))


def cosmology_from_T(T: Fraction):
    omega_L = T / (1 + T)
    omega_m = 1 / (1 + T)
    omega_b = 1 / (3 * T * (1 + T))
    omega_dm = omega_m - omega_b

    assert omega_m**2 == 3 * omega_L * omega_b
    return omega_L, omega_dm, omega_b, omega_m


def Zc_from_densities(values):
    omega_L, omega_dm, _, omega_m = values
    return (omega_dm + omega_m) / omega_L


def rational_sqrt_fraction(value: Fraction):
    if value < 0:
        return None

    sn = math.isqrt(value.numerator)
    sd = math.isqrt(value.denominator)

    if sn * sn == value.numerator and sd * sd == value.denominator:
        return Fraction(sn, sd)

    return None


cosmology_candidates = []
for label, func in (("R", R_map), ("S", S_map)):
    for n in range(1, 5):
        T = func(n)
        values = cosmology_from_T(T)
        zc = Zc_from_densities(values)
        root = rational_sqrt_fraction(zc)
        cosmology_candidates.append((label, n, T, values, zc, root))

cosmology_survivors = [
    row for row in cosmology_candidates
    if row[5] is not None
]

assert [
    (label, n, T, root)
    for label, n, T, _, _, root in cosmology_survivors
] == [
    ("R", 2, Fraction(13, 6),  Fraction(12, 13)),
    ("S", 4, Fraction(31, 24), Fraction(36, 31)),
]

assert R_map(q)    == R
assert S_map(q**2) == S

# Downstream sectors in this end-to-end example continue with R(q).
Omega_L, Omega_dm, Omega_b, Omega_m = cosmology_from_T(R)


# =========================================================
# Electromagnetic coupling and mass hierarchy — Paper 2 v1.1
# =========================================================

def K(n: int, d: int | None = None, s: int = 1) -> Fraction:
    """Structural affine factor K(n;d,s) = n + s/d, with d=q by default."""
    if d is None:
        d = q
    return Fraction(n, 1) + Fraction(s, d)

def dot_product(w, x):
    return sum(wi * xi for wi, xi in zip(w, x))

Ce = X(q,       +1) * Y(q**2)       # 13 * 31 = 403
CG = X(q_sharp, -1) * Y(q_sharp)    # 23 * 15 = 345

# Common electron/proton precursor.
psi_Gp = Fraction(Ce - Y(0), X(q))  # 67/2

kappa_e  = K(0)
kappa_p  = K(1) / X(q)
kappa_n  = K(1) * X(q)
kappa_mu = K(1) / X(q**2)

# Electron
psi_e_star = Fraction(X(q), (psi_Gp - Fraction(1, P(1))))
w_e0       = [Ce * Y(q**2), Y(q)**2]
w_e        = [Ce * Y(q**2), Y(q)**2, psi_e_star]
M_e0       = [1, -1]
M_e        = [1, -1, -q_sharp]
psi_e0     = kappa_e * dot_product(M_e0, w_e0)
psi_e      = kappa_e * dot_product(M_e , w_e)

# Proton G1
psi_Gp_hat = CG + q - Fraction(1, psi_Gp)
psi_p_star = Fraction(q**3, psi_Gp_hat)
w_p0       = [Ce * X(q,1), Y(q)**2]
w_p        = [Ce * X(q,1), Y(q)**2, psi_p_star]
M_p0       = [1, 1]
M_p        = [1, 1, q]
psi_p0     = kappa_p * dot_product(M_p0, w_p0)
psi_p      = kappa_p * dot_product(M_p , w_p)

# Neutron
det_ratio_n = Fraction(P(q) - Fraction(1, q_sharp), P(q) + 1)
psi_n_star  = Fraction(det_ratio_n, q_sharp**4)
w_n0        = [Ce, q**2]
w_n         = [Ce, q**2, psi_n_star]
M_n0        = [1, 1]
M_n         = [1, 1, -q_sharp]
psi_n0      = kappa_n * dot_product(M_n0, w_n0)
psi_n       = kappa_n * dot_product(M_n , w_n)

# Muon
w_mu0       = [Ce * X(q,1), Y(q)**2]
M_mu0       = [1, 1]
psi_mu0     = kappa_mu * dot_product(M_mu0, w_mu0)
psi_mu_star = q**4 * K(q) / Y(q)**2 * (psi_e0 - Y(q)) / psi_p0
w_mu        = [Ce * X(q,1), Y(q)**2, psi_mu_star]
M_mu        = [1, 1, -q]
psi_mu      = kappa_mu * dot_product(M_mu, w_mu)

# Tau
psi_tau = Fraction(662, 1)

# Observable maps.
alpha_inv =        4 * math.pi * B_alpha * (1 + 1 / psi_e)
mp_me     =          alpha_inv * A_d     * (1 - 1 / psi_p)
mn_me     =          alpha_inv * A_d     * (1 - 1 / psi_n)
mmu_me    = K(1) * 4 * math.pi * B_alpha * (1 + 1 / psi_mu)
mtau_mmu  = K(1, 4, -1)        * A_tau   * (1 + 1 / psi_tau)
mtau_me   = mtau_mmu * mmu_me
alpha     = alpha_inv**-1

# Electron mass-energy normalization.
# Version 1.0 product-map form is retained.
x_me = [
    P(1) * P(q) * P(q**2), # 6 * 28 * 496
           P(q) * psi_p0,  #     28 * 661
           P(q),           #     28
]
psi_me      = dot_product([q, Fraction(1, q), -1], x_me)
psi_me_star = (psi_me - psi_e0 / q_sharp) / X(q)

# Version 1.1 exact closure checks.
psi_me_from_n  = q * X(q) * psi_n0 + q * P2 + q
psi_Gp_from_en = (psi_n0 - psi_e0 * Y(q) / P1) / q

assert psi_Gp == psi_Gp_from_en == Fraction(67, 2)
assert psi_e_star == Fraction(9, 25)
assert psi_p_star == Fraction(536, 23247)
assert psi_me == psi_me_from_n == 175882
assert psi_me_star == 14484

c_km   = Fraction(c, 10**3)
me_ev  = c_km ** 2 / (psi_me * (1 + psi_me_star**-2))
me_mev = me_ev * 10**-6  # MeV
me_gev = me_ev * 10**-9  # GeV


# =========================================================
# Gravity — Paper 3 v1.1 (electromagnetic baseline)
# =========================================================

# The same direct gravity index is used for both charged sectors.
psi_g = q_sharp * (CG + P2 + P1 + Fraction(q_sharp, P2 + q_sharp))
psi_g0 = q**2 * CG + q_sharp * P2 + q
psi_g_star = psi_g0 - 1 / psi_Gp_hat

# Recompute the charged inputs at Decimal precision for gravity only.
# The earlier float-valued electromagnetic variables remain unchanged.
gravity_pi = Decimal("3.14159265358979323846264338327950288419716939937510")
gravity_h = Decimal("6.62607015e-34")

def gravity_decimal(x: Fraction) -> Decimal:
    return Decimal(x.numerator) / Decimal(x.denominator)

with localcontext() as gravity_ctx:
    gravity_ctx.prec = 56
    alpha_ele_inv = (4 * gravity_pi * gravity_decimal(B_alpha)
                     * gravity_decimal(1 + 1 / psi_e))
    mp_me_ele = alpha_ele_inv * gravity_decimal(A_d * (1 - 1 / psi_p))

def gravity_values(alpha_inv_g: Decimal, mu: Decimal, z: Fraction):
    """Common Gravity v1.1 formulas in SI; no observed values are used."""
    with localcontext() as gravity_ctx:
        gravity_ctx.prec = 56
        alpha_g = 1 / alpha_inv_g
        root = 4 * alpha_g / (gravity_pi * gravity_decimal(psi_g))
        G_g = root**2
        z_dec = gravity_decimal(z)
        r = gravity_decimal(z / (1 + z)).sqrt()
        mpl = (gravity_h / (2 * gravity_pi) * c / G_g).sqrt()
        gp = alpha_g**24 * mu**4 / (1 + 1 / z_dec)
        ge = alpha_g**24 * mu**2 / (1 + 1 / z_dec)
        mp = mpl * alpha_g**12 * mu**2 * r
        me = mpl * alpha_g**12 * mu * r
        rydberg = me * alpha_g**2 * c / (2 * gravity_h)
        return root, G_g, gp, ge, mpl, mp, me, rydberg

gravity_ele = gravity_values(alpha_ele_inv, mp_me_ele, psi_g_star)
sqrt_G, G, alpha_Gp, alpha_Ge, M_Pl, M_P, M_E, R_inf = gravity_ele

def print_gravity(label, alpha_inv_g, mu, z, values):
    print(label)
    print("-" * len(label))
    print(f"alpha^-1           = {alpha_inv_g:>20.15f}")
    print(f"m_p / m_e          = {mu:>20.15f}")
    print(f"Psi_G              = {psi_g}")
    print(f"Psi_G*             = {z}")
    # Avoid conversion of Decimal results to binary float.
    rows = [
        ("sqrt(G)", values[0], ""),
        ("G", values[1], "m^3 kg^-1 s^-2"),
        ("alpha_Gp", values[2], ""),
        ("alpha_Ge", values[3], ""),
        ("M_Pl", values[4], "kg"),
        ("M_P", values[5], "kg"),
        ("M_E", values[6], "kg"),
    ]
    for name, value, unit in rows:
        print(f"{name:<18} = {value:>24.16e} {unit}")
    print(f"{'R_inf':<18} = {values[7]:>24.8f} m^-1")


# =========================================================
# Quark masses
# =========================================================

h_q = Fraction(1, 40)  # Quark v1.0: response transfer t -> u (0 for baseline).
E_q = {"u": 1 + h_q, "d": Fraction(1), "c": Fraction(1),
       "s": Fraction(1), "t": 1 - h_q, "b": Fraction(1)}

K_q = {
    "u":     E_q["u"] / (2 * R),
    "d":     E_q["d"] /  2,
    "c": 1 + E_q["c"] /  2,
    "s": 1 - E_q["s"] /  4,
    "t": 2 + E_q["t"] / (2 * R),
    "b": 2 + E_q["b"] /  2,
}

m_u = me_mev * K_q["u"] * B_q
m_d = me_mev * K_q["d"] * B_q
m_c = me_mev * K_q["c"] * B_q * A_u
m_s = me_mev * K_q["s"] * B_q * A_d
m_t = me_gev * K_q["t"] * B_q * A_u**2
m_b = me_gev * K_q["b"] * B_q * A_d**2


# Cross-sector coefficient inheritance
K_c = K_q["c"]
K_s = K_q["s"]

# =========================================================
# Charged-lepton coefficient inheritance
# =========================================================

K_c = K_q["c"]
K_s = K_q["s"]

assert K_c == K(1)
assert K_s == K(1, 4, -1)


# =========================================================
# Neutrino masses
# =========================================================

B_nu = 12 * S * alpha2_transfer(alpha, 2, 0)

phi_nu = (
    1,
    1 / (3 * R**2),
    1 / R,
)

# Dimensionless mass ratios m_nu,n / m_e for n = 0, 1, 2.
nu_mass_ratios = tuple(
    B_nu * (n + phi_nu[n])
    for n in range(3)
)

# Absolute neutrino masses in eV.
m_nu1_ev, m_nu2_ev, m_nu3_ev = tuple(
    ratio * me_ev
    for ratio in nu_mass_ratios
)

dm21 = m_nu2_ev**2 - m_nu1_ev**2
dm31 = m_nu3_ev**2 - m_nu1_ev**2
dm32 = m_nu3_ev**2 - m_nu2_ev**2
sum_mnu = m_nu1_ev + m_nu2_ev + m_nu3_ev


# =========================================================
# Weak-Boson Masses v1.0 (electromagnetic input)
# =========================================================

# The common CODATA 2022 electron mass is the energy-unit conversion
# input of the w paper. Neither calculation uses the observed alpha.
w_me_ev = Decimal("0.51099895069") * 10**6

# Exact common structural indices of w v1.0.
C_H = X(q_sharp, -1) * Y(q**2)
Psi_v = q_sharp**2 * C_H - 2*q_sharp - Fraction(1, q_sharp)
w_T = q**4 + Fraction(q, q_sharp*q**4)
w_A = q**2 * Y(q) - 1
w_N = w_A + w_T/w_A
w_F = w_N/(w_N-1)
epsilon_W = 1/(C_H*w_T)

def weak_boson_values(alpha_inv_w: Decimal):
    """Common w v1.0 formulas for both inverse-coupling inputs."""
    with localcontext() as w_ctx:
        w_ctx.prec = 56
        # Reuse the high-precision pi and rational conversion defined above.
        alpha_w = 1/alpha_inv_w
        R_w = gravity_decimal(R)
        me_w_gev = w_me_ev * Decimal("1e-9")
        base = Decimal(X(q, +1)) * alpha_inv_w**2
        mh_ratio = base + C_H
        v_ratio = q*base - gravity_decimal(Psi_v)
        mh = mh_ratio*me_w_gev
        vev = v_ratio*me_w_gev
        yukawa = Decimal(q).sqrt()/v_ratio
        mw_ratio = v_ratio/(Decimal(q).sqrt()*R_w) * (
            1 + gravity_decimal(epsilon_W)
        )
        mw = mw_ratio*me_w_gev
        s2 = gravity_pi*alpha_w*gravity_decimal(q*R**2*w_F)
        cw = (1-s2).sqrt()
        mz = mw/cw
        return base, mh_ratio, v_ratio, mh, vev, yukawa, s2, cw, mw_ratio, mw, mz

weak_ele = weak_boson_values(alpha_ele_inv)
(B_H, mH_over_me, v_over_me, mH_GeV, v_GeV, ye,
 sin2_thetaW, cos_thetaW, mW_over_me, mW_GeV, mZ_GeV) = weak_ele

def print_weak_boson(label, alpha_inv_w, values):
    print(label)
    print("-" * len(label))
    print(f"alpha^-1          = {alpha_inv_w:>20.15f}")
    rows = [
        ("B_H", values[0], "", ".12f"),
        ("m_H / m_e", values[1], "", ".15f"),
        ("v / m_e", values[2], "", ".15f"),
        ("m_H", values[3], "GeV", ".15f"),
        ("v", values[4], "GeV", ".15f"),
        ("y_e", values[5], "", ".15e"),
        ("sin^2(theta_W)", values[6], "", ".15f"),
        ("m_W / m_e", values[8], "", ".15f"),
        ("m_W", values[9], "GeV", ".15f"),
        ("m_Z", values[10], "GeV", ".15f"),
    ]
    # Keep Decimal precision rather than using the float-valued table helper.
    for name, value, unit, fmt in rows:
        print(f"{name:<18} = {value:{fmt}} {unit}")

def print_weak_indices():
    print("Weak-Boson Masses v1.0 - common structural indices")
    print("-------------------------------------------------")
    print(f"m_e c^2 (common CODATA input) = {w_me_ev/10**6:.11f} MeV")
    for name, value in (
        ("C_H", C_H), ("Psi_v", Psi_v), ("T", w_T), ("A", w_A),
        ("N", w_N), ("F", w_F), ("epsilon_W", epsilon_W),
    ):
        print(f"{name:<18} = {value}")
    print()


# =========================================================
# Cosmological and Local Kinematic Scales
# =========================================================

omega_st = 4 * math.pi * B_alpha / psi_e
H_st     = 100 * (omega_st / Omega_b)**0.5  # km/s/Mpc

Mpc_m    = (AU_M * 60**2 / (math.pi / 180.0)) * 10**6
H_st_si  = H_st * 10**3 / Mpc_m

H_ladder_st = (R / 2) * H_st
T_alpha_st  = B_alpha * H_st_si**-1
a_st        = 2 * c * T_alpha_st**-1

c_closure = Fraction(1, 2) * a_st * B_alpha     * H_st_si**-1
v_LS_st   = Fraction(1, 8) * a_st * B_alpha**-1 * H_st_si**-1


# =========================================================
# Fano response geometry — SNR v1.1 (independent of Paper 2)
# =========================================================

# Selected flag covariance and complementary-rank ratios.
snr_f = Y(q)*q_sharp
snr_r, snr_s = q_sharp**2, Y(q**2)  # Fano kernel: 9 rank-one, 31 nonzero.
snr_L = (snr_r-1)*(snr_s-1)*snr_r*snr_s
snr_KD = Fraction(snr_L, (snr_r-1)*snr_s)-1
snr_KE = Fraction(snr_L, snr_r)-1

snr_rank_plus, snr_rank_minus = (snr_f+1)//2, (snr_f-1)//2
snr_odd_dim = 2*snr_rank_plus*snr_rank_minus
snr_response_dim = snr_odd_dim+Y(q)**2
snr_weight = Fraction(snr_f, P(q))
snr_H0 = (snr_response_dim-1+snr_weight)**2/(snr_response_dim-1+snr_weight**2)

# Exact independent reconstruction of the mass indices.
snr_psi_p0 = (q_sharp*snr_f**2-1)//2
snr_d, snr_c = Y(q)-1, snr_f-1-2*(Y(q)-1)
snr_psi_e0 = 4*snr_d*((2*snr_d+1)*(snr_f-1)-Fraction(snr_d,snr_c))
snr_psi_me = q*P1*P2*P3+Fraction(P2,2)*snr_psi_p0-P2
snr_psi_me_star = (snr_psi_me-snr_psi_e0/q_sharp)/X(q)
snr_den = snr_psi_me-X(q)*snr_psi_me_star
snr_psi_p = snr_psi_p0 + X(q)*(1-1/snr_H0)/snr_den
snr_kappa = 1+1/snr_psi_p-1/snr_KE
snr_Bc = A_d*(1-1/snr_psi_p)
snr_energy = Fraction(c,1000)**2/(snr_psi_me*(1+snr_psi_me_star**-2))/10**6

# Vacancy-model dimensions and the Part IV coefficient map.
snr_t, snr_u = Y(q), q
snr_N_plus = snr_t**2+snr_u**2
snr_N_minus = snr_t*(snr_u-1)+snr_u*(snr_t-1)
snr_Cp = I(X(q)**2, 1)
snr_Ctau = I(math.comb(X(q,-1)**2, 2)-q, 1)
snr_g = Fraction(Y(q), X(q_sharp,1))
snr_Kmu = X(q,1)**2+snr_g

def snr_decimal(value: Fraction) -> Decimal:
    return Decimal(value.numerator)/Decimal(value.denominator)

def snr_atan(x: Decimal) -> Decimal:
    """Small-argument arctangent series used in the SNR paper."""
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(110))

# The angular law and scalar root are model prescriptions. Local
# Decimal precision keeps the existing seven sectors unchanged.
with localcontext() as snr_ctx:
    snr_ctx.prec = 85
    snr_pi = 16*snr_atan(Decimal(1)/5)-4*snr_atan(Decimal(1)/239)
    snr_theta53 = snr_atan(2*snr_pi/snr_N_plus)
    snr_theta19 = snr_atan(2*snr_pi/snr_N_minus)
    snr_U = snr_decimal(snr_Cp)/snr_theta53
    snr_B, snr_k = snr_decimal(snr_Bc), snr_decimal(snr_kappa)

    def snr_residual(x):
        f = (3*snr_k-2)/4+3/(4*x)-2*snr_B/x**2-x/(4*(1+snr_k*x))
        return x/snr_U+f**2-1

    snr_lo, snr_hi = snr_U/2, snr_U
    assert snr_residual(snr_lo) < 0 < snr_residual(snr_hi)
    for _ in range(265):
        snr_mid = (snr_lo+snr_hi)/2
        if snr_residual(snr_mid) < 0:
            snr_lo = snr_mid
        else:
            snr_hi = snr_mid
    snr_mp_me = (snr_lo+snr_hi)/2
    snr_mn_me = snr_k*snr_mp_me
    snr_alpha_inv = snr_mp_me/snr_B
    snr_mmu_me = Decimal(3)/2*snr_alpha_inv*snr_decimal(1+1/snr_Kmu)
    snr_mtau_me = snr_decimal(snr_Ctau)*snr_theta19
    snr_mtau_mmu = snr_mtau_me/snr_mmu_me
    snr_me_mev = snr_decimal(snr_energy)
    assert abs(snr_residual(snr_mp_me)) < Decimal("1e-78")


# =========================================================
# Gravity — Paper 3 v1.1 (SNR extension)
# =========================================================

# Shared mass correction: D = 2/(Psi_p - Psi_p0).
snr_D_gravity = q / (snr_psi_p - snr_psi_p0)
snr_psi_g_star = psi_g0 - 1 / snr_D_gravity

# Reuse the SNR charged-sector solution and the common gravity equations.
gravity_snr = gravity_values(snr_alpha_inv, snr_mp_me, snr_psi_g_star)
(snr_sqrt_G, snr_G, snr_alpha_Gp, snr_alpha_Ge,
 snr_M_Pl, snr_M_P, snr_M_E, snr_R_inf) = gravity_snr


# =========================================================
# Weak-Boson Masses v1.0 (SNR input)
# =========================================================

# The SNR solution changes alpha only; retain the same electron mass.
weak_snr = weak_boson_values(snr_alpha_inv)
(snr_B_H, snr_mH_over_me, snr_v_over_me, snr_mH_GeV, snr_v_GeV, snr_ye,
 snr_sin2_thetaW, snr_cos_thetaW, snr_mW_over_me, snr_mW_GeV, snr_mZ_GeV) = weak_snr


# =========================================================
# Output
# =========================================================

def main() -> None:
    print("Zero Parameter Structure - Minimal End-to-End Example")
    print("=====================================================")
    print(f"q       = {q}")
    print(f"q_sharp = {q_sharp}")
    print(f"P1,P2,P3= {P1},{P2},{P3}")
    print(f"R       = {float(R):15.12f} = {R}")
    print(f"S       = {float(S):15.12f} = {S}")
    print(f"q/S     = {float(Fraction(q, 1) / S):15.12f} = {Fraction(q, 1) / S}")
    print(f"P_MIN   = {P_MIN}")
    print(f"P_MAX   = {P_MAX}")
    print(f"P_MID   = {P_MID}")
    print(f"B_alpha = {float(B_alpha):15.12f} = {B_alpha}")
    print(f"B_q     = {float(B_q):15.12f} = {B_q}")
    print(f"A_d     = {float(A_d):15.12f} = {A_d}")
    print(f"A_tau   = {float(A_tau):15.12f} = {A_tau}")
    print(f"A_u     = {A_u:15.12f}")
    print()

    print("Cosmology - finite L1 selection")
    print("-------------------------------")
    print(f"{'Candidate':<10}{'T':>8}{'sqrt(Zc)':>12}")
    print("-" * 30)
    for label, n, T, _, _, root in cosmology_candidates:
        root_text = "-" if root is None else str(root)
        print(f"{label + '(' + str(n) + ')':<10}{str(T):>8}{root_text:>12}")
    print()
    print("8 -> 2 survivors:")
    print("  R(q)   = R(2) = 13/6   with sqrt(Zc) = 12/13")
    print("  S(q^2) = S(4) = 31/24  with sqrt(Zc) = 36/31")
    print()
    print("R(q) density realization used downstream")
    print("-----------------------------------------")
    print(f"Omega_L  = {float(Omega_L):.12f} = {Omega_L}")
    print(f"Omega_m  = {float(Omega_m):.12f} = {Omega_m}")
    print(f"Omega_dm = {float(Omega_dm):.12f} = {Omega_dm}")
    print(f"Omega_b  = {float(Omega_b):.12f} = {Omega_b}")
    print()

    print("Electromagnetic coupling and mass hierarchy")
    print("--------------------------------------------")
    print_rows([
        ("Psi_Gp", psi_Gp, "", ".12f"),
        ("Psi_e*", psi_e_star, "", ".12f"),
        ("Psi_p*", psi_p_star, "", ".12f"),
        ("Psi_e", psi_e, "", ".12f"),
        ("Psi_p", psi_p, "", ".12f"),
        ("Psi_n", psi_n, "", ".12f"),
        ("alpha^-1", alpha_inv, "", ".12f"),
        ("alpha", alpha, "", ".12e"),
        ("m_p / m_e", mp_me, "", ".12f"),
        ("m_n / m_e", mn_me, "", ".12f"),
        ("Psi_me*", psi_me_star, "", ".12f"),
        ("Psi_me", psi_me, "", ".12f"),
        ("Psi_Gp[e-n]", psi_Gp_from_en, "", ".12f"),
        ("m_e c^2", me_ev, "eV", ".9f"),
        ("m_e c^2", me_mev, "MeV", ".15f"),
        ("m_e c^2", me_gev, "GeV", ".14e"),
    ])
    print()

    print_gravity(
        "Gravity v1.1 - Electromagnetic input (alpha_ele^-1)",
        alpha_ele_inv, mp_me_ele, psi_g_star, gravity_ele,
    )
    print()

    print("Quark masses v1.0")
    print("-----------------")
    print("E_q = " + ", ".join(f"{q}: {e}" for q, e in E_q.items()))
    print_rows([
        ("m_u", m_u, "MeV", ".12f"),
        ("m_d", m_d, "MeV", ".12f"),
        ("m_c", m_c, "MeV", ".12f"),
        ("m_s", m_s, "MeV", ".12f"),
        ("m_t", m_t, "GeV", ".12f"),
        ("m_b", m_b, "GeV", ".12f"),
    ])
    print()

    print("Charged-lepton mass hierarchy")
    print("--------------------------------")
    print(f"K_c                = {float(K_c):20.12f} = {K_c}")
    print(f"K_s                = {float(K_s):20.12f} = {K_s}")
    print_rows([
        ("Psi_mu", psi_mu, "", ".12f"),
        ("Psi_tau", psi_tau, "", ".12f"),
        ("m_mu / m_e", mmu_me, "", ".12f"),
        ("m_tau / m_mu", mtau_mmu, "", ".12f"),
        ("m_tau / m_e", mtau_me, "", ".12f"),
    ])
    print()

    print("Neutrino masses")
    print("----------------")
    print_rows([
        ("m1 / m_e", nu_mass_ratios[0], "", ".12e"),
        ("m2 / m_e", nu_mass_ratios[1], "", ".12e"),
        ("m3 / m_e", nu_mass_ratios[2], "", ".12e"),
        ("m1 c^2", m_nu1_ev, "eV", ".12f"),
        ("m2 c^2", m_nu2_ev, "eV", ".12f"),
        ("m3 c^2", m_nu3_ev, "eV", ".12f"),
        ("Sum m_nu", sum_mnu, "eV", ".12f"),
        ("Delta m21^2", dm21, "eV^2", ".12e"),
        ("Delta m31^2", dm31, "eV^2", ".12e"),
        ("Delta m32^2", dm32, "eV^2", ".12e"),
    ])
    print()

    print_weak_indices()
    print_weak_boson(
        "Weak-Boson Masses v1.0 - Electromagnetic input (alpha_ele^-1)",
        alpha_ele_inv, weak_ele,
    )
    print()

    print("Cosmological and Local Kinematic Scales")
    print("----------------------------------------------")
    print_rows([
        ("omega_st", omega_st, "", ".12f"),
        ("H_st", H_st, "km/s/Mpc", ".12f"),
        ("H_ladder_st", H_ladder_st, "km/s/Mpc", ".12f"),
        ("T_alpha_st", T_alpha_st, "s", ".12e"),
        ("a_st", a_st, "m/s^2", ".12e"),
        ("c_closure", c_closure / 1000, "km/s", ".3f"),
        ("v_LS_st", v_LS_st / 1000, "km/s", ".3f"),
    ])
    print()

    print("Fano response geometry (SNR v1.1)")
    print("---------------------------------")
    print(f"Flags               = {snr_f}")
    print(f"K(D), K(E)          = {snr_KD}, {snr_KE}")
    print(f"N_+, N_-            = {snr_N_plus}, {snr_N_minus}")
    print(f"H0                  = {snr_H0}")
    print(f"Psi_p (SNR)         = {snr_psi_p}")
    print(f"C_p                 = {snr_Cp}")
    print(f"C_tau               = {snr_Ctau}")
    print(f"K_mu                = {snr_Kmu}")
    # Do not convert the high-precision Decimal values to float.
    for label, value, unit in [
        ("theta53", snr_theta53, "rad"),
        ("theta19", snr_theta19, "rad"),
        ("alpha^-1", snr_alpha_inv, ""),
        ("m_p / m_e", snr_mp_me, ""),
        ("m_n / m_e", snr_mn_me, ""),
        ("m_mu / m_e", snr_mmu_me, ""),
        ("m_tau / m_e", snr_mtau_me, ""),
        ("m_n / m_p", snr_k, ""),
        ("m_tau / m_mu", snr_mtau_mmu, ""),
        ("m_e c^2", snr_me_mev, "MeV"),
    ]:
        print(f"{label:<18} = {value:>20.15f} {unit:<8}")
    print()

    print_gravity(
        "Gravity v1.1 - SNR input (alpha_snr^-1)",
        snr_alpha_inv, snr_mp_me, snr_psi_g_star, gravity_snr,
    )
    print()

    print_weak_boson(
        "Weak-Boson Masses v1.0 - SNR input (alpha_snr^-1)",
        snr_alpha_inv, weak_snr,
    )
    print()
    print("Shift from electromagnetic input to SNR input (fixed m_e)")
    print("--------------------------------------------------------")
    with localcontext() as w_ctx:
        w_ctx.prec = 56
        for name, a, b in (
            ("m_H", mH_GeV, snr_mH_GeV), ("v", v_GeV, snr_v_GeV),
            ("m_W", mW_GeV, snr_mW_GeV), ("m_Z", mZ_GeV, snr_mZ_GeV),
        ):
            print(f"{name:<14} = {(b-a)*10**9:+.9f} eV")
    print()

    print("Note")
    print("----")
    print("Each section is arranged for later conversion into a Jupyter cell.")
    print("For full theory-vs-observation comparisons, run the paper scripts.")


if __name__ == "__main__":
    main()
