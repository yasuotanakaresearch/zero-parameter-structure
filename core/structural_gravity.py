"""
Zero Parameter Structure

Copyright (c) 2026 Yasuo Tanaka
Licensed under the MIT License.

This work is presented as a translation of underlying physical structure.
No free parameters. No tuning. Only structure.
"""

from dataclasses import dataclass
from fractions import Fraction
from decimal import Decimal, getcontext

from core.structural_constants import StructuralConstants, q, q_sharp, X, Y, P
from core.structural_electron import PsiValues, alpha_inverse, proton_mass_ratio
from core.structural_fano_response import FanoResponseIndices, FanoResponseTheory

getcontext().prec = 56

PI = Decimal("3.14159265358979323846264338327950288419716939937510")

# Exact SI definitions
C = Decimal("299792458")
h = Decimal("6.62607015e-34")

# hbar = h / (2π)
HBAR = h / (Decimal(2) * PI)


# =========================================================
# helpers
# =========================================================
def fraction_to_decimal(value: Fraction) -> Decimal:
    return Decimal(value.numerator) / Decimal(value.denominator)


# =========================================================
# Psi values
# =========================================================

@dataclass(frozen=True)
class PsiGravity:
    psi_g: Fraction
    psi_g_star: Fraction


def _compute_psi_gravity(denominator: Fraction) -> PsiGravity:
    """Gravity v1.1: common direct index and branch-specific mass correction."""
    C_G = X(q_sharp, -1) * Y(q_sharp)
    P1, P2 = P(1), P(q)

    psi_g = q_sharp * (C_G + P2 + P1 + Fraction(q_sharp, P2 + q_sharp))
    psi_g_0 = q**2 * C_G + q_sharp * P2 + q
    psi_g_star = psi_g_0 - 1 / denominator

    return PsiGravity(
        psi_g=psi_g,
        psi_g_star=psi_g_star,
    )


def compute_psi_gravity(constants: StructuralConstants, psi_ew: PsiValues) -> PsiGravity:
    """Electromagnetic baseline: D = C_G + q - 1/Psi_Gp."""
    return _compute_psi_gravity(psi_ew.psi_Gp_hat)


def compute_psi_gravity_snr(
    constants: StructuralConstants,
    indices: FanoResponseIndices,
) -> PsiGravity:
    """SNR extension: D = 2 / (Psi_p - Psi_p0)."""
    denominator = q / (indices.psi_p - indices.psi_p0)
    return _compute_psi_gravity(denominator)


# =========================================================
# Theory results
# =========================================================

@dataclass(frozen=True)
class GravityResult:
    sqrt_g: Decimal
    g_value: Decimal
    alpha_gp: Decimal
    alpha_ge: Decimal
    planck_mass: Decimal
    mp_value: Decimal
    me_value: Decimal
    rydberg_constant: Decimal | None = None

# =========================================================
# Structural formulas
# =========================================================

def sqrt_g(constants: StructuralConstants, psi: PsiGravity, alpha: Decimal) -> Decimal:
    """
    Compute the structural expression for sqrt(G).

    sqrt(Ghat_SI) = 4 * alpha / (π * Psi_G)
    G uses the SI numerical coefficient (1 kg, 1 m, 1 s).
    Equivalent to the previous S-weighted relation at fixed R and S.
    """
    psi_g_val = fraction_to_decimal(psi.psi_g)
    return 4 * alpha / (PI * psi_g_val)


def g_value(constants: StructuralConstants, psi: PsiGravity, alpha: Decimal) -> Decimal:
    """
    Compute the structural expression for G.

    G = (sqrt(G))^2
    """
    s = sqrt_g(constants, psi, alpha)
    return s * s


def alpha_gp(mp_over_me: Decimal, psi: PsiGravity, alpha: Decimal) -> Decimal:
    """
    Compute the proton-side gravitational coupling.

    alpha_Gp = alpha^24 * (m_p / m_e)^4 / (1 + 1/Psi_g_star)
    """
    psi_g_star = fraction_to_decimal(psi.psi_g_star)
    return (alpha**24) * (mp_over_me**4) / (1 + 1 / psi_g_star)


def alpha_ge(mp_over_me: Decimal, psi: PsiGravity, alpha: Decimal) -> Decimal:
    """
    Compute the electron-side gravitational coupling.

    alpha_Ge = alpha^24 * (m_p / m_e)^2 / (1 + 1/Psi_g_star)
    """
    psi_g_star = fraction_to_decimal(psi.psi_g_star)
    return (alpha**24) * (mp_over_me**2) / (1 + 1 / psi_g_star)


# =========================================================
# Planck bridge
# =========================================================

def planck_mass(g_value: Decimal) -> Decimal:
    """
    Compute the Planck mass.

    M_Pl = sqrt(hbar * c / G)

    Interpretation
    --------------
    The Planck mass acts as a bridge between
    dimensionless structural hierarchy and
    observed SI mass scales.
    """
    return ((HBAR * C) / g_value).sqrt()


def mp_value(
    m_pl: Decimal,
    mp_over_me: Decimal,
    psi: PsiGravity,
    alpha: Decimal,
) -> Decimal:
    """
    Proton SI mass from the structural hierarchy.

    M_p = M_Pl * alpha^12 * (m_p / m_e)^2 * (1 + 1/Psi_g_star)^(-1/2)
    """
    g_correction = fraction_to_decimal(psi.psi_g_star / (1 + psi.psi_g_star)).sqrt()
    return (m_pl * (alpha ** 12) * (mp_over_me ** 2) * g_correction)


def me_value(
    m_pl: Decimal,
    mp_over_me: Decimal,
    psi: PsiGravity,
    alpha: Decimal,
) -> Decimal:
    """
    Electron SI mass from the structural hierarchy.

    M_e = M_Pl * alpha^12 * (m_p / m_e) * (1 + 1/Psi_g_star)^(-1/2)
    """
    g_correction = fraction_to_decimal(psi.psi_g_star / (1 + psi.psi_g_star)).sqrt()
    return (m_pl * (alpha ** 12) * mp_over_me * g_correction)


# =========================================================
# Main computation
# =========================================================

def rydberg_constant(me: Decimal, alpha: Decimal) -> Decimal:
    """R_inf = m_e * alpha^2 * c / (2h), in m^-1."""
    return me * alpha**2 * C / (2 * h)


def compute_gravity(
    constants: StructuralConstants,
    psi_electron: PsiValues,
) -> GravityResult:
    """Electromagnetic baseline; existing entry point retained."""
    alpha = 1 / alpha_inverse(constants, psi_electron)
    mp_over_me = proton_mass_ratio(constants, psi_electron)
    psi_gravity = compute_psi_gravity(constants, psi_electron)
    return _compute_gravity(constants, psi_gravity, alpha, mp_over_me)


def compute_gravity_snr(
    constants: StructuralConstants,
    indices: FanoResponseIndices,
    theory: FanoResponseTheory,
) -> GravityResult:
    """Gravity v1.1 with matched SNR charged inputs and mass correction."""
    alpha = 1 / theory.alpha_inv
    psi_gravity = compute_psi_gravity_snr(constants, indices)
    return _compute_gravity(constants, psi_gravity, alpha, theory.proton_ratio)


def _compute_gravity(
    constants: StructuralConstants,
    psi_gravity: PsiGravity,
    alpha: Decimal,
    mp_over_me: Decimal,
) -> GravityResult:
    g_sq = sqrt_g(constants, psi_gravity, alpha)
    g_val = g_sq ** 2

    alpha_gp_val = alpha_gp(mp_over_me, psi_gravity, alpha)
    alpha_ge_val = alpha_ge(mp_over_me, psi_gravity, alpha)

    m_pl = planck_mass(g_val)

    mp = mp_value(m_pl, mp_over_me, psi_gravity, alpha)
    me = me_value(m_pl, mp_over_me, psi_gravity, alpha)

    return GravityResult(
        sqrt_g=g_sq,
        g_value=g_val,
        alpha_gp=alpha_gp_val,
        alpha_ge=alpha_ge_val,
        planck_mass=m_pl,
        mp_value=mp,
        me_value=me,
        rydberg_constant=rydberg_constant(me, alpha),
    )

