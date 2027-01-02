"""
Zero Parameter Structure

Copyright (c) 2026 Yasuo Tanaka
Licensed under the MIT License.

This work is presented as a translation of underlying physical structure.
No free parameters. No tuning. Only structure.
"""

from dataclasses import dataclass
from decimal import Decimal, getcontext
from fractions import Fraction

from core.structural_constants import StructuralConstants, q, q_sharp, X, Y

getcontext().prec = 56

PI = Decimal("3.1415926535897932384626433832795028841971693993751")


# =========================================================
# Helpers
# =========================================================

def fraction_to_decimal(value: Fraction) -> Decimal:
    """Convert an exact Fraction to a high-precision Decimal."""
    return Decimal(value.numerator) / Decimal(value.denominator)


# =========================================================
# Structural values
# =========================================================

@dataclass(frozen=True)
class HiggsElectroweakValues:
    alpha_inverse: Decimal
    alpha: Decimal
    electron_mass_ev: Decimal

    B_H: Decimal
    C_H: int
    psi_v: Fraction
    T: Fraction
    A: int
    N: Fraction
    F: Fraction
    epsilon_W: Fraction

    mH_over_me: Decimal
    v_over_me: Decimal
    mH_gev: Decimal
    v_gev: Decimal

    electron_yukawa: Decimal
    sin2_theta_w: Decimal
    cos_theta_w: Decimal

    mW_over_me: Decimal
    mW_gev: Decimal
    mZ_gev: Decimal


def compute_higgs_electroweak_values(
    constants: StructuralConstants,
    alpha_inv: Decimal,
    electron_mass_ev: Decimal,
) -> HiggsElectroweakValues:
    """Weak-Boson Masses v1.0: common formula for either charged-sector input.

    Pass the inverse coupling from the electromagnetic or SNR calculation.
    The electron mass is the common, explicit energy-unit conversion input.
    No observational reference is imported into this core.
    """
    if alpha_inv <= 0 or electron_mass_ev <= 0:
        raise ValueError("inverse coupling and electron mass must be positive")

    R = fraction_to_decimal(constants.R)
    alpha = 1 / alpha_inv
    me_gev = electron_mass_ev * Decimal("1e-9")

    # Common scalar scale and the exact structural corrections.
    C_H = X(q_sharp, -1) * Y(q**2)
    psi_v = q_sharp**2 * C_H - 2*q_sharp - Fraction(1, q_sharp)
    B_H = Decimal(X(q, +1)) * alpha_inv**2

    mH_over_me = B_H + C_H
    v_over_me = q * B_H - fraction_to_decimal(psi_v)

    mH_gev = mH_over_me * me_gev
    v_gev = v_over_me * me_gev
    electron_yukawa = Decimal(q).sqrt() / v_over_me

    # The charged correction and the weak-mixing multiplier share T.
    T = q**4 + Fraction(q, q_sharp*q**4)
    A = q**2 * Y(q) - 1
    N = A + T/A
    F = N/(N-1)
    epsilon_W = 1/(C_H*T)

    mW_over_me = v_over_me / (Decimal(q).sqrt()*R) * (
        1 + fraction_to_decimal(epsilon_W)
    )
    mW_gev = mW_over_me * me_gev
    sin2_theta_w = PI * alpha * fraction_to_decimal(q*constants.R**2*F)
    cos_theta_w = (1 - sin2_theta_w).sqrt()
    mZ_gev = mW_gev / cos_theta_w

    return HiggsElectroweakValues(
        alpha_inverse=alpha_inv,
        alpha=alpha,
        electron_mass_ev=electron_mass_ev,
        B_H=B_H,
        C_H=C_H,
        psi_v=psi_v,
        T=T,
        A=A,
        N=N,
        F=F,
        epsilon_W=epsilon_W,
        mH_over_me=mH_over_me,
        v_over_me=v_over_me,
        mH_gev=mH_gev,
        v_gev=v_gev,
        electron_yukawa=electron_yukawa,
        sin2_theta_w=sin2_theta_w,
        cos_theta_w=cos_theta_w,
        mW_over_me=mW_over_me,
        mW_gev=mW_gev,
        mZ_gev=mZ_gev,
    )
