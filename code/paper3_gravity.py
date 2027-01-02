"""
Zero Parameter Structure — Paper 3 Gravity Execution

No free parameters. No tuning. Only structure.
"""

from fractions import Fraction
from decimal import Decimal, getcontext

from core.structural_constants import StructuralConstants
from core.structural_electron import compute_psi_values, alpha_inverse, proton_mass_ratio
from core.structural_fano_response import (
    compute_fano_geometry, compute_fano_indices, compute_fano_theory,
)
from core.structural_gravity import (
    PsiGravity, GravityResult,
    compute_psi_gravity, compute_gravity,
    compute_psi_gravity_snr, compute_gravity_snr,
)
from observed_data.observed_data_codata import OBSERVED, ObservedValue

getcontext().prec = 56


# =========================================================
# Reporting helpers
# =========================================================

def fraction_to_decimal(value: Fraction) -> Decimal:
    return Decimal(value.numerator) / Decimal(value.denominator)


def format_fraction(x: Fraction) -> str:
    if x.denominator == 1:
        return str(x.numerator)
    return f"{x.numerator}/{x.denominator}"


def absolute_diff(theory: Decimal, obs: Decimal) -> Decimal:
    return Decimal(theory) - Decimal(str(obs))


def relative_diff_percent(theory: Decimal, obs: Decimal) -> Decimal:
    return Decimal(100) * (Decimal(theory) - Decimal(str(obs))) / Decimal(str(obs))


def sigma_diff(theory: Decimal, obs: ObservedValue) -> Decimal | None:
    if obs.uncertainty is None or obs.uncertainty == 0.0:
        return None
    return (Decimal(theory) - Decimal(str(obs.value))) / Decimal(str(obs.uncertainty))


def print_comparison(label: str, theory: Decimal, obs: ObservedValue) -> None:
    print(label)
    print(f"  theory      = {theory:.16e}")
    print(f"  observation = {Decimal(str(obs.value)):.16e}")
    if obs.uncertainty is not None:
        print(f"  uncertainty = {Decimal(str(obs.uncertainty)):.16e}")
    print(f"  abs diff    = {absolute_diff(theory, obs.value):+.12e}")
    print(f"  rel diff    = {relative_diff_percent(theory, obs.value):+.12f} %")
    sigma = sigma_diff(theory, obs)
    if sigma is not None:
        print(f"  sigma       = {sigma:+.6f}")
    print()


# =========================================================
# Main
# =========================================================

def print_gravity_branch(
    label: str,
    alpha_inv: Decimal,
    proton_ratio: Decimal,
    psi_g: PsiGravity,
    result: GravityResult,
) -> None:
    print(label)
    print("=" * len(label))
    print(f"alpha^-1 = {alpha_inv:.15f}")
    print(f"m_p/m_e  = {proton_ratio:.15f}")
    print()

    print("Psi values")
    print("----------")
    print(f"Psi_G  = {format_fraction(psi_g.psi_g):>7} = {fraction_to_decimal(psi_g.psi_g):.2f}")
    print(f"Psi_G* = {format_fraction(psi_g.psi_g_star):>7} = {fraction_to_decimal(psi_g.psi_g_star):.12f}")
    print()

    print("Theoretical values")
    print("------------------")
    print(f"alpha_Gp    = {result.alpha_gp:.16e}")
    print(f"alpha_Ge    = {result.alpha_ge:.16e}")
    print(f"sqrt(G)     = {result.sqrt_g:.16e}")
    print(f"G           = {result.g_value:.16e}")
    print(f"M_Pl        = {result.planck_mass:.16e} kg")
    print(f"M_P         = {result.mp_value:.16e} kg")
    print(f"M_E         = {result.me_value:.16e} kg")
    print(f"R_inf       = {result.rydberg_constant:.8f} m^-1")
    print()

    print("Comparison with observation (CODATA 2022)")
    print("---------------------------")
    print_comparison("G", result.g_value, OBSERVED["gravitational_constant"])
    print_comparison("M_Pl", result.planck_mass, OBSERVED["planck_mass"])
    print_comparison("M_P", result.mp_value, OBSERVED["proton_mass"])
    print_comparison("M_E", result.me_value, OBSERVED["electron_mass"])
    print_comparison("R_inf [m^-1]", result.rydberg_constant, OBSERVED["rydberg_constant"])


def main() -> None:
    constants = StructuralConstants()
    psi_electron = compute_psi_values(constants)
    geometry = compute_fano_geometry()
    indices = compute_fano_indices(constants, geometry)
    theory = compute_fano_theory(geometry, indices)

    print("Structural Gravity Relations: Theory vs Observation (v1.1)")
    print("===========================================================")
    print(f"R = {format_fraction(constants.R):>5} = {fraction_to_decimal(constants.R):.12f}")
    print(f"S = {format_fraction(constants.S):>5} = {fraction_to_decimal(constants.S):.12f}")
    print()

    print_gravity_branch(
        "Electromagnetic input (alpha_ele^-1, baseline)",
        alpha_inverse(constants, psi_electron),
        proton_mass_ratio(constants, psi_electron),
        compute_psi_gravity(constants, psi_electron),
        compute_gravity(constants, psi_electron),
    )
    print_gravity_branch(
        "SNR input (alpha_snr^-1, v1.1 extension)",
        theory.alpha_inv,
        theory.proton_ratio,
        compute_psi_gravity_snr(constants, indices),
        compute_gravity_snr(constants, indices, theory),
    )


if __name__ == "__main__":
    main()
