"""
Zero Parameter Structure — SNR Fano Response Geometry Execution

Version 1.1

Fixed structural prescriptions. Observations enter only in the comparison.
"""

from decimal import Decimal, localcontext
from fractions import Fraction

from core.structural_constants import StructuralConstants, q, q_sharp
from core.structural_fano_response import (
    compute_fano_geometry, compute_fano_indices, compute_fano_theory,
    fraction_to_decimal,
)
from observed_data.observed_data_codata import OBSERVED, ObservedValue


# =========================================================
# Reporting helpers (Paper 2 convention)
# =========================================================

def format_fraction(x: Fraction) -> str:
    if x.denominator == 1:
        return str(x.numerator)
    return f"{x.numerator}/{x.denominator}"


def absolute_diff(theory: Decimal, obs: Decimal) -> Decimal:
    return Decimal(theory) - Decimal(obs)


def relative_diff_percent(theory: Decimal, obs: Decimal) -> Decimal:
    if Decimal(obs) == 0:
        raise ValueError("reference value must be nonzero")
    return Decimal(100) * (Decimal(theory) - Decimal(obs)) / Decimal(obs)


def sigma_diff(theory: Decimal, obs: ObservedValue) -> Decimal | None:
    if obs.uncertainty is None or obs.uncertainty == 0:
        return None
    # Convert through the decimal representation, not the binary float.
    return (theory - Decimal(str(obs.value))) / Decimal(str(obs.uncertainty))


def print_comparison(label: str, theory: Decimal, obs: ObservedValue) -> None:
    ref = Decimal(str(obs.value))
    print(label)
    print(f"  theory      = {theory:.18f}")
    print(f"  observation = {ref:.12f}")
    if obs.uncertainty is not None:
        print(f"  uncertainty = {Decimal(str(obs.uncertainty)):.12f}")
    print(f"  abs diff    = {absolute_diff(theory, ref):+.9e}")
    print(f"  rel diff    = {relative_diff_percent(theory, ref):+.16f} %")
    sigma = sigma_diff(theory, obs)
    if sigma is not None:
        print(f"  sigma       = {sigma:+.6f}")
    print()


# =========================================================
# Main
# =========================================================

def main() -> None:
    constants = StructuralConstants()
    geometry = compute_fano_geometry()
    indices = compute_fano_indices(constants, geometry)
    theory = compute_fano_theory(geometry, indices)

    # Direct CODATA 2022 ratio from the SNR paper. The existing shared
    # data file does not contain it; do not replace it by a quotient of
    # the two separately rounded nucleon/electron reference values.
    neutron_proton_obs = OBSERVED.get(
        "neutron_proton_ratio",
        ObservedValue(
            name="m_n / m_p",
            value=1.00137841946,
            uncertainty=4.0e-10,
            note="CODATA 2022 direct ratio (SNR v1.1)",
        ),
    )

    with localcontext() as context:
        context.prec = 85
        print("Structural Origin of Fano Response Geometry")
        print("SNR — Version 1.1")
        print("===============================================================")
        print(f"q       = {q}")
        print(f"q_#     = {q_sharp}")
        print(f"R(q)    = {format_fraction(constants.R)} = {fraction_to_decimal(constants.R):.12f}")
        print(f"S(q^2)  = {format_fraction(constants.S)} = {fraction_to_decimal(constants.S):.12f}")
        print()

        print("Binary geometry and covariance")
        print("------------------------------")
        print(f"Flags                  = {geometry.flag_count}")
        print(f"Kernel rank (0, 1, 2)  = {geometry.kernel_rank_counts}")
        print(f"Projection ambient dim = {geometry.ambient_dim}")
        print(f"Rank D / E             = {geometry.rank_d} / {geometry.rank_e}")
        print(f"K(D), K(E)             = {geometry.ratio_d}, {geometry.ratio_e}")
        print(f"Signed flag ranks      = {geometry.positive_rank}, {geometry.negative_rank}")
        print(f"Odd response dim       = {geometry.odd_dim}")
        print(f"Response dim           = {geometry.response_dim}")
        print(f"Reduced covariance mode = {geometry.reduced_weight}")
        print(f"H0                     = {format_fraction(geometry.H0)} = {fraction_to_decimal(geometry.H0):.18f}")
        print(f"N_+, N_-               = {geometry.n_plus}, {geometry.n_minus}")
        print()

        print("Version 1.1 structural indices")
        print("------------------------------")
        for label, value in [
            ("Psi_p0", indices.psi_p0), ("Psi_e0", indices.psi_e0),
            ("Psi_me", indices.psi_me), ("Psi_me*", indices.psi_me_star),
            ("Denominator", indices.denominator), ("Psi_p", indices.psi_p),
            ("kappa", indices.kappa), ("B_c", indices.B_c),
            ("C_p", indices.C_p), ("C_tau", indices.C_tau),
            ("g_triangle", indices.g_triangle), ("K_mu", indices.K_mu),
        ]:
            print(f"{label:<14} = {format_fraction(value)}")
        print(f"theta53 (rad)  = {theory.theta53:.18f}")
        print(f"theta19 (rad)  = {theory.theta19:.18f}")
        print(f"U              = {theory.upper:.18f}")
        print(f"Root residual  = {theory.root_residual:.3e}")
        print()

        main_values = [
            ("alpha^-1", theory.alpha_inv, OBSERVED["alpha_inv"]),
            ("m_p / m_e", theory.proton_ratio, OBSERVED["proton_ratio"]),
            ("m_n / m_e", theory.neutron_ratio, OBSERVED["neutron_ratio"]),
            ("m_mu / m_e", theory.muon_ratio, OBSERVED["muon_ratio"]),
            ("m_tau / m_e", theory.tau_from_e_ratio, OBSERVED["tau-electron_mass_ratio"]),
        ]

        print("Theoretical values")
        print("------------------")
        for label, value, _ in main_values:
            print(f"{label:<14} = {value:.18f}")
        print(f"m_n / m_p      = {theory.neutron_proton_ratio:.18f}")
        print(f"m_tau / m_mu   = {theory.tau_from_mu_ratio:.18f}")
        print(f"m_e c^2        = {theory.electron_energy_mev:.18f} MeV")
        print()

        print("Comparison with observation (CODATA 2022)")
        print("----------------------------------------")
        for label, value, obs in main_values:
            print_comparison(label, value, obs)

        print("Additional correlated / derived comparisons")
        print("-------------------------------------------")
        print_comparison("m_n / m_p", theory.neutron_proton_ratio, neutron_proton_obs)
        print_comparison("m_tau / m_mu", theory.tau_from_mu_ratio, OBSERVED["tau-muon_mass_ratio"])
        print_comparison("m_e c^2 (MeV)", theory.electron_energy_mev, OBSERVED["electron_rest_energy_mev"])
        print("These comparisons share inputs; they are not independent statistical tests.")
        print()

        me = theory.electron_energy_mev
        print("Derived masses")
        print("--------------")
        print(f"m_mu c^2      = {theory.muon_ratio*me:.18f} MeV")
        print(f"m_tau c^2     = {theory.tau_from_e_ratio*me:.18f} MeV")
        print(f"m_p c^2       = {theory.proton_ratio*me:.18f} MeV")
        print(f"m_n c^2       = {theory.neutron_ratio*me:.18f} MeV")
        print(f"m_e c^2       = {me:.18f} MeV")


if __name__ == "__main__":
    main()
