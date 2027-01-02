"""
Zero Parameter Structure - Paper 6 Execution

Structural Relations for Weak-Boson Masses v1.0

No free parameters. No tuning. Only structure.
"""

from decimal import Decimal, getcontext
from fractions import Fraction

from core.structural_constants import StructuralConstants
from core.structural_electron import alpha_inverse, compute_psi_values
from core.structural_fano_response import (
    compute_fano_geometry, compute_fano_indices, compute_fano_theory,
)
from core.structural_higgs_electroweak import (
    HiggsElectroweakValues,
    compute_higgs_electroweak_values,
)
from observed_data.observed_data_codata import OBSERVED
from observed_data.observed_data_pdg import ObservedValue, PDG_OBSERVED

getcontext().prec = 56


# =========================================================
# Reporting helpers
# =========================================================

def fraction_to_decimal(value: Fraction) -> Decimal:
    return Decimal(value.numerator) / Decimal(value.denominator)


def format_fraction(value: Fraction) -> str:
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def decimal_from_number(value: float | int | Decimal) -> Decimal:
    """Convert through str to avoid importing binary-float artifacts."""
    if isinstance(value, Decimal):
        return value
    return Decimal(str(value))


def absolute_diff(theory: Decimal, observed: float | Decimal) -> Decimal:
    return theory - decimal_from_number(observed)


def relative_diff_percent(
    theory: Decimal,
    observed: float | Decimal,
) -> Decimal:
    obs = decimal_from_number(observed)
    return Decimal(100) * (theory - obs) / obs


def sigma_diff(theory: Decimal, observed: ObservedValue) -> Decimal | None:
    if observed.uncertainty is None or observed.uncertainty == 0.0:
        return None

    return (
        theory - decimal_from_number(observed.value)
    ) / decimal_from_number(observed.uncertainty)


def print_comparison(
    label: str,
    theory: Decimal,
    observed: ObservedValue,
    digits: int = 12,
) -> None:
    unit = f" {observed.unit}" if observed.unit else ""
    sigma = sigma_diff(theory, observed)

    print(label)
    print(f"  structural  = {theory:.{digits}g}{unit}")
    print(f"  reference   = {decimal_from_number(observed.value):.{digits}g}{unit}")
    if observed.uncertainty is not None:
        print(f"  uncertainty = {decimal_from_number(observed.uncertainty):.{digits}g}{unit}")
    print(f"  abs diff    = {absolute_diff(theory, observed.value):+.9e}{unit}")
    print(
        "  rel diff    = "
        f"{relative_diff_percent(theory, observed.value):+.9f} %"
    )
    if sigma is not None:
        print(f"  sigma       = {sigma:+.6f}")
    print()


# =========================================================
# Main
# =========================================================

def electroweak_references() -> dict[str, ObservedValue]:
    """Derive the two reference quantities exactly as in w v1.0."""
    gf = OBSERVED["fermi_constant"]
    me = OBSERVED["electron_rest_energy_mev"]
    ratio = PDG_OBSERVED["w_z_mass_ratio"]

    G_F = decimal_from_number(gf.value)
    u_G_F = decimal_from_number(gf.uncertainty)
    me_gev = decimal_from_number(me.value) / 1000
    u_me_gev = decimal_from_number(me.uncertainty) / 1000
    r = decimal_from_number(ratio.value)
    u_r = decimal_from_number(ratio.uncertainty)

    v_GF = 1 / (Decimal(2).sqrt()*G_F).sqrt()
    u_v_GF = v_GF*u_G_F/(2*G_F)
    v_over_me = v_GF/me_gev
    u_v_over_me = v_over_me * (
        (u_G_F/(2*G_F))**2 + (u_me_gev/me_gev)**2
    ).sqrt()
    sin2_OS = 1-r**2
    u_sin2_OS = 2*r*u_r
    y_e = Decimal(2).sqrt()/v_over_me
    u_y_e = y_e*u_v_over_me/v_over_me

    return {
        "v_over_me": ObservedValue("v / m_e", v_over_me, u_v_over_me,
                                   note="Derived from CODATA 2022 G_F and m_e"),
        "v_gev": ObservedValue("v", v_GF, u_v_GF, "GeV",
                               "Derived from CODATA 2022 G_F"),
        "electron_yukawa": ObservedValue("y_e", y_e, u_y_e,
                                         note="Derived tree-level normalization"),
        "weak_mixing_on_shell": ObservedValue("sin^2(theta_W)", sin2_OS, u_sin2_OS,
                                               note="Derived from PDG 2026 mass ratio"),
    }


def print_branch(label: str, values: HiggsElectroweakValues,
                 references: dict[str, ObservedValue]) -> None:
    print(label)
    print("=" * len(label))
    print(f"alpha^-1  = {values.alpha_inverse:.15f}")
    print()

    main_rows = (
        ("B_H", values.B_H, "", ".12f"),
        ("C_H", values.C_H, "", ".0f"),
        ("m_H / m_e", values.mH_over_me, "", ".15f"),
        ("v / m_e", values.v_over_me, "", ".15f"),
        ("m_H", values.mH_gev, "GeV", ".15f"),
        ("v", values.v_gev, "GeV", ".15f"),
        ("y_e", values.electron_yukawa, "", ".15e"),
        ("sin^2(theta_W)", values.sin2_theta_w, "", ".15f"),
        ("m_W", values.mW_gev, "GeV", ".15f"),
        ("m_Z", values.mZ_gev, "GeV", ".15f"),
    )

    print("Main structural values")
    print("-" * 58)
    for name, value, unit, fmt in main_rows:
        print(f"{name:<14} = {value:{fmt}} {unit}")
    print()

    print("Comparison with reference values (PDG 2026 / CODATA 2022)")
    print("-" * 58)
    comparisons = (
        ("m_H", values.mH_gev, PDG_OBSERVED["higgs_mass_gev_pdg"]),
        ("v / m_e", values.v_over_me, references["v_over_me"]),
        ("m_W", values.mW_gev, PDG_OBSERVED["w_mass_gev"]),
        ("sin^2(theta_W)", values.sin2_theta_w, references["weak_mixing_on_shell"]),
        ("m_Z", values.mZ_gev, PDG_OBSERVED["z_mass_gev"]),
    )
    for name, theory, reference in comparisons:
        print_comparison(name, theory, reference, digits=18)

    print("Additional derived comparisons (not independent)")
    print("-" * 58)
    print_comparison("v", values.v_gev, references["v_gev"], digits=18)
    print_comparison("y_e", values.electron_yukawa, references["electron_yukawa"],
                     digits=18)


def main() -> None:
    constants = StructuralConstants()
    psi_electron = compute_psi_values(constants)
    geometry = compute_fano_geometry()
    indices = compute_fano_indices(constants, geometry)
    theory = compute_fano_theory(geometry, indices)

    # Common CODATA mass unit, as in the standalone w v1.0 sample.
    # Neither alpha input uses the observed inverse coupling.
    me_ev = decimal_from_number(OBSERVED["electron_rest_energy_mev"].value)*10**6
    ele = compute_higgs_electroweak_values(
        constants, alpha_inverse(constants, psi_electron), me_ev,
    )
    snr = compute_higgs_electroweak_values(constants, theory.alpha_inv, me_ev)
    references = electroweak_references()

    print("Structural Relations for Weak-Boson Masses v1.0")
    print("=" * 58)
    print(f"R = {format_fraction(constants.R)} = {fraction_to_decimal(constants.R):.12f}")
    print(f"S = {format_fraction(constants.S)} = {fraction_to_decimal(constants.S):.12f}")
    print(f"m_e c^2 (common CODATA input) = {me_ev/10**6:.11f} MeV")
    print()
    print("Common exact structural indices")
    print("-" * 58)
    for name, value in (
        ("C_H", ele.C_H), ("Psi_v", ele.psi_v), ("T", ele.T),
        ("A", ele.A), ("N", ele.N), ("F", ele.F), ("epsilon_W", ele.epsilon_W),
    ):
        print(f"{name:<14} = {value}")
    print()

    print_branch("Electromagnetic input (alpha_ele^-1)", ele, references)
    print_branch("SNR input (alpha_snr^-1)", snr, references)

    print("Shift from electromagnetic input to SNR input (fixed m_e)")
    print("-" * 58)
    for name, a, b in (
        ("m_H", ele.mH_gev, snr.mH_gev), ("v", ele.v_gev, snr.v_gev),
        ("m_W", ele.mW_gev, snr.mW_gev), ("m_Z", ele.mZ_gev, snr.mZ_gev),
    ):
        print(f"{name:<14} = {(b-a)*10**9:+.9f} eV")
    print()
    print("The mass unit is an observed input; the references share inputs.")
    print("The normalized residuals are individual reference-error comparisons.")


if __name__ == "__main__":
    main()
