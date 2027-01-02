from dataclasses import dataclass
from decimal import Decimal
from typing import Optional


# =========================================================
# Observed reference values
# =========================================================

DATASET_NAME = "Particle Data Group and paper-level reference values"
DATASET_VERSION = "PDG 2025 / PDG 2026 electroweak / paper-level reference set"


@dataclass(frozen=True)
class ObservedValue:
    name: str
    value: float | Decimal
    uncertainty: Optional[float | Decimal] = None
    unit: str = ""
    note: str = ""


PDG_OBSERVED = {
    # -----------------------------------------------------
    # Neutrino sector
    # -----------------------------------------------------
    "neutrino_delta_m21": ObservedValue(
        name="Delta m21^2",
        value=7.50e-5,
        uncertainty=0.19e-5,
        unit="eV^2",
        note="Representative neutrino-oscillation reference value",
    ),
    "neutrino_delta_m32": ObservedValue(
        name="Delta m32^2",
        value=2.451e-3,
        uncertainty=0.026e-3,
        unit="eV^2",
        note="Representative neutrino-oscillation reference value",
    ),

    # -----------------------------------------------------
    # Paper 6: Weak-Boson Masses v1.0 (PDG 2026)
    # The ratio is a separate tabulated PDG quantity.
    # Derived vacuum and on-shell angle references are calculated in Paper 6.
    # -----------------------------------------------------
    "higgs_mass_gev_pdg": ObservedValue(
        name="m_H",
        value=125.13,
        uncertainty=0.11,
        unit="GeV",
        note="PDG 2026 Higgs-boson mass",
    ),
    "w_mass_gev": ObservedValue(
        name="m_W",
        value=80.3625,
        uncertainty=0.0077,
        unit="GeV",
        note="PDG 2026 W-boson mass",
    ),
    "z_mass_gev": ObservedValue(
        name="m_Z",
        value=91.1879,
        uncertainty=0.0020,
        unit="GeV",
        note="PDG 2026 Z-boson Breit-Wigner mass parameter",
    ),
    "w_z_mass_ratio": ObservedValue(
        name="m_W / m_Z",
        value=0.88136,
        uncertainty=0.00015,
        note="PDG 2026 separately tabulated ratio, not the quotient of mass centers",
    ),

    # -----------------------------------------------------
    # Independent strong-coupling reference (not used in Paper 6)
    # -----------------------------------------------------
    "alpha_s_mz": ObservedValue(
        name="alpha_s(m_Z)",
        value=0.1180,
        uncertainty=0.0009,
        note="Representative strong-coupling reference value at Q = m_Z",
    ),

    # -----------------------------------------------------
    # Quark masses
    # Values are stored in MeV for direct comparison with
    # structural quark-mass predictions.
    # -----------------------------------------------------
    "quark_u_mass_mev": ObservedValue(
        name="m_u",
        value=2.16,
        uncertainty=0.07,
        unit="MeV",
        note="PDG 2025; MSbar mass at mu = 2 GeV; CL = 90%",
    ),
    "quark_d_mass_mev": ObservedValue(
        name="m_d",
        value=4.70,
        uncertainty=0.07,
        unit="MeV",
        note="PDG 2025; MSbar mass at mu = 2 GeV; CL = 90%",
    ),
    "quark_s_mass_mev": ObservedValue(
        name="m_s",
        value=93.5,
        uncertainty=0.8,
        unit="MeV",
        note="PDG 2025; MSbar mass at mu = 2 GeV; CL = 90%",
    ),
    "quark_c_mass_mev": ObservedValue(
        name="m_c",
        value=1273.0,
        uncertainty=4.6,
        unit="MeV",
        note="PDG 2025; MSbar mass m(mu = m); CL = 90%",
    ),
    "quark_b_mass_mev": ObservedValue(
        name="m_b",
        value=4183.0,
        uncertainty=7.0,
        unit="MeV",
        note="PDG 2025; MSbar mass m(mu = m); CL = 90%",
    ),
    "quark_t_mass_mev_direct": ObservedValue(
        name="m_t direct",
        value=172560.0,
        uncertainty=310.0,
        unit="MeV",
        note="PDG 2025; direct measurements; top mass is scheme-dependent",
    ),
    "quark_t_mass_gev_direct": ObservedValue(
        name="m_t direct",
        value=172.56,
        uncertainty=0.31,
        unit="GeV",
        note="PDG 2025; direct measurements; top mass is scheme-dependent",
    ),
    "quark_t_mass_gev_pole": ObservedValue(
        name="m_t pole",
        value=172.4,
        uncertainty=0.7,
        unit="GeV",
        note="PDG 2025; pole mass from cross-section measurements",
    ),
}


# Appendix-level reference values for the electromagnetic coupling in Paper 2.
# The m_mu, m_tau, and m_Z entries are anchored to representative PDG
# MSbar values; the remaining entries are representative RGE continuations.
# They are therefore kept separate from PDG_OBSERVED and should be described
# in tables as PDG/RGE reference values, not as six independent PDG averages.
PAPER2_ALPHA_INV_RGE_REFERENCE = {
    "m_mu": 135.901,   # PDG 2025, MSbar
    "m_tau": 133.450,  # PDG 2025, MSbar, n_f = 4
    "m_b": 132.02,     # RGE-generated reference
    "m_W": 128.06,     # RGE-generated reference
    "m_Z": 127.930,    # PDG 2025, MSbar, n_f = 5
    "m_t": 127.05,     # RGE-generated reference; threshold convention required
}
