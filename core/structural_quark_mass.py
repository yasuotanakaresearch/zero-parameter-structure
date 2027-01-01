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

from core.structural_constants import StructuralConstants
from core.structural_electron import compute_psi_values, compute_electron_mass_path

getcontext().prec = 56

PI = Decimal("3.14159265358979323846264338327950288419716939937510")
H_Q = Fraction(1, 40)  # Quark v1.0: response transfer t -> u.


# =========================================================
# helpers
# =========================================================

def fraction_to_decimal(value: Fraction) -> Decimal:
    return Decimal(value.numerator) / Decimal(value.denominator)


# =========================================================
# Psi values
# =========================================================

@dataclass(frozen=True)
class PsiQuark:
    psi_u: Fraction
    psi_d: Fraction


def compute_psi_quark(constants: StructuralConstants) -> PsiQuark:
    """
    Construct the structural Psi values for the quark sector.

    Interpretation:
    - psi_d : base down-type structural index
    - psi_u : up-type index obtained by propagation through R

    Structure:

        Ψd = 2
        Ψu = Ψd * R = 2R
    """
    R = constants.R

    psi_d = Fraction(2, 1)
    psi_u = psi_d * R

    return PsiQuark(
        psi_u=Fraction(psi_u),
        psi_d=Fraction(psi_d),
    )


# =========================================================
# Quark rows and results
# =========================================================

@dataclass(frozen=True)
class QuarkRow:
    symbol: str
    k_value: Fraction
    u_selector: int
    n_power: int
    unit: str = "MeV"
    e_value: Fraction = Fraction(1, 1)


@dataclass(frozen=True)
class QuarkMassResult:
    symbol: str
    k_value: Fraction
    u_selector: int
    n_power: int
    mass_mev: Decimal
    mass_display: Decimal
    unit: str
    e_value: Fraction = Fraction(1, 1)


@dataclass(frozen=True)
class QuarkMassResults:
    psi: PsiQuark
    base_ratio: Fraction
    rows: tuple[QuarkMassResult, ...]


# =========================================================
# Structural formulas
# =========================================================

def base_ratio(constants: StructuralConstants) -> Fraction:
    """
    Return the inherited common quark branch.

        B_q = 3R^2 S

    The function name is retained for compatibility with the existing
    paper-level output code.
    """
    return constants.B_q


def propagation_factor(
    constants: StructuralConstants,
    u_selector: int,
) -> Decimal:
    """
    Common branch propagation factor.

        A_q = A_d (pi R)^u

    where:
        u = 0 -> A_d
        u = 1 -> A_u = pi R A_d
    """
    A_d = fraction_to_decimal(constants.A_d)
    R   = fraction_to_decimal(constants.R)

    return A_d * (PI * R) ** u_selector


def quark_mass_ratio(
    constants: StructuralConstants,
    row: QuarkRow,
) -> Decimal:
    """
    Unified structural quark-mass ratio.

        m_q / m_e = K_q B_q A_q^n

    The common B_q and A_d branches are inherited from
    StructuralConstants; A_u is generated from A_d by πR.
    """
    k = fraction_to_decimal(row.k_value)
    base = fraction_to_decimal(base_ratio(constants))
    factor = propagation_factor(constants, row.u_selector)

    return k * base * (factor ** row.n_power)


def quark_mass_mev(
    constants: StructuralConstants,
    row: QuarkRow,
) -> Decimal:
    """
    Project the dimensionless quark-mass ratio onto MeV using me.
    """
    psi_electron = compute_psi_values(constants)
    electron_path = compute_electron_mass_path(constants, psi_electron)
    me_c2_mev = fraction_to_decimal(electron_path.mass_scale) * Decimal(10**-6)

    return quark_mass_ratio(constants, row) * me_c2_mev


def quark_rows(
    psi: PsiQuark,
    h_q: Fraction = H_Q,
) -> tuple[QuarkRow, ...]:
    """
    Construct the quark-sector structural table in the order
    (u, d, c, s, t, b).

    Version 1.0 response factors:
        Eu = 1 + h_q, Et = 1 - h_q, Ed = Ec = Es = Eb = 1
        h_q = 1/40 (h_q = 0 recovers the baseline).

    Kq values:
        Ku = Eu/Ψu
        Kd = Ed/Ψd
        Kc = 1 + Ec/Ψd
        Ks = 1 - Es/(2Ψd)
        Kt = 2 + Et/Ψu
        Kb = 2 + Eb/Ψd
    """
    psi_u = psi.psi_u
    psi_d = psi.psi_d

    E_q = {
        "u": 1 + h_q, "d": Fraction(1),
        "c": Fraction(1), "s": Fraction(1),
        "t": 1 - h_q, "b": Fraction(1),
    }

    return (
        QuarkRow("u", E_q["u"] / psi_u, 0, 0, "MeV", E_q["u"]),
        QuarkRow("d", E_q["d"] / psi_d, 0, 0, "MeV", E_q["d"]),
        QuarkRow("c", 1 + E_q["c"] / psi_d, 1, 1, "MeV", E_q["c"]),
        QuarkRow("s", 1 - E_q["s"] / (2 * psi_d), 0, 1, "MeV", E_q["s"]),
        QuarkRow("t", 2 + E_q["t"] / psi_u, 1, 2, "MeV", E_q["t"]),
        QuarkRow("b", 2 + E_q["b"] / psi_d, 0, 2, "MeV", E_q["b"]),
    )


def compute_quark_masses(
    constants: StructuralConstants,
    h_q: Fraction = H_Q,
) -> QuarkMassResults:
    psi = compute_psi_quark(constants)
    rows: list[QuarkMassResult] = []

    for row in quark_rows(psi, h_q):
        mass_mev = quark_mass_mev(constants, row)
        mass_display = mass_mev / Decimal(1000) if row.unit == "GeV" else mass_mev

        rows.append(
            QuarkMassResult(
                symbol=row.symbol,
                k_value=row.k_value,
                u_selector=row.u_selector,
                n_power=row.n_power,
                mass_mev=mass_mev,
                mass_display=mass_display,
                unit=row.unit,
                e_value=row.e_value,
            )
        )

    return QuarkMassResults(
        psi=psi,
        base_ratio=base_ratio(constants),
        rows=tuple(rows),
    )

