"""
Zero Parameter Structure

Copyright (c) 2026 Yasuo Tanaka
Licensed under the MIT License.

Structural Origin of Fano Response Geometry — Version 1.1.
Exact structural indices and the prescribed scalar mass-ratio equation.

The geometry and the physical prescriptions are conditional on the
assumptions stated in the paper. Observational data are not used here.
"""

from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import comb

from core.structural_constants import StructuralConstants, I, P, X, Y, q, q_sharp
from core.structural_vacancy import compute_vacancy_dimensions, fano_flags


# =========================================================
# Exact binary geometry and structural indices
# =========================================================

@dataclass(frozen=True)
class FanoResponseGeometry:
    flag_count: int
    kernel_rank_counts: tuple[int, int, int]
    ambient_dim: int
    rank_d: int
    rank_e: int
    ratio_d: Fraction
    ratio_e: Fraction
    positive_rank: int
    negative_rank: int
    odd_dim: int
    response_dim: int
    reduced_weight: Fraction
    H0: Fraction
    n_plus: int
    n_minus: int


def compute_fano_geometry() -> FanoResponseGeometry:
    """Selected Fano kernel, projections and balanced covariance (Secs. 4–8)."""
    flags = fano_flags()
    f = len(flags)

    # Evaluate the trace-zero cycle matrices at the fixed nonzero point 1.
    # Binary matrices are triples of columns; M*1 = first column.
    def apply(M, v):
        return M[0]*(v & 1) ^ M[1]*((v >> 1) & 1) ^ M[2]*((v >> 2) & 1)

    ranks = [0, 0, 0]
    for M in product(range(8), repeat=3):
        if M[0] or sum((M[i] >> i) & 1 for i in range(3)) % 2:
            continue
        rank = len({apply(M, v) for v in range(8)}).bit_length() - 1
        ranks[rank] += 1

    # Complementary-rank ratios in the prescribed enlarged tensor space.
    r, s = ranks[1], sum(ranks)-1
    L = (r-1)*(s-1)*r*s
    rank_d, rank_e = (r-1)*s, r
    ratio_d = Fraction(L, rank_d)-1
    ratio_e = Fraction(L, rank_e)-1

    # Signed flag involution of trace one: +/- ranks 11,10.
    positive_rank, negative_rank = (f+1)//2, (f-1)//2
    odd_dim = 2*positive_rank*negative_rank
    response_dim = odd_dim + Y(q)**2
    # Maximally mixed affine-line covariance: one reduced mode of weight 3/4.
    reduced_weight = Fraction(f, P(q))
    H0 = (response_dim-1+reduced_weight)**2 / (response_dim-1+reduced_weight**2)

    # The vacancy model supplies the population counts, not the angle law.
    dims = compute_vacancy_dimensions()
    return FanoResponseGeometry(
        f, tuple(ranks), L, rank_d, rank_e, ratio_d, ratio_e,
        positive_rank, negative_rank, odd_dim, response_dim, reduced_weight,
        H0, dims.n_plus, dims.n_minus,
    )


@dataclass(frozen=True)
class FanoResponseIndices:
    psi_p0: int
    psi_e0: Fraction
    psi_me: Fraction
    psi_me_star: Fraction
    denominator: Fraction
    psi_p: Fraction
    kappa: Fraction
    B_c: Fraction
    C_p: Fraction
    C_tau: Fraction
    g_triangle: Fraction
    K_mu: Fraction
    electron_energy_mev: Fraction


def compute_fano_indices(
    constants: StructuralConstants,
    geometry: FanoResponseGeometry,
) -> FanoResponseIndices:
    """Reconstruct the rational mass indices and lepton coefficients."""
    f = geometry.flag_count
    d = Y(q)-1
    c = f-1-2*d
    psi_p0 = (q_sharp*f**2-1)//2
    psi_e0 = 4*d*((2*d+1)*(f-1)-Fraction(d,c))
    psi_me = q*P(1)*P(q)*P(q**2) + Fraction(P(q),2)*psi_p0 - P(q)
    psi_me_star = (psi_me-psi_e0/q_sharp)/X(q)
    denominator = psi_me-X(q)*psi_me_star

    psi_p = psi_p0 + Fraction(X(q),1)*(1-1/geometry.H0)/denominator
    kappa = 1 + 1/psi_p - 1/geometry.ratio_e
    B_c = constants.A_d*(1-1/psi_p)

    # Part IV of Minimal Axioms v1.3: coefficient function and triangle.
    C_p = I(X(q)**2, 1)
    C_tau = I(comb(X(q,-1)**2, 2)-q, 1)
    g_triangle = Fraction(Y(q), X(q_sharp,1))
    K_mu = X(q,1)**2 + g_triangle
    c_km = Fraction(299792458, 1000)  # exact speed of light, km/s
    energy = c_km**2 / (psi_me*(1+psi_me_star**-2)) / 10**6
    return FanoResponseIndices(
        psi_p0, psi_e0, psi_me, psi_me_star, denominator, psi_p,
        kappa, B_c, C_p, C_tau, g_triangle, K_mu, energy,
    )


# =========================================================
# Numerical theory — Sections 10–13
# =========================================================

def fraction_to_decimal(value: Fraction) -> Decimal:
    return Decimal(value.numerator) / Decimal(value.denominator)


def _atan_small(x: Decimal) -> Decimal:
    """Taylor series for the small arguments in the paper's calculation."""
    if not 0 <= x <= Decimal("0.2"):
        raise ValueError("arctangent series requires 0 <= x <= 1/5")
    term = total = x
    for j in range(1, 200):
        term *= -(x*x)
        updated = total + term/(2*j+1)
        if updated == total:
            return total
        total = updated
    raise ArithmeticError("arctangent series failed to converge")


@dataclass(frozen=True)
class FanoResponseTheory:
    theta53: Decimal
    theta19: Decimal
    upper: Decimal
    alpha_inv: Decimal
    proton_ratio: Decimal
    neutron_ratio: Decimal
    neutron_proton_ratio: Decimal
    muon_ratio: Decimal
    tau_from_e_ratio: Decimal
    tau_from_mu_ratio: Decimal
    electron_energy_mev: Decimal
    root_residual: Decimal


def compute_fano_theory(
    geometry: FanoResponseGeometry,
    indices: FanoResponseIndices,
) -> FanoResponseTheory:
    """85-digit Decimal solution on the paper's large-root interval only."""
    with localcontext() as context:
        context.prec = 85
        D = Decimal
        dec = fraction_to_decimal
        pi = 16*_atan_small(D(1)/5) - 4*_atan_small(D(1)/239)

        # Postulated angular law, not inferred from the dimensions alone.
        theta53 = _atan_small(2*pi/geometry.n_plus)
        u = 2*pi/geometry.n_minus
        theta19 = 2*_atan_small(u/(1+(1+u*u).sqrt()))
        upper = dec(indices.C_p)/theta53
        B, k = dec(indices.B_c), dec(indices.kappa)

        def residual(x):
            f = (3*k-2)/4 + 3/(4*x) - 2*B/x**2 - x/(4*(1+k*x))
            return x/upper + f**2 - 1

        low, high = upper/2, upper
        if not residual(low) < 0 < residual(high):
            raise ArithmeticError("specified proton-root interval does not bracket a root")
        for _ in range(265):
            mid = (low+high)/2
            if residual(mid) < 0:
                low = mid
            else:
                high = mid
        mu_p = (low+high)/2
        error = residual(mu_p)
        if abs(error) >= D("1e-78"):
            raise ArithmeticError("proton-root residual exceeds the paper's tolerance")

        mu_n = k*mu_p
        alpha_inv = mu_p/B
        mu_mu = D(3)/2*alpha_inv*dec(1+1/indices.K_mu)
        mu_tau = dec(indices.C_tau)*theta19
        return FanoResponseTheory(
            theta53, theta19, upper, alpha_inv, mu_p, mu_n, k,
            mu_mu, mu_tau, mu_tau/mu_mu, dec(indices.electron_energy_mev), error,
        )
