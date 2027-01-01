"""
Zero Parameter Structure

Copyright (c) 2026 Yasuo Tanaka
Licensed under the MIT License.

The Vacancy Axiom, Version 1.0.
Local conservation, transfer-space dimensions, affine composition,
and the conditional Fano relative-action realization.

Exact rational calculations; verification and physical assignments
remain separate. No computation or reporting is performed on import.
"""

from dataclasses import dataclass
from fractions import Fraction
from itertools import product

from core.structural_constants import q, Y


# =========================================================
# Local conservative changes
# =========================================================

def vacancy_factor(n: int) -> Fraction:
    """Diagonal entry 1 - 1/n of the common-input-removal projector."""
    if n < 1:
        raise ValueError("n must be positive")
    return 1 - Fraction(1, n)


def vacancy_projector(n: int) -> tuple[tuple[Fraction, ...], ...]:
    """P_n = I_n - 11^T/n; this is not a prescribed transfer amount."""
    if n < 1:
        raise ValueError("n must be positive")
    return tuple(
        tuple(Fraction(int(i == j)) - Fraction(1, n) for j in range(n))
        for i in range(n)
    )


def vacancy_transfer(
    n: int, donor: int, receiver: int, epsilon: int | Fraction,
) -> tuple[Fraction, ...]:
    """Elementary row change epsilon*(e_receiver - e_donor), zero-based.

    This is a response vector. Checking feasibility of nonnegative
    allocations is a separate operation (apply_vacancy_transfer).
    """
    if not (0 <= donor < n and 0 <= receiver < n and donor != receiver):
        raise ValueError("donor and receiver must be distinct parent indices")
    epsilon = Fraction(epsilon)
    if epsilon <= 0:
        raise ValueError("epsilon must be positive")
    return tuple(epsilon * (int(k == receiver) - int(k == donor))
                 for k in range(n))


def apply_vacancy_transfer(
    row, donor: int, receiver: int, epsilon: int | Fraction,
) -> tuple[Fraction, ...]:
    """Apply a feasible transfer to one nonnegative allocation row."""
    weights = tuple(map(Fraction, row))
    delta = vacancy_transfer(len(weights), donor, receiver, epsilon)
    result = tuple(x + y for x, y in zip(weights, delta))
    if any(x < 0 for x in weights) or any(x < 0 for x in result):
        raise ValueError("transfer violates nonnegative allocation")
    return result


def graph_transfer_dimension(n: int, edges) -> int:
    """Dimension n-c of transfers on a parent graph, including isolates."""
    if n < 1:
        raise ValueError("n must be positive")
    labels = list(range(n))
    for a, b in edges:
        if not (0 <= a < n and 0 <= b < n):
            raise ValueError("edge endpoint outside the graph")
        old, new = labels[b], labels[a]
        labels = [new if x == old else x for x in labels]
    return n - len(set(labels))


# =========================================================
# Two-population model (chosen sizes Y(q)=7 and q=2)
# =========================================================

@dataclass(frozen=True)
class VacancyDimensions:
    t: int
    r: int
    free: int
    input_only: int
    output_only: int
    both: int
    n_plus: int
    n_minus: int
    total: int
    trace: int
    compatible_diagonal: int
    closed_algebra: int
    generated_algebra: int
    homogeneous_size: int


def compute_vacancy_dimensions(t: int = Y(q), r: int = q) -> VacancyDimensions:
    """Counts conditional on the chosen two populations and row constraints."""
    if t < 2 or r < 2:
        raise ValueError("both populations must have at least two labels")
    n_plus = t*t + r*r
    n_minus = t*(r-1) + r*(t-1)
    diagonal = n_plus - (t-1) - (r-1)
    return VacancyDimensions(
        t=t, r=r,
        free=2*t*r,
        input_only=n_minus,
        output_only=(t-1)*r + (r-1)*t,
        both=2*(t-1)*(r-1),
        n_plus=n_plus, n_minus=n_minus,
        total=n_plus+n_minus, trace=n_plus-n_minus,
        compatible_diagonal=diagonal,
        closed_algebra=diagonal+n_minus,
        generated_algebra=(t+r)**2,
        homogeneous_size=n_minus+1,
    )


# =========================================================
# Affine action on E = {(B,C): B1=0, C1=0}
# =========================================================

def _matrix(rows):
    a = tuple(tuple(map(Fraction, row)) for row in rows)
    if not a or not a[0] or any(len(row) != len(a[0]) for row in a):
        raise ValueError("matrix must be nonempty and rectangular")
    return a


def _multiply(a, b):
    a, b = _matrix(a), _matrix(b)
    if len(a[0]) != len(b):
        raise ValueError("incompatible matrix product")
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def _add(a, b):
    a, b = _matrix(a), _matrix(b)
    if (len(a), len(a[0])) != (len(b), len(b[0])):
        raise ValueError("incompatible matrix sum")
    return tuple(tuple(x+y for x, y in zip(u, v)) for u, v in zip(a, b))


def _transfer_blocks(x):
    B, C = map(_matrix, x)
    if (len(B), len(B[0])) != (len(C[0]), len(C)):
        raise ValueError("B and C must be complementary cross-blocks")
    if any(map(sum, B)) or any(map(sum, C)):
        raise ValueError("B and C must have zero row sums")
    return B, C


def vacancy_left_action(a, x):
    """rho(a)x = (AB, DC) for a=(A,D), x=(B,C) in E."""
    A, D = map(_matrix, a)
    B, C = _transfer_blocks(x)
    t, r = len(B), len(C)
    if (len(A), len(A[0])) != (t,t) or (len(D), len(D[0])) != (r,r):
        raise ValueError("diagonal blocks do not match transfer populations")
    return _multiply(A, B), _multiply(D, C)


def vacancy_affine_apply(a, e, x):
    """F_{a,e}(x) = rho(a)x + e; rational response space, not feasibility."""
    B, C = vacancy_left_action(a, x)
    E_B, E_C = _transfer_blocks(e)
    return _add(B, E_B), _add(C, E_C)


def vacancy_affine_compose(a, e, b, f):
    """Return (ab, rho(a)f+e), the parameters of F_{a,e} applied after F_{b,f}."""
    A, D = a
    B, C = b
    # Validate b against the same transfer-space shape before composing.
    vacancy_left_action(b, _transfer_blocks(f))
    return (_multiply(A, B), _multiply(D, C)), vacancy_affine_apply(a, e, f)


# =========================================================
# Fano flags and relative-action averaging
# =========================================================

def fano_flags() -> tuple[tuple[int, int], ...]:
    """Nonzero binary 3-vectors, labels 1..7, with p dot l = 0."""
    return tuple((p, l) for p, l in product(range(1, 8), repeat=2)
                 if (p & l).bit_count() % 2 == 0)


def fano_transvections() -> tuple[tuple[int, ...], ...]:
    """g_f x = x + p*l(x) over F_2; zero-based permutation images."""
    return tuple(tuple((x ^ (p if (x & l).bit_count() % 2 else 0)) - 1
                       for x in range(1, 8)) for p, l in fano_flags())


def fano_group() -> tuple[tuple[int, ...], ...]:
    """Group generated by the 21 flag involutions, in deterministic order."""
    gens = fano_transvections()
    identity = tuple(range(7))
    group = {identity}
    todo = [identity]
    while todo:
        g = todo.pop()
        for h in gens:
            gh = tuple(g[i] for i in h)
            if gh not in group:
                group.add(gh)
                todo.append(gh)
    return tuple(sorted(group))


def fano_fixed_dimension(relative: bool = True) -> int:
    """Character average: fixed record (53) or simultaneous action (10)."""
    group = fano_group()
    fixed = [sum(i == j for i, j in enumerate(g)) for g in group]
    chars = [(7 if relative else f) + 2*(f-1) for f in fixed]
    return sum(c*c for c in chars) // len(group)


def _rank(rows) -> int:
    """Exact rational echelon rank, as in the companion verifier."""
    pivots = {}
    for row in rows:
        v = list(map(Fraction, row))
        for k in range(len(v)):
            x = v[k]
            if not x:
                continue
            if k not in pivots:
                pivots[k] = [y/x for y in v]
                break
            v = [y-x*z for y, z in zip(v, pivots[k])]
    return len(pivots)


def fano_ordered_pair_spectrum() -> dict[Fraction, int]:
    """Spectrum of the uniform flag average on ordered point pairs."""
    K = [[0]*49 for _ in range(49)]
    gens = fano_transvections()
    for g in gens:
        for i, j in product(range(7), repeat=2):
            K[7*g[i]+g[j]][7*i+j] += 1
    return {
        Fraction(a, len(gens)): 49 - _rank(
            [[v-a*(i == j) for j, v in enumerate(row)] for i, row in enumerate(K)]
        )
        for a in (21, 7, 0, -3)
    }


def fano_operator_spectrum() -> dict[Fraction, int]:
    """Uniform average on End(E), under the paper's relative action."""
    pair = fano_ordered_pair_spectrum()
    # P tensor P = 1 + 2V + V tensor V.
    # End(E) = 49 + 28V + 4(V tensor V).
    return {
        a: 4*(m-(1 if a == 1 else 12 if a == Fraction(1,3) else 0))
        + (49 if a == 1 else 168 if a == Fraction(1,3) else 0)
        for a, m in pair.items()
    }


def fano_contraction_bound(weights=None) -> Fraction:
    """Norm bound on the fixed-algebra complement for fixed positive weights."""
    if weights is None:
        return Fraction(1, 3)
    w = tuple(map(Fraction, weights))
    if len(w) != len(fano_flags()) or any(x <= 0 for x in w) or sum(w) != 1:
        raise ValueError("exactly 21 strictly positive weights summing to one required")
    return 1 - 14*min(w)
