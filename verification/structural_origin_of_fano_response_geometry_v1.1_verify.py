"""Structural Origin of Fano Response Geometry | Version 1.1

Python 3.10+, standard library only. Use --sensitivity for the optional scan.
Rational indices are exact. The scalar equation uses 85-digit Decimal arithmetic.

Integrated verification: includes all previous Version 1.1 checks and the
independent review checks for the sharp response-rank threshold (H > 265)
and the local angular sensitivity of the implicit proton root.
"""

import argparse
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, product
from math import lcm

# Binary geometry. Integers 0 through 7 encode three-bit vectors.
# A matrix is a tuple of three columns. Addition is bitwise XOR.
vectors = range(8)
points = range(1, 8)


def dot(a, b):
    return (a & b).bit_count() % 2


def apply_matrix(M, v):
    return M[0] * (v & 1) ^ M[1] * ((v >> 1) & 1) ^ M[2] * ((v >> 2) & 1)


def binary_trace(M):
    return sum((M[i] >> i) & 1 for i in range(3)) % 2


def rank(M):
    return len({apply_matrix(M, v) for v in vectors}).bit_length() - 1


def multiply(A, B):
    return tuple(apply_matrix(A, v) for v in B)


identity = (1, 2, 4)
zero_matrix = (0, 0, 0)


def check_cycles():
    """Enumerate the binary cycle space, point kernels and conjugacy orbits."""
    group_elements = [m for m in product(vectors, repeat=3) if rank(m) == 3]
    inverses = {
        g: next(h for h in group_elements if multiply(g, h) == identity)
        for g in group_elements
    }
    C = {m for m in product(vectors, repeat=3) if binary_trace(m) == 0}
    flags = [(p, line) for p in points for line in points if dot(p, line) == 0]
    assert len(group_elements) == 168 and len(C) == 256 and len(flags) == 21
    cycles = {tuple(dot(line, apply_matrix(m, p)) for p, line in flags) for m in C}
    assert len(cycles) == 256
    assert all(
        sum(z[i] for i, (p, line) in enumerate(flags) if p == v) % 2 == 0
        and sum(z[i] for i, (p, line) in enumerate(flags) if line == v) % 2 == 0
        for z in cycles
        for v in points
    )
    K = {p: {m for m in C if apply_matrix(m, p) == 0} for p in points}
    for p in points:
        assert Counter(map(rank, K[p])) == {0: 1, 1: 9, 2: 22}
        assert all(len(K[p] & K[q]) == 4 for q in points if q != p)
    for g in group_elements:
        for p in points:
            assert {multiply(multiply(g, m), inverses[g]) for m in K[p]} == K[
                apply_matrix(g, p)
            ]
    # Conjugacy orbit sizes and F2 spans
    remaining = C - {zero_matrix}
    orbits = []
    while remaining:
        m = min(remaining)
        o = {multiply(multiply(g, m), inverses[g]) for g in group_elements}
        remaining -= o
        span = {zero_matrix}
        for a in o:
            span |= {tuple(x ^ y for x, y in zip(a, b)) for b in span}
        orbits.append((len(o), len(span)))
    assert (
        sorted(n for n, _ in orbits) == [21, 24, 28, 42, 56, 84]
        and len(orbits) == 6
        and all(s == 256 for _, s in orbits)
    )
    return group_elements, inverses, flags, sorted(orbits)


def check_flag_actions(group_elements, inverses, flags):
    """Verify the Klein groups, affine lines and the flag representation."""

    def flag_action(g, fl):
        p, line = fl
        h = inverses[g]
        return apply_matrix(g, p), sum(dot(line, h[i]) << i for i in range(3))

    for p in points:
        transvections = [
            tuple(identity[i] ^ (p * ((line >> i) & 1)) for i in range(3))
            for line in vectors
            if dot(line, p) == 0
        ]
        assert len(set(transvections)) == 4 and all(
            multiply(g, h) in transvections
            for g in transvections
            for h in transvections
        )
        assert sorted(
            sum(flag_action(g, x) == x for x in flags) for g in transvections
        ) == [5, 5, 5, 21]
        rem = set(flags)
        orbit_sizes = []
        while rem:
            o = {flag_action(g, min(rem)) for g in transvections}
            rem -= o
            orbit_sizes.append(len(o))
        assert Counter(orbit_sizes) == {1: 3, 2: 3, 4: 3}
    # affine lines and equivariant correspondence
    lines = list(combinations(vectors, 2))

    def det(p, a, x):
        return int(rank((p, a, x)) == 3)

    line_to_flag = {
        (a, b): (a ^ b, sum(det(a ^ b, a, 1 << i) << i for i in range(3)))
        for a, b in lines
        if a != 0
    }
    assert set(line_to_flag.values()) == set(flags) and len(line_to_flag) == 21
    assert Counter(a ^ b for a, b in lines) == {p: 4 for p in points}
    base = lines[0]
    orb = Counter(
        tuple(sorted((apply_matrix(g, base[0]) ^ v, apply_matrix(g, base[1]) ^ v)))
        for g in group_elements
        for v in vectors
    )
    assert len(orb) == 28 and set(orb.values()) == {48}
    for g in group_elements:
        for L, fl in line_to_flag.items():
            assert line_to_flag[
                tuple(sorted(apply_matrix(g, x) for x in L))
            ] == flag_action(g, fl)

    # Over Q(sqrt(2)), store sqrt(2) * (Ux +/- V_L R_PL x) times sqrt(3)
    # as (integer part, coefficient of sqrt(2)).
    def lift(i, sign):
        x = {p: int(i == p) - int(p == 7) for p in points}
        return [
            (sign * sum(x[q] for q in points if not dot(q, line)), x[p])
            for p, line in flags
        ]

    for sign in (-1, 1):
        for i in range(1, 7):
            u = lift(i, sign)
            for (p, line), (a, b) in zip(flags, u):
                z = [v for (q, m), v in zip(flags, u) if p == q] + [
                    v for (q, m), v in zip(flags, u) if line == m
                ]
                assert tuple(map(sum, zip(*z))) == (
                    3 * a + 2 * sign * b,
                    3 * b + sign * a,
                )
    actions = {
        g: [flags.index(flag_action(g, x)) for x in flags] for g in group_elements
    }
    stabilizer = [v for v in actions.values() if v[0] == 0]
    assert sorted(
        map(len, {frozenset(v[i] for v in stabilizer) for i in range(21)})
    ) == [1, 2, 2, 4, 4, 8]
    involutions = [
        g for g in group_elements if g != identity and multiply(g, g) == identity
    ]
    assert len(involutions) == 21
    for g in involutions:
        full = sum(i == j for i, j in enumerate(actions[g]))
        centered = sum(apply_matrix(g, p) == p for p in points) - 1
        signed = full - 2 * centered
        assert (full, centered, signed) == (5, 2, 1)
        assert (3 * len(flags) ** 2 - signed**2) // 2 == 661
        for sign in (-1, 1):
            for i in range(1, 7):
                # g sends e_i - e_7 to e_gi - e_g7
                v = lift(i, sign)
                assert [v[j] for j in actions[g]] == [
                    (a - c, b - d)
                    for (a, b), (c, d) in zip(
                        lift(apply_matrix(g, i), sign), lift(apply_matrix(g, 7), sign)
                    )
                ]
    for p in points:
        group = [
            g
            for g in involutions
            if all(apply_matrix(g, v) in (v, v ^ p) for v in vectors)
        ]
        assert len(group) == 3
        for g, j in combinations(group, 2):
            assert multiply(g, j) in group
            t = sum(i == v for i, v in enumerate(actions[multiply(g, j)]))
            assert Fraction(441 - 2 + t * t, 4) == 116


def check_graphs():
    """Test the graph selection, four-cycle identity and sharp bounds."""
    # SNR and common base closure
    snr = []
    close = []
    for t in range(3, 501):
        for k in range(2, t):
            a = 2 * (t - 1)
            b = t * (k - 2) + 1
            f = t * k
            if (a - b) ** 2 == 2 * b:
                snr.append((t, k))
            if f % 2 and k * (a * a - b * b) == 2 * a * (f // 2):
                close.append((t, k))
    assert snr == close == [(7, 3)]

    # Eq. (flat): compute the defect by matrix entries and count cycles by
    # common point pairs of distinct columns, independently.
    def defect(blocks):
        rows = sorted(set.union(*blocks))
        assert len(rows) == len(blocks) == 7 and all(len(b) == 3 for b in blocks)
        assert all(sum(p in b for b in blocks) == 3 for p in rows)
        val = sum(
            (sum(i in b and j in b for b in blocks) - 2 * (i == j) - 1) ** 2
            for i in rows
            for j in rows
        )
        squares = sum(
            len(list(combinations(b & c, 2))) for b, c in combinations(blocks, 2)
        )
        assert val == 4 * squares
        return val, squares

    assert defect([{p for p in points if not dot(line, p)} for line in points]) == (
        0,
        0,
    )
    assert defect([set(b) for b in "012 034 056 123 124 356 456".split()]) == (24, 6)

    # Appendix A. Sharp bounds: concrete witnesses and arithmetic regression.
    def energy(t, k, q4):
        r = 1 - Fraction(((4 - k) * t - 3) ** 2, 2 * ((k - 2) * t + 1))
        v = (
            Fraction(
                (t - 1) * (t * k * (2 * k - 1) + 4 * q4 - k**4), k * k * (t - k) ** 2
            )
            - 1
        )
        return r * r + v

    rows = [set(b) for b in "123 014 235 346 045 156 026".split()]
    assert defect(rows) == (8, 2)
    seen = {0}
    for _ in rows:
        seen |= {j for i in seen for j in range(7) if rows[i] & rows[j]}
    assert len(seen) == 7 and energy(7, 3, 2) == Fraction(1, 3)
    assert energy(6, 3, 3) == Fraction(2243, 5292) and energy(8, 3, 0) == Fraction(
        2953, 8100
    )

    def gap(t, k):
        return abs(1 - Fraction(((4 - k) * t - 3) ** 2, 2 * ((k - 2) * t + 1)))

    assert min(
        (gap(t, k), t, k)
        for t in range(3, 501)
        for k in range(2, t)
        if (t, k) != (7, 3)
    ) == (Fraction(5, 14), 6, 3)


def check_projections():
    """Compare the tensor and periodic constructions of the two ranks."""
    r, s = 9, 31
    base = (r - 1) * (s - 1)
    N = base * r * s
    assert (base, N, N // ((r - 1) * s) - 1, N // r - 1) == (240, 66960, 269, 7439)
    L = lcm(240, 2160, 7440)
    A3 = set(range(0, L, 240))
    A27 = set(range(0, L, 2160))
    A93 = set(range(0, L, 7440))
    support_d = A3 - A27
    support_e = A93
    assert (
        L,
        len(support_d),
        len(support_e),
        len(support_d & support_e),
        len(support_e - support_d),
    ) == (66960, 248, 9, 8, 1)
    assert (
        Fraction(L, len(support_d)) - 1 == 269
        and Fraction(L, len(support_e)) - 1 == 7439
    )
    # Appendix B. Count joint eigenvalue multiplicities.
    assert Counter((x in support_d, x in support_e) for x in range(L)) == {
        (1, 0): 240,
        (1, 1): 8,
        (0, 1): 1,
        (0, 0): 66711,
    }


def effective_dimension(weight):
    """Inverse purity of 268 unit modes and one mode of weight w."""
    return (268 + weight) ** 2 / (268 + weight**2)


def check_covariance():
    """Verify the signed split, projection overlaps and covariance spectrum."""
    assert Fraction(3 * 21 + 6 * 5, 9) == Fraction(31, 3)
    # conditional signed involution: flag trace 5; trace on flipped spectral 6-sector 2
    assert 5 - 2 * 2 == 1
    assert Fraction(3 * 21**2 - 1, 2) == 661
    assert (11**2 + 10**2, 2 * 11 * 10) == (221, 220)
    assert 661 == 220 + 49 + 392
    # average of three distinct transvections sharing point, projection overlap 116
    assert Fraction(439 + 5**2, 4) == 116
    assert Fraction(1075**2, 16 * Fraction(220 + 2 * 116, 3) + 777) == Fraction(
        3466875, 9563
    )
    # rank-one covariance correction and selection
    for a in range(22):
        b = 21 - a
        n = 2 * a * b + 49
        psi = 441 + 2 * a * b
        assert psi - n == 392
        assert (n >= 268) == (a in (10, 11))
    for i in range(101):
        w = Fraction(i, 100)
        assert 269 - effective_dimension(w) == 268 * (1 - w) ** 2 / (268 + w * w)
    # Appendix C. Check the two trace formulas at rational sector weights.
    for split in range(22):
        dim = 2 * split * (21 - split)
        for j in range(21):
            u = Fraction(j, 20)
            if dim == 0 and not u:
                continue
            x, y, z = (1 - u) / 21, u / 7, u * (1 - u) / 7
            Hstate = (dim * x + 48 * y + z) ** 2 / (dim * x * x + 48 * y * y + z * z)
            assert Hstate == (dim * (1 - u) + 147 * u - 3 * u * u) ** 2 / (
                dim * (1 - u) ** 2 + 432 * u * u + 9 * u * u * (1 - u) ** 2
            )
            if j == 5:
                assert Hstate == Fraction((4 * dim + 195) ** 2, 16 * dim + 777)


def decimal(value):
    with localcontext() as context:
        context.prec = 85
        return Decimal(value.numerator) / Decimal(value.denominator)


def reconstruct():
    """Section 9. Evaluate the exact indices and electron energy in MeV."""
    H0 = effective_dimension(Fraction(3, 4))
    psi_p0 = (3 * 21**2 - 1) // 2
    psi_e0 = 4 * 6 * (13 * 20 - Fraction(6, 8))
    psi_me = 2 * 6 * 28 * 496 + 14 * psi_p0 - 28
    psi_me_star = (psi_me - psi_e0 / 3) / 12
    denominator = psi_me - 12 * psi_me_star

    psi_p = psi_p0 + 12 * (1 - 1 / H0) / denominator
    mass_ratio = 1 + 1 / psi_p - Fraction(1, 7439)
    c_km = Fraction("299792.458")
    energy_mev = c_km**2 / (psi_me * (1 + 1 / psi_me_star**2)) / 10**6

    assert H0 == Fraction(1155625, 4297)
    assert psi_e0 == 6222 and psi_p0 == 661
    assert (psi_me, psi_me_star, denominator) == (175882, 14484, 2074)
    assert psi_p == 661 + Fraction(12, 2074) * (1 - 1 / H0)
    assert psi_p == Fraction(792138153593, 1198383125)
    assert mass_ratio == Fraction(5900838358491609, 5892715724578327)

    values = (H0, psi_p, mass_ratio, energy_mev)
    expected = (
        "268.93763090528275541075",
        "661.00576440693788975041",
        "1.00137841944070078864",
        "0.51099895069004819577",
    )
    for value, display in zip(values, expected):
        assert format(decimal(value), ".20f") == display
    return values


def print_report(orbits, values):
    H0, psi_p, mass_ratio, energy_mev = values
    print("Structural Origin of Fano Response Geometry  |  Version 1.1")
    print("=" * 85)
    print("\n[1] Binary geometry")
    print("  Orbit size  " + "".join(f"{size:>8}" for size, _ in orbits))
    print("  Span size   " + "".join(f"{span:>8}" for _, span in orbits))
    print("\n[2] Rational reconstruction")
    print(f"  {'Quantity':<11} {'Exact fraction':>45}  {'Decimal':>25}")
    print("  " + "-" * 83)
    for label, value in [
        ("H0", H0),
        ("Psi_p", psi_p),
        ("M_np", mass_ratio),
        ("E_e (MeV)", energy_mev),
    ]:
        print(f"  {label:<11} {str(value):>45}  {decimal(value):>25.20f}")


def atan_small(x):
    """Taylor series for the small arguments used here (0 <= x <= 1/5)."""
    assert 0 <= x <= Decimal("0.2")
    term = x
    total = x
    for j in range(1, 200):
        term *= -(x * x)
        updated = total + term / (2 * j + 1)
        if updated == total:
            return total
        total = updated
    raise ArithmeticError("Arctangent series failed to converge")


def mass_ratios(index):
    """Section 10. Solve only on the prescribed large-root interval."""
    with localcontext() as context:
        context.prec = 85
        # Machin's formula for pi keeps the calculation in the standard library.
        pi = 16 * atan_small(Decimal(1) / 5) - 4 * atan_small(Decimal(1) / 239)
        q    = 2
        R_q  = q + Fraction(1, 6)
        S_q2 = Fraction(496, 6 * q**6)
        C0   = Fraction(25, 2) * (8 * R_q)
        assert 8 * R_q / S_q2 == Fraction(416, 31)
        assert C0 == Fraction(650, 3)
        upper = decimal(C0) / atan_small(2 * pi / 53)
        kappa = decimal(1 + 1 / index - Fraction(1, 7439))
        scale = decimal(8 * R_q / S_q2 * (1 - 1 / index))

        def residual(x):
            f = (
                (3 * kappa - 2) / 4
                + 3 / (4 * x)
                - 2 * scale / x**2
                - x / (4 * (1 + kappa * x))
            )
            return x / upper + f**2 - 1

        low, high = upper / 2, upper
        assert residual(low) < 0 < residual(high)
        for _ in range(265):
            mid = (low + high) / 2
            if residual(mid) < 0:
                low = mid
            else:
                high = mid
        proton = (low + high) / 2
        assert abs(residual(proton)) < Decimal("1e-78")
        return proton, proton * kappa, kappa


def compare_ratios(index):
    """Compare after solving. The three CODATA ratios are correlated."""
    cases = {
        "Base 661": Fraction(661),
        "H = 269": 661 + Fraction(12, 2074) * (1 - Fraction(1, 269)),
        "H = H0": index,
    }
    results = {name: mass_ratios(p) for name, p in cases.items()}
    model = results["H = H0"]
    assert f"{model[0]:.12f}" == "1836.152673426633"
    assert f"{model[1]:.12f}" == "1838.683661967779"

    # NIST, CODATA 2022, https://physics.nist.gov/cuu/Constants/Table/allascii.txt
    reference = [
        ("mp/me", Decimal("1836.152673426"), Decimal("3.2e-8")),
        ("mn/me", Decimal("1838.68366200"), Decimal("7.4e-7")),
        ("mn/mp", Decimal("1.00137841946"), Decimal("4.0e-10")),
    ]
    print("\n[3] Mass ratios  |  z = (model - CODATA 2022) / standard uncertainty")
    print(f"  {'Ratio':<8} {'Model':>21} {'CODATA 2022':>18} {'Relative diff.':>17} {'z':>11}")
    for value, (label, ref, uncertainty) in zip(model, reference):
        z = (value - ref) / uncertainty
        relative = (value - ref) / ref
        print(f"  {label:<8} {value:>21.15f} {ref:>18f} {relative:>+17.6e} {z:>+11.6f}")

    print("\n[4] Effect of the index correction  |  normalized residuals")
    print(f"  {'Case':<12} {'mp/me':>14} {'mn/me':>14} {'mn/mp':>14}")
    for name, values in results.items():
        scores = [(x - y) / u for x, (_, y, u) in zip(values, reference)]
        print(f"  {name:<12}" + "".join(f" {z:>14.6f}" for z in scores))


def sensitivity():
    """Optional comparison. The benchmark does not enter the main calculation."""
    observed = Fraction("1.00137841946")
    sigma = Fraction("0.00000000040")
    cases = [
        (661, 0),
        (661, Fraction(1, 2)),
        (661, Fraction(3, 4)),
        (661, 1),
        (Fraction(1323, 2), Fraction(3, 4)),
        (662, Fraction(3, 4)),
    ]
    print("\n[5] Sensitivity of M_np  |  z = (model - reference) / sigma")
    print(f"  {'Psi_p0':>8} {'w':>6} {'H(w)':>20} {'z':>16}")
    for baseline, weight in cases:
        dim = effective_dimension(Fraction(weight))
        index = baseline + Fraction(12, 2074) * (1 - 1 / dim)
        ratio = 1 + 1 / index - Fraction(1, 7439)
        z = (ratio - observed) / sigma
        print(
            f"  {str(baseline):>8} {str(weight):>6} {decimal(dim):>20.12f} {decimal(z):>+16.8f}"
        )


def check_extension(group, index):
    """Sections 11-13. Compute the new quantities separately."""
    F, D = Fraction, Decimal
    t, r = 7, 2
    nminus = t*(r-1)+r*(t-1)
    nplus = t*t+r*r
    assert (nminus, nplus, nplus+nminus, nplus-nminus) == (19, 53, 72, 34)
    # Group-average trace on the operator space.
    fixed = [sum(apply_matrix(g, p) == p for p in points) for g in group]
    for moving, count in [(False, nplus), (True, 10)]:
        chars = [(h if moving else t)+r*(h-1) for h in fixed]
        assert sum(v*v for v in chars) == len(group)*count
    pairs = [(i, j) for i in range(65) for j in range(65)
             if (2**(i+1)-1)**2 == 2*(3*2**j)+1]
    assert pairs == [(2, 3)]
    g = F(2**3-1, 3*2**3+1)
    km = 13**2+g
    assert km == 8*F(23, 5)**2 == F(4232, 25)
    def coeff(x):
        return F(3*x, 2)+F(2, 3)
    cp = coeff(12**2)
    ct = coeff(121*120//2-2)
    assert cp == F(650, 3)
    d1 = nplus+1+6**2-1
    d2 = nminus**2+7-1
    assert ct == F(d1*d2, 3) == F(32663, 3)
    with localcontext() as ctx:
        ctx.prec = 85
        pi = 16*atan_small(D(1)/5)-4*atan_small(D(1)/239)
        def theta(n):
            u = 2*pi/n
            return 2*atan_small(u/(1+(1+u*u).sqrt()))
        proton, neutron, k = mass_ratios(index)
        alpha_inv = proton/decimal(F(416,31)*(1-1/index))
        mu = D('1.5')*alpha_inv*decimal(1+1/km)
        tau = decimal(ct)*theta(nminus)
        alt = decimal(cp/(1+(F(3,2)*(km+179))**-2))/theta(nplus)
        assert abs(theta(nplus)-atan_small(2*pi/53)) < D('1e-80')
        assert abs(tau*theta(nminus)**-1-decimal(ct)) < D('1e-78')
        print("\nVersion 1.1 | separate retrospective checks")
        for name, val, ref, unc, expected in [
            ('mp/me',proton,'1836.152673426','3.2e-8','1836.152673426633111'),
            ('mn/me',neutron,'1838.68366200','7.4e-7','1838.683661967779108'),
            ('1/alpha',alpha_inv,'137.035999177','2.1e-8','137.035999177034716'),
            ('mmu/me',mu,'206.7682827','4.6e-6','206.768282784724758'),
            ('mtau/me',tau,'3477.23','0.23','3477.229419365928259'),
            ('alternate mp/me',alt,'1836.152673426','3.2e-8','1836.152673426807129')]:
            assert format(val,'.15f') == expected
            print(f"{name:17} {val:.15f} z={(val-D(ref))/D(unc):+.6f}")
        print("Alternative - baseline, in reference uncertainty units:",
              format((alt-proton)/D('3.2e-8'),'.9f'))
        print("Tau without the -2 argument shift:",
              format(decimal(coeff(7260))*theta(19),'.9f'))
        print("Muon without g:",format(D('1.5')*alpha_inv*(1+D(1)/169),'.9f'))


# Independent review checks (finite tests supplement the analytic proofs).
def check_review_additions():
    print("\nIndependent review verification")
    with localcontext():
        from fractions import Fraction as F
        from itertools import combinations, product
        from collections import Counter
        from math import comb
        from decimal import Decimal as D, getcontext
        getcontext().prec=85

        def snr(t,k):
            a=2*(t-1); b=t*(k-2)+1
            return F((a-b)**2,2*b)
        hits=[(t,k) for t in range(3,101) for k in range(2,t) if snr(t,k)==1]
        assert hits==[(7,3)]
        assert min(abs(1-snr(t,k)) for t in range(3,101) for k in range(2,t) if (t,k)!=(7,3))==F(5,14)
        def squares(blocks):
            return sum(comb(len(set(a)&set(b)),2) for a,b in combinations(blocks,2))
        fano=['012','034','056','135','146','236','245']
        counter=['123','014','235','346','045','156','026']
        assert (squares(fano),squares(counter))==(0,2)
        print("SNR selection, exact gap, square extremizers:",hits,F(5,14),0,2)

        # Fano transvections and binary trace-zero evaluation kernels.
        pts=tuple(range(1,8)); dot=lambda p,l:(p&l).bit_count()%2
        flags=[(p,l) for p,l in product(pts,repeat=2) if not dot(p,l)]
        assert len(flags)==21
        def mv(cols,v):
            r=0
            for j,a in enumerate(cols):
                if v&(1<<j):r^=a
            return r
        def mul(a,b):return tuple(mv(a,x) for x in b)
        def xor(a,b):return tuple(x^y for x,y in zip(a,b))
        G=[a for a in product(range(8),repeat=3) if len({mv(a,v) for v in range(8)})==8]
        I=(1,2,4); inv={g:next(h for h in G if mul(g,h)==I) for g in G}
        C={a for a in product(range(8),repeat=3) if sum((a[i]>>i)&1 for i in range(3))%2==0}
        assert len(G)==168 and len(C)==256
        for p in pts:
            K={m for m in C if mv(m,p)==0}
            ranks=Counter((len({mv(m,x) for x in range(8)})).bit_length()-1 for m in K)
            assert ranks=={0:1,1:9,2:22}
            assert all(sum(mv(m,q)==0 for m in K)==4 for q in pts if q!=p)
        unseen=C-{(0,0,0)}; orbits=[]
        while unseen:
            m=min(unseen); O={mul(mul(g,m),inv[g]) for g in G}
            seen={(0,0,0)}
            for x in O:seen|={xor(y,x) for y in tuple(seen)}
            assert seen==C
            unseen-=O;orbits.append(len(O))
        assert sorted(orbits)==[21,24,28,42,56,84]
        print("Fano point ranks and conjugacy-orbit spans:",sorted(orbits))

        # Joint period ranks, conditional rank threshold, covariance and averaging.
        L=66960
        joint=Counter((int(x%240==0 and x%2160!=0),int(x%7440==0)) for x in range(L))
        assert joint=={(0,0):66711,(1,0):240,(1,1):8,(0,1):1}
        assert (L//248-1,L//9-1)==(269,7439)
        dims=sorted({2*m*(21-m)+49 for m in range(22)},reverse=True)
        assert dims[:2]==[269,265]
        # Sharpness: the unbalanced 12+9 split with identity response
        # has H=265 and negative tensor rank 657, not 661.
        h_unbalanced=2*12*9+49
        assert F(h_unbalanced**2,h_unbalanced)==265
        assert (3*21**2-(12-9)**2)//2==657
        H=F(1075,4)**2/F(4297,16)
        assert H==F(1155625,4297)
        Havg=F(1075,4)**2/(F(220+2*116,3)+48+F(9,16))
        assert Havg==F(3466875,9563)
        psi=661+F(12,2074)*(1-1/H)
        assert psi==F(792138153593,1198383125)
        print("rank threshold is H>265; joint ranks, H0 and averaged H:",dict(joint),H,Havg)

        # Independent decimal arithmetic and Newton iterations for the selected branch.
        def atan(x):
            return sum((-1)**j*x**(2*j+1)/D(2*j+1) for j in range(140))
        def dec(x):return D(x.numerator)/D(x.denominator)
        pi=16*atan(D(1)/5)-4*atan(D(1)/239)
        theta=lambda N,eta=D(1):atan(2*pi/(D(N)*eta))
        k=dec(1+1/psi-F(1,7439)); B=dec(F(416,31)*(1-1/psi)); Cp=dec(F(650,3)); Ct=dec(F(32663,3))
        def f(x):return (3*k-2)/4+3/(4*x)-2*B/x**2-x/(4*(1+k*x))
        def df(x):return -3/(4*x*x)+4*B/x**3-1/(4*(1+k*x)**2)
        def root(eta):
            U=Cp/theta(53,eta); x=U
            for i in range(15): x-=(x/U+f(x)**2-1)/(1/U+2*f(x)*df(x))
            assert U/2<x<U and abs(x/U+f(x)**2-1)<D('1e-78')
            return x,U
        mp,U=root(D(1)); mn=k*mp; alpha=mp/B
        mu=D(3)/2*alpha*(1+dec(F(25,4232)))
        tau=Ct*theta(19)
        for name,val,expected in [('mp/me',mp,'1836.152673426633111'),('mn/me',mn,'1838.683661967779108'),('alpha inverse',alpha,'137.035999177034716'),('mu/me',mu,'206.768282784724758'),('tau/me',tau,'3477.229419365928259')]:
            assert abs(val-D(expected))<D('1e-14')
            print(name, f'{val:.18f}')
        def ell(N):
            u=2*pi/D(N)
            return u/((1+u*u)*atan(u))
        L53,L19=ell(53),ell(19)
        Lp=L53/(1+2*U*f(mp)*df(mp))
        assert 0<1+2*U*f(mp)*df(mp)<1 and Lp>L53>L19
        eps=D('1e-20')
        mplus,_=root(1+eps);mminus,_=root(1-eps)
        fd=((mplus*theta(19,1+eps)).ln()-(mminus*theta(19,1-eps)).ln())/((1+eps).ln()-(1-eps).ln())
        assert abs(fd-(Lp-L19))<D('1e-37')
        print("L53, L19, implicit proton sensitivity, product sensitivity:")
        print(*(f'{x:.15f}' for x in [L53,L19,Lp,Lp-L19]))
        print("all independent checks passed")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable verification.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sensitivity", action="store_true", help="Show six comparison cases"
    )
    args = parser.parse_args()
    check_graphs()
    group, inverses, flags, orbits = check_cycles()
    check_flag_actions(group, inverses, flags)
    check_projections()
    check_covariance()
    values = reconstruct()
    print_report(orbits, values)
    compare_ratios(values[1])
    check_extension(group, values[1])
    if args.sensitivity:
        sensitivity()
    check_review_additions()
    print("\nAll checks passed.")
    print("=" * 85)


if __name__ == "__main__":
    main()
