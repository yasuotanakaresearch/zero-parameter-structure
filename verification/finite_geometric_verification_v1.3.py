#!/usr/bin/env python3
"""Exact checks for the finite-geometric and perfect-number realization.

The analytic proofs are given in the manuscript. This script provides
reproducibility checks for the product-map gcd criterion, the perfect-number
subsector, the finite-geometric search, inclusion-exclusion cardinalities,
finite flags, orbit-stabilizer counts, and the derived X/Y structural-level
coordinate table.

Version 1.3 (retaining the Version 1.2 convention):
    q -> (X, Y) -> (P, R(n), S(n))

The finite-geometric realization is treated as an independent consistency
check rather than as the primary definition of R(n) and S(n).

All decisive calculations use integers or fractions.

Integrated verification: the original Version 1.3 checks are retained in
full, followed by the independently implemented review checks.
Run with Python 3.10+ and assertions enabled (without -O).
"""

from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, prod

if not __debug__:
    raise RuntimeError("Run without -O to enable assertions.")


# ---------------------------------------------------------------------
# 0. Primary structural definitions used in Version 1.2
# ---------------------------------------------------------------------
q = 2
q_sharp = q + 1


def X(n: int, s: int = 0) -> int:
    if n < 0:
        raise ValueError("X structural level n must be >= 0")
    return q_sharp * q**n + s


def X_flat(n: int) -> int:
    return X(n) - 1


def X_sharp(n: int) -> int:
    return X(n) + 1


def Y(n: int) -> int:
    if n < 0:
        raise ValueError("Y structural level n must be >= 0")
    return q**(n + 1) - 1


def P(n: int) -> int:
    value = Fraction(X(n) * Y(n), q_sharp)
    assert value.denominator == 1
    return value.numerator


def R_map(n: int) -> Fraction:
    return Fraction(q * X_sharp(n), X(n))


def S_map(n: int) -> Fraction:
    return Fraction(q * Y(n), X(n))


assert (q, q_sharp) == (2, 3)
assert (X(0), Y(0)) == (3, 1)

P1, P2, P3 = P(1), P(2), P(4)
R_xy = R_map(q)
S_xy = S_map(q**2)

assert (P1, P2, P3) == (6, 28, 496)
assert R_xy == Fraction(13, 6)
assert S_xy == Fraction(31, 24)
assert Fraction(q, 1) / S_xy == Fraction(X(q**2), Y(q**2))

print("primary structural values:")
print(f"  (q, q_sharp)=({q}, {q_sharp})")
print(f"  (P1, P2, P3)=({P1}, {P2}, {P3})")
print(f"  R(q)={R_xy}, S(q^2)={S_xy}")


# ---------------------------------------------------------------------
# 1. Product-map gcd criterion
# ---------------------------------------------------------------------
def G_P(n: int) -> int:
    if n < 1:
        raise ValueError("G_P is defined here for n >= 1")
    previous_product = prod(P(k) for k in range(1, n))
    return gcd(P(n), previous_product)


def P_over_G(n: int) -> int:
    return P(n) // G_P(n)


expected_gcd_rows = [
    (1, 6, 1, 6),
    (2, 28, 2, 14),
    (3, 120, 24, 5),
    (4, 496, 16, 31),
    (5, 2016, 2016, 1),
    (6, 8128, 64, 127),
    (7, 32640, 1920, 17),
    (8, 130816, 1792, 73),
]

gcd_rows = [(n, P(n), G_P(n), P_over_G(n)) for n in range(1, 9)]
assert gcd_rows == expected_gcd_rows

print("product-map gcd values:")
for n, p_value, g_value, quotient in gcd_rows:
    print(f"  n={n}: P={p_value}, G_P={g_value}, P/G_P={quotient}")

# This finite scan is only a reproducibility check; the manuscript proves
# the all-n statement analytically.
verification_limit = 128
unity_indices = [n for n in range(2, verification_limit + 1) if P_over_G(n) == 1]
print("unique P/G_P=1 in verification range:", unity_indices)
assert unity_indices == [5]

# Consecutive values before the unique equality and the perfect subsector.
assert tuple(P(n) for n in range(1, 5)) == (6, 28, 120, 496)
assert (P(1), P(2), P(4)) == (6, 28, 496)
assert P(3) == 120

# Direct factor containment at n=5.
assert P(5) == 2**5 * 3**2 * 7
assert prod(P(k) for k in range(1, 5)) % P(5) == 0
assert G_P(5) == P(5)
assert P_over_G(5) == 1

# Internal numerical coincidence of the selected index.
assert 5 == P(1) - 1 == q + q_sharp == q**2 + 1



def gl_order(a: int, q_value: int) -> int:
    return prod(q_value**a - q_value**i for i in range(a))


def agl_order(a: int, q_value: int) -> int:
    return q_value**a * gl_order(a, q_value)


def shell(q_value: int, b: int, c: int) -> int:
    return q_value**c - q_value**b


# ---------------------------------------------------------------------
# 2. Finite sanity check of the shell-symmetry uniqueness theorem
# ---------------------------------------------------------------------
solutions = []
for q_value in range(2, 33):
    for a in range(1, 7):
        for b in range(a + 1, 22):
            for c in range(b + 1, 28):
                if shell(q_value, b, c) == agl_order(a, q_value):
                    solutions.append(
                        (q_value, a, b, c, shell(q_value, b, c))
                    )

print("shell=symmetry solutions:", solutions)
assert solutions == [(2, 2, 3, 5, 24)]

q_fg, a, b, c = 2, 2, 3, 5
assert q_fg == q


# ---------------------------------------------------------------------
# 3. Mersenne cores and the first three even perfect numbers
# ---------------------------------------------------------------------
def mersenne(p: int) -> int:
    return 2**p - 1


def even_perfect(p: int) -> int:
    return 2 ** (p - 1) * mersenne(p)


selected_exponents = (a, b, c)
selected_perfect = [(p, even_perfect(p)) for p in selected_exponents]
print("selected perfect numbers:", selected_perfect)
assert selected_perfect == [(2, 6), (3, 28), (5, 496)]

P1_fg, P2_fg, P3_fg = (value for _, value in selected_perfect)
M2, M3, M5 = mersenne(2), mersenne(3), mersenne(5)

assert (P1_fg, P2_fg, P3_fg) == (P1, P2, P3)
assert (M2, M3, M5) == (3, 7, 31)
assert P1_fg == comb(2**2, 2)
assert P2_fg == comb(2**3, 2)
assert P3_fg == comb(2**5, 2)
assert M5 == M2 + 2**2 * M3
assert M3 == P1_fg + 1
assert P2_fg == q**2 * (P1_fg + 1)


# ---------------------------------------------------------------------
# 4. Unified support counts and inclusion-exclusion
# ---------------------------------------------------------------------
# A ~= F_2^2 and B ~= F_2^3. In A x B define
# calX = (A \ {0}) x B and calY = A x (B \ {0}).
# Only cardinalities are required for the paper's normalization.
calX_count = (q**a - 1) * q**b
calY_count = q**a * (q**b - 1)
union_count = q ** (a + b) - 1
intersection_count = (q**a - 1) * (q**b - 1)

print(
    f"support counts: calX={calX_count}, calY={calY_count}, "
    f"union={union_count}, intersection={intersection_count}"
)

assert a + b == c
assert c - b == a
assert calX_count == shell(q, b, c) == 24
assert calY_count == P2 == 28
assert union_count == M5 == 31
assert intersection_count == M2 * M3 == 21
assert calX_count + calY_count == union_count + intersection_count

# Finite-geometric ratios are kept separate from the primary X/Y definitions.
R_fg = Fraction(calX_count + calY_count, calX_count)
S_fg = Fraction(union_count, calX_count)
R_minus_S_fg = Fraction(intersection_count, calX_count)

assert R_fg == S_fg + R_minus_S_fg
assert R_fg == Fraction(13, 6)
assert S_fg == Fraction(31, 24)
assert R_minus_S_fg == Fraction(7, 8)

# Independent consistency with the Version 1.2 structural definitions.
assert R_fg == R_xy
assert S_fg == S_xy
assert R_minus_S_fg == R_xy - S_xy

# Equivalent perfect-number closure forms used in the manuscript.
assert R_xy == Fraction(q, 1) + Fraction(1, P1)
assert R_xy - S_xy == Fraction(P2, q**5)
assert S_xy == Fraction(P3, P1 * q**6)

print(
    f"ratio agreement: R_xy={R_xy}, R_fg={R_fg}, "
    f"S_xy={S_xy}, S_fg={S_fg}"
)

# Structural decomposition: the apparently different perfect-number
# denominators reduce to the same q^3 normalization.
assert R_xy - S_xy == Fraction(M3, q**3)
assert S_xy == Fraction(M5, M2 * q**3)
assert R_xy == Fraction(M2 * M3 + M5, M2 * q**3)

print(
    "common q^3 normalization: "
    f"R(q)-S(q^2)={Fraction(M3, q**3)}, S(q^2)={Fraction(M5, M2 * q**3)}"
)


# ---------------------------------------------------------------------
# 5. Flag cardinalities in F_2^5
# ---------------------------------------------------------------------
def add(x, y):
    return tuple(u ^ v for u, v in zip(x, y))


def span(vectors, n):
    out = {(0,) * n}
    for v in vectors:
        out |= {add(x, v) for x in list(out)}
    return frozenset(out)


def k_subspaces(n, k):
    nonzero = [v for v in product((0, 1), repeat=n) if any(v)]
    spaces = set()
    for basis in combinations(nonzero, k):
        s = span(basis, n)
        if len(s) == 2**k:
            spaces.add(s)
    return spaces


v5 = frozenset(product((0, 1), repeat=5))
sub3 = k_subspaces(5, 3)
profiles = set()
flag_count = 0
for u3 in sub3:
    nz = [v for v in u3 if any(v)]
    sub2 = set()
    for x, y in combinations(nz, 2):
        u2 = span((x, y), 5)
        if len(u2) == 4 and u2.issubset(u3):
            sub2.add(u2)
    for u2 in sub2:
        flag_count += 1
        profiles.add((len(u2) - 1, len(u3 - u2), len(v5 - u3)))

print("flags F2^2 < F2^3 < F2^5:", flag_count)
print("layer profiles:", sorted(profiles))
assert flag_count == 1085
assert profiles == {(3, 4, 24)}


# ---------------------------------------------------------------------
# 6. GL(3,2), line stabilizer, and the 12 x 2 = 24 action
# ---------------------------------------------------------------------
def rank_mod2(matrix):
    mat = [list(row) for row in matrix]
    r = 0
    m, n = len(mat), len(mat[0])
    for col in range(n):
        pivot = next((i for i in range(r, m) if mat[i][col]), None)
        if pivot is None:
            continue
        mat[r], mat[pivot] = mat[pivot], mat[r]
        for i in range(m):
            if i != r and mat[i][col]:
                mat[i] = [x ^ y for x, y in zip(mat[i], mat[r])]
        r += 1
    return r


def mat_vec(matrix, vector):
    return tuple(
        sum(matrix[i][j] * vector[j] for j in range(len(vector))) % 2
        for i in range(len(matrix))
    )


def all_gl(n):
    mats = []
    for bits in product((0, 1), repeat=n*n):
        matrix = tuple(tuple(bits[i*n:(i+1)*n]) for i in range(n))
        if rank_mod2(matrix) == n:
            mats.append(matrix)
    return mats


gl3 = all_gl(3)
u2 = frozenset((x, y, 0) for x, y in product((0, 1), repeat=2))
u3 = frozenset(product((0, 1), repeat=3))
x_layer = frozenset(u3 - u2)
directions = frozenset(v for v in u2 if v != (0, 0, 0))
updates = tuple((x, d) for x in x_layer for d in directions)

line_stab = [
    m for m in gl3
    if frozenset(mat_vec(m, v) for v in u2) == u2
]

seed = updates[0]
orbit = {
    (mat_vec(m, seed[0]), mat_vec(m, seed[1]))
    for m in line_stab
}
stabilizer = [
    m for m in line_stab
    if (mat_vec(m, seed[0]), mat_vec(m, seed[1])) == seed
]

print("|GL(3,2)|:", len(gl3))
print("line stabilizer:", len(line_stab))
print("directed-update orbit:", len(orbit))
print("single-update stabilizer:", len(stabilizer))
assert len(gl3) == 168
assert len(line_stab) == 24
assert len(updates) == 12
assert len(orbit) == 12
assert len(stabilizer) == 2
assert len(line_stab) == len(orbit) * len(stabilizer)


# ---------------------------------------------------------------------
# 7. Finite-geometric X/Y structural-level mapping
# ---------------------------------------------------------------------
xy_table = [
    (n, X_flat(n), X(n), X_sharp(n), Y(n))
    for n in range(0, 5)
]
expected_xy_table = [
    (0, 2, 3, 4, 1),
    (1, 5, 6, 7, 3),
    (2, 11, 12, 13, 7),
    (3, 23, 24, 25, 15),
    (4, 47, 48, 49, 31),
]

print("XY structural-level table:", xy_table)
assert xy_table == expected_xy_table

for n in range(0, 5):
    assert X(n) == shell(2, n, n + 2)
    assert X_flat(n) == X(n) - 1
    assert X_sharp(n) == X(n) + 1
    assert Y(n) == 2**(n + 1) - 1

for n in range(0, 4):
    assert X(n + 1) == 2 * X(n)
    assert X_flat(n + 1) == 2 * X_flat(n) + 1
    assert X_sharp(n + 1) == 2 * X_sharp(n) - 1
    assert Y(n + 1) == 2 * Y(n) + 1

assert X(1) == 6
assert X(2) == len(updates) == 12
assert X(3) == shell(2, 3, 5) == 24
assert Y(4) == 2**5 - 1 == 31

# Direct Version 1.2 X/Y evaluations.
assert R_map(q) == Fraction(q * X_sharp(q), X(q)) == R_xy
assert S_map(q**2) == Fraction(q * Y(q**2), X(q**2)) == S_xy
assert Fraction(q, 1) / S_xy == Fraction(X(q**2), Y(q**2))

# Cross-level identities are retained only as secondary consistency checks.
assert Fraction(X_sharp(2), X(1)) == R_xy
assert Fraction(Y(4), X(3)) == S_xy

print("XY finite-geometric mapping checks passed")

# Version 1.3: independent indices and consecutive-level identities.
levels = range(65)
pairs = [(n, m) for n in levels for m in levels
         if Y(n)**2 + X(m)**2 == X_sharp(m)**2]
assert pairs == [(2, 3)]
for n in levels:
    x, z, y = X(n), X(n + 1), Y(n)
    D = y**2 - 2*z - 1
    H = Fraction((y + 1)*(z - 1)**2 - y, z + 1) - (x + 1)**2
    assert 4*H == 3*D
    assert (H == 0) == (n == 2)

g = Fraction(Y(2), X_sharp(3))
assert g == Fraction(7, 25) == Fraction(8, 25)*(R_xy - S_xy)
assert X_sharp(2)**2 + g == 8*Fraction(X_flat(3), 5)**2 == Fraction(4232, 25)
for leg, side in [(5, 12), (7, 24), (29, 420), (41, 840)]:
    assert leg**2 + side**2 == (side + 1)**2
assert 9**2 < 2*X(4) + 1 < 10**2
print("triangle pairs (0..64):", pairs)
print("4H = 3D (0..64) verified, g =", g)

# Part IV: reciprocal weights and exact coefficient values.
def I(x, y):
    return Fraction(q_sharp, q)*x + Fraction(q, q_sharp)*y


assert I(1, 1) == R_xy == Fraction(13, 6)
C_p = I(X(2)**2, 1)
pair_count = comb(X_flat(2)**2, 2)
assert pair_count == 7260
C_tau = I(pair_count - q, 1)
assert C_p == 100*R_xy == Fraction(650, 3)
assert C_tau == I(7258, 1) == Fraction(32663, 3)
print("I(1,1) =", I(1, 1), "C_p =", C_p, "C_tau =", C_tau)

print("original exact verification checks passed")

# ---------------------------------------------------------------------
# 8. Independent review verification
# ---------------------------------------------------------------------
def verify_review_additions():
    from fractions import Fraction as F
    from itertools import combinations, product
    from math import gcd, prod

    def X(n): return 3*2**n
    def Y(n): return 2**(n+1)-1
    def P(n): return 2**n*Y(n)

    prev=1
    hits=[]
    for n in range(1,129):
        v=P(n); g=gcd(v,prev)
        if v==g: hits.append(n)
        prev*=v
    assert hits==[5]
    print("product GCD, n=1..128:",hits)
    assert [sum(d for d in range(1,P(n)) if P(n)%d==0)==P(n) for n in range(1,5)]==[True,True,False,True]

    tri=[(n,m) for n,m in product(range(65),repeat=2) if Y(n)**2+X(m)**2==(X(m)+1)**2]
    assert tri==[(2,3)]
    for n in range(65):
        x,z,y=X(n),X(n+1),Y(n)
        D=y*y-2*z-1
        H=F((y+1)*(z-1)**2-y,z+1)-(x+1)**2
        assert 4*H==3*D
    print("triangle pairs, n,m=0..64:",tri, "; 4H=3D verified")

    R=F(2*(X(2)+1),X(2)); S=F(2*Y(4),X(4))
    I=lambda x,y:F(3,2)*x+F(2,3)*y
    assert (R,S,R-S,I(1,1),I(144,1),I(7258,1))==(F(13,6),F(31,24),F(7,8),F(13,6),F(650,3),F(32663,3))
    print("ratios and coefficients verified")

    # The shell equality forces b=a(a+1)/2 for prime-power Q.
    # Bounded check of the reduced equation even for arbitrary integral Q.
    sh=[]
    for Q in range(2,33):
        for a in range(2,13):
            b=a*(a+1)//2
            rhs=prod(Q**j-1 for j in range(1,a+1))
            for d in range(1,b):
                if Q**d-1==rhs: sh.append((Q,a,b,b+d))
    assert sh==[(2,2,3,5)]
    print("shell equation, Q=2..32 and a=2..12:",sh)

    def span(gens):
        s={0}
        for v in gens: s |= {x^v for x in tuple(s)}
        return frozenset(s)

    V2={span(g) for g in combinations(range(1,32),2)}
    V3={s for g in combinations(range(1,32),3) if len(s:=span(g))==8}
    assert len(V2)==155 and len(V3)==155
    flags=sum(u<=v for u in V2 for v in V3)
    assert flags==1085
    print("actual nested binary-subspace flags:",flags)

    # Linear group and stabilizer orbit on (outside point, inside nonzero direction).
    def tx(cols,v):
        out=0
        for k,a in enumerate(cols):
            if v & (1<<k): out^=a
        return out
    G=[g for g in product(range(1,8),repeat=3) if len(span(g))==8]
    U={0,1,2,3}
    stab=[g for g in G if {tx(g,v) for v in U}==U]
    orbit={(tx(g,4),tx(g,1)) for g in stab}
    assert (len(G),len(stab),len(orbit),sum(tx(g,4)==4 and tx(g,1)==1 for g in stab))==(168,24,12,2)
    print("GL(3,2), subspace stabilizer, orbit, pair stabilizer:",168,24,12,2)

    # The two axioms + unit excess + junction alone do not imply multiplication.
    update=lambda z:z+1
    ym1=1; y0t=update(ym1); y1t=update(y0t)
    y0=y0t-1; y1=y1t-1; x0=y1
    assert (y0,x0,update(x0))==(1,2,3)
    assert update(1)==2 and update(2)!=2*2
    print("nonmultiplicative control: unit excess preserved, junction X(0)=2")
    print("all independent exact checks passed")


verify_review_additions()
print("all exact verification checks passed")
