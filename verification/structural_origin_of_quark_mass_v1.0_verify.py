"""Structural Origin of Quark Mass Hierarchy v1.0 | Yasuo Tanaka

Run without arguments for the exact selection, masses and two CKM cases.
--full recomputes all 108 cases. No CSV or local Python modules are required.
--mass-only works with the Python standard library.
--review adds independent direct-eigenvector CKM checks (requires SciPy).
"""

import argparse
import csv
import itertools
import multiprocessing as mp
import os
from fractions import Fraction as F
from itertools import permutations
from math import pi, sqrt, isclose
from pathlib import Path

# Numerical dependencies are optional for the exact and mass checks.
try:
    import numpy as np
    import mpmath as m
except ImportError:
    np = None


# Appendix B, generation order (u,d,c,s,t,b). t and b are in GeV.
R, S = F(13, 6), F(31, 24)
B, DOWN = 3 * R**2 * S, 8 * R / S
M = 0.510998950690048 * B
OFFSETS = [1 / (2 * R), F(1, 2), F(1, 2), -F(1, 4), 1 / (2 * R), F(1, 2)]


def masses(h):
    E = [1 + h, 1, 1, 1, 1 - h, 1]
    K = [i // 2 + c * e for i, (c, e) in enumerate(zip(OFFSETS, E))]
    assert sum(E) == 6 and K[0] + K[4] == F(32, 13)
    return [
        M * k * (DOWN if i % 2 else pi * R * DOWN) ** (i // 2) / (1000 if i >= 4 else 1)
        for i, k in enumerate(K)
    ]


def check_masses():
    for h in (F(0), F(1, 40)):
        m = masses(h)
        print("h =", h, dict(zip("udcstb", m)))
        for top, w in [(172.56, 0.31), (172.57, 0.29)]:
            ref = [2.16, 4.70, 1273, 93.5, top, 4.183]
            widths = [0.07, 0.07, 4.6, 0.8, w, 0.007]
            z = [(x - y) / s for x, y, s in zip(m, ref, widths)]
            rms = sqrt(sum(t * t for t in z) / 6)
            print(top, "residuals", z, "RMS", rms)
            expected = 0.3991 if h else (0.6863 if w == 0.31 else 0.7099)
            assert isclose(rms, expected, abs_tol=0.00005)


def exact_selection():
    Q = "uctdsb"
    C = [F(3, 13), F(1, 2), F(3, 13), F(1, 2), -F(1, 4), F(1, 2)]
    K = [i % 3 + c for i, c in enumerate(C)]
    flags = [
        (x, y)
        for x in range(1, 8)
        for y in range(1, 8)
        if bin(x & y).count("1") % 2 == 0
    ]
    assert len(flags) == 21 and all(
        sum(x == p for x, y in flags) == 3 for p in range(1, 8)
    )
    d = len(flags) - 1
    assert [r * d for r in [1, 2, 4]] == [20, 40, 80]
    L = 2 * d

    def candidates(L):
        for i, j in permutations(range(6), 2):
            h = [F((k == i) - (k == j), L) for k in range(6)]
            v = [x * y for x, y in zip(h, C)]
            if sum(v):
                continue
            assert not sum(h)
            energy = sum(x * x for x in v)
            change = sum(2 * a * b + b * b for a, b in zip(K, v))
            yield Q[i] + Q[j], energy, change, [1 + x for x in h]

    rows = list(candidates(L))
    assert len(rows) == 8
    assert set(
        x[0] for x in rows if abs(Q.index(x[0][0]) % 3 - Q.index(x[0][1]) % 3) == 2
    ) == {"ut", "tu", "db", "bd"}
    assert {a for a, b, c, e in rows if b == min(x[1] for x in rows)} == {"ut", "tu"}
    chosen = [(a, e) for a, b, c, e in rows if b == min(x[1] for x in rows) and c < 0]
    assert chosen == [("ut", [F(41, 40), 1, F(39, 40), 1, 1, 1])]
    assert min(rows, key=lambda r: r[2])[0] == "db"
    assert F(3, 13) * F(41, 40) + F(89, 40) == F(32, 13)
    for n in range(2, 1001):
        assert ((3 * (n - 1)) % 13 == 0) == (n % 13 == 1)
    print("Exact selection (u,c,t,d,s,b)", chosen)
    return L


# HQ17. Each process has its own state for the current mass assignment.
if np is not None:
    p = 1147 / 24192
    P = np.diag(np.exp(1j * np.array([-np.pi / 2 - p, 0, p])))
    m.mp.dps = 29
    p = m.mpf(1147) / 24192
    Q = m.diag([m.exp(-1j * (m.pi / 2 + p)), 1, m.exp(1j * p)])
    low = np.array([172400, 4180, 1270, 93, 4.67, 2.16])
    high = np.array([168260, 2839, 620, 53.16, 2.67, 1.23])
    C = np.array(
        [
            [1, -0.000044, -0.00000041, 0, 0, 0],
            [-0.02, 1.2, -0.00000041, 0, 0, 0],
            [-0.033, -0.026, 1.4, 0, 0, 0],
            [-0.033, -0.013, -0.00000041, 1, 0, 0],
            [-0.033, -0.013, -0.00000041, 0, 1, 0],
            [-0.033, -0.013, -0.00000041, 0, 0, 1],
        ]
    )

    def run(x):
        return high * (1 + C @ (x / low - 1))

    # signed integer label -N means 1-1/N, +N means 1+1/N, zero means unity
    obsref = np.array([172560, 4183, 1273, 93.5, 4.7, 2.16])
    err = np.array([310, 7, 4.6, 0.8, 0.07, 0.07])
    eps = np.array([float(OFFSETS[i]) for i in (4, 5, 2, 3, 1, 0)])
    generation = np.array([2, 2, 1, 1, 0, 0])

    # Retain the original floating-point operation order for CSV reproducibility.
    r, s = float(R), float(S)
    A = 8 * r / s
    U0 = 0.510998950690048 * 3 * r**2 * s
    scale = U0 * np.array([(np.pi * r * A) ** 2, A**2, np.pi * r * A, A, 1, 1])


def base(r, b, C):
    a = r * b
    return np.array(
        [
            [0, np.sqrt(a * b / C), 0],
            [
                np.sqrt(a * b / C),
                1 + a - b - C,
                np.sqrt((C - a) * (C + b) * (1 - C) / C),
            ],
            [0, np.sqrt((C - a) * (C + b) * (1 - C) / C), C],
        ]
    )


def build(R, t):
    A = R[0, 1] * t[0]
    z = 0.001 * complex(*t[1:])
    if A * A + abs(z) ** 2 >= R[1, 2] ** 2 + R[0, 1] ** 2:
        raise ValueError("Outside real B domain")
    B = np.sqrt(R[1, 2] ** 2 + R[0, 1] ** 2 - A * A - abs(z) ** 2)
    return np.array([[0, A, z], [A, R[1, 1], B], [z.conjugate(), B, R[2, 2]]])


def calc(t):
    X, Y = build(U, t[:3]), build(D, t[3:])
    L, R = [np.linalg.eigh(H)[1][:, [1, 0, 2]] for H in (X, Y)]
    v = L.conj().T @ P @ R
    j = (v[0, 1] * v[1, 2] * v[0, 2].conj() * v[1, 1].conj()).imag
    phase = np.angle(
        -v[0, 0] * v[0, 2].conj() * v[1, 0].conj() * v[1, 2]
        - abs(v[0, 0] * v[0, 2] * v[1, 2]) ** 2 / (1 - abs(v[0, 2]) ** 2)
    )
    return X, Y, v, j, phase


# spectral projectors, signed spectrum; no diagonalization
def project(t, r, b, c):
    a = r * b
    k, x, y = t
    A0 = m.sqrt(a * b / c)
    A = k * A0
    z = m.mpc(x, y) / 1000
    B = m.sqrt((c - a) * (c + b) * (1 - c) / c + A0**2 - A * A - abs(z) ** 2)
    H = m.matrix([[0, A, z], [A, 1 + a - b - c, B], [m.conj(z), B, c]])

    def proj(i, j, k):
        return (H - j * m.eye(3)) * (H - k * m.eye(3)) / ((i - j) * (i - k))

    return (
        m.re(m.det(H)) / (-a * b) - 1,
        proj(a, -b, 1),
        proj(-b, 1, a),
        proj(1, a, -b),
        H * H,
    )


def tr(H):
    return sum(H[i, i] for i in range(3))


def obs(t):
    g, u, c, h, X = project(t[:3], ru, rc, m.mpf(43) / 56)
    f, d, s, b, Y = project(t[3:], rd, rs, m.mpf(41) / 56)
    d, s, b, Y = [Q * M * Q.H for M in (d, s, b, Y)]
    return [
        g,
        f,
        m.re(tr(u * s)),
        m.re(tr(u * b)),
        m.im(tr(u * s * c * b)),
        m.re(tr(X * Y) / (tr(X) * tr(Y))),
        m.re(tr(c * b)),
        m.re(tr(h * d)),
    ]


def fun(*t):
    o = obs(t)
    return m.matrix(
        o[:2]
        + [o[i] / ref[i] - 1 for i in (2, 3, 4)]
        + [o[i] - ref[i] for i in (5, 6, 7)]
    )


def local(k, t, j=0):
    def f(*w):
        v = fun(k, *w)
        return list(v[:4]) + [v[4] - j]

    w = m.findroot(f, tuple(t[1:]), tol=m.mpf("1e-23"))
    return [k, *w]


def derivatives(t):
    with m.workdps(45):
        M = m.mp.jacobian(fun, t)
    N = M[:5, 1:]
    v = m.matrix([1, *m.lu_solve(N, -M[:5, 0])])
    return (M * v), M, v


def reduced(t):
    _, M, v = derivatives(t)
    W = M[:5, 1:]
    u = m.matrix([0, *m.lu_solve(W, m.matrix([0, 0, 0, 0, 1]))])
    lam = m.lu_solve(W.T, M[5, 1:].T)

    def quad(q):
        def lag(a):
            y = fun(*(m.matrix(t) + a * q))
            return y[5] - m.fdot(lam, y[:5])

        return m.diff(lag, 0, 2)

    a, b = quad(v), quad(u)
    c = (quad(v + u) - a - b) / 2
    return m.matrix([(M * v)[5], (M * u)[5]]), m.matrix([[a, c], [c, b]])


# arXiv:2009.04851 eq 5, tables 2,9. Approximate linear response; order t,b,c,s,d,u in MeV.
def E(n):
    return 1 + F(1, n) if n else F(1)


def source(case):
    return scale * (generation + eps * np.array([float(E(a)) for a in case]))


def trial(pair, init=None):
    label, case = pair
    global U, D, ru, rc, rd, rs, ref
    src = source(case)
    z = run(src)
    mz = (src - obsref) / err
    rows = []
    mt, mb, mc, ms, md, mu = map(lambda a: m.mpf(str(a)), z)
    ru, rc, rd, rs = mu / mc, mc / mt, md / ms, ms / mb
    U, D = base(float(ru), float(rc), 43 / 56), base(float(rd), float(rs), 41 / 56)
    ref = obs([1, 0, 0, 1, 0, 0])

    def record(mode, t):
        X, Y, V, J, delta = calc(np.array(t, float))
        for H, R in [(X, U), (Y, D)]:
            assert np.max(abs(np.linalg.eigvalsh(H) - np.linalg.eigvalsh(R))) < 1e-11
        us, ub, cb, td = abs(V)[[0, 0, 1, 2], [1, 2, 2, 0]]
        norm = np.sqrt(1 - ub**2)
        ck = np.array([us / norm, ub, cb / norm, delta])
        diff = ck - [0.22501, 0.003732, 0.04183, 1.147]
        pulls = diff / np.where(
            diff >= 0,
            [0.00068, 0.000090, 0.00079, 0.026],
            [0.00068, 0.000085, 0.00069, 0.026],
        )
        masses = (z - high) / [750, 26, 17, 4.61, 0.19, 0.21]
        rms = lambda a: np.sqrt(np.mean(a * a))
        rows.append(
            [
                label,
                *[str(E(n)) for n in case],
                rms(mz),
                mode,
                *z,
                *masses,
                float(t[0]),
                us,
                ub,
                cb,
                td,
                J,
                np.degrees(delta),
                *pulls,
                rms(pulls[:3]),
                rms(pulls),
                rms(masses),
                rms(masses[2:]),
                rms(np.r_[masses, pulls]),
            ]
        )

    k = m.mpf("13.88")
    k = m.mpf(init[0][0]) if init else k
    t = local(k, init[0] if init else [k, 4.35025, 0.648, 0.3145, -2.5242, 6.6776])
    for _ in range(10):
        g, H = reduced(t)
        if abs(g[0]) < 1e-12:
            break
        k -= g[0] / H[0, 0]
        t = local(k, t)
    assert H[0, 0] < 0 and abs(g[0]) < 1e-12
    record("fixed", t)
    k = m.mpf("14.11831")
    j = m.mpf(".04028766")
    t0 = t
    if init:
        k, j = init[1][0], init[2]
    t = local(
        k, init[1] if init else [k, 4.37933, 0.62741, 0.35765, -2.63639, 6.26588], j
    )
    for i in range(12):
        grad, hess = reduced(t)
        if m.norm(grad) < m.mpf("1e-12"):
            break
        step = m.lu_solve(hess, -grad)
        k += step[0]
        j += step[1]
        t = local(k, t, j)
    assert m.norm(grad) < m.mpf("1e-12") and hess[0, 0] < 0 and m.det(hess) > 0

    record("free", t)
    return rows, (t0, t, j)


def test(pair):
    label, case = pair
    try:
        return trial(pair)[0]
    except (ValueError, AssertionError, ZeroDivisionError):
        init = None
        for f in [2, F(8, 5), F(4, 3), F(8, 7), 1]:
            rows, init = trial((label, tuple(n * f for n in case)), init)
        return rows


def extras():
    pairs = []
    for q in "udcsb":
        j = "tbcsdu".index(q)
        a = [0] * 6

        def loss(n):
            a[0] = -n
            a[j] = n
            return np.sum(((source(a) - obsref) / err) ** 2)

        n = min(range(2, 1001), key=loss)
        loss(n)
        pairs.append((q + "+t-" + str(n), tuple(a)))
        if q != "u":
            a[0] = -40
            a[j] = F(float(eps[j])).limit_denominator() * 40 / F(3, 13)
            pairs.append((q + "K40", tuple(a)))
    return pairs


def all_cases():
    cases = [("base", (0,) * 6)]
    for n in [40, 80, 20]:
        for a, b in itertools.permutations("tcubsd", 2):
            cases.append(
                (
                    a + "+" + b + "-" + str(n),
                    tuple(n if q == a else -n if q == b else 0 for q in "tbcsdu"),
                )
            )
    cases.extend(extras())
    cases.extend(
        [
            ("u+t-" + str(n), (-n, 0, 0, 0, 0, n))
            for n in (38, 39, 41, 42, 43, 44, 45, 46)
        ]
    )
    return cases


fields = "model Et Eb Ec Es Ed Eu refRMS mode mt mb mc ms md mu zt zb zc zs zd zu k us ub cb td J delta_deg z12 z13 z23 zdelta angle3 CKM4 mass6 mass4 joint10 reference10".split()


def audit(data):
    D = {(x["model"], x["mode"]): x for x in data}
    assert len(data) == len(D) == 216
    pairs = [f"{a}+{b}-{n}" for a, b in permutations("uctdsb", 2) for n in [20, 40, 80]]
    for mode, n in [("fixed", 43), ("free", 42)]:

        def best(pool, key):
            return min(pool, key=lambda a: float(D[a, mode][key]))

        assert best(pairs, "reference10") == "u+t-40"
        assert best(pairs, "joint10") == "u+t-20"
        assert best([f"u+t-{i}" for i in range(38, 48)], "reference10") == f"u+t-{n}"
        for a in [
            "base",
            "u+t-40",
            "b+t-40",
            "d+b-40",
            "u+t-20",
            "u+t-80",
            "u+t-42",
            "u+t-43",
        ]:
            print(
                mode,
                a,
                *[
                    round(float(D[a, mode][k]), 6)
                    for k in ["refRMS", "CKM4", "reference10", "joint10"]
                ],
            )


def solve(case):
    rows = test(case)
    return [
        dict(zip(fields, row + [np.sqrt((6 * row[7] ** 2 + 4 * row[-4] ** 2) / 10)]))
        for row in rows
    ]


def check_main_cases(L):
    cases = [("base", (0,) * 6), ("u+t-40", (-L, 0, 0, 0, 0, L))]
    data = []
    for (name, case), h in zip(cases, [F(0), F(1, L)]):
        u, d, c, s, t, b = masses(h)
        np.testing.assert_allclose(
            source(case), [1000 * t, 1000 * b, c, s, d, u], rtol=1e-13
        )
        rows = solve((name, case))
        data.extend(rows)
        _, _, V, J, phase = calc([1, 0, 0, 1, 0, 0])
        print(name, "seed |Vtd|, phase (deg), J:", abs(V[2, 0]), np.degrees(phase), J)
        for row in rows:
            print(
                name,
                row["mode"],
                "M6, C4, S10, phase (deg):",
                *(
                    round(row[k], 7)
                    for k in ("refRMS", "CKM4", "reference10", "delta_deg")
                ),
            )
            assert abs(row["us"] - abs(V[0, 1])) < 1e-10
            assert abs(row["ub"] - abs(V[0, 2])) < 1e-10
        assert abs(rows[0]["J"] - J) < 1e-12
        target = (0.6863, 0.4854, 0.6139) if not h else (0.3991, 0.3243, 0.3710)
        np.testing.assert_allclose(
            [rows[0][k] for k in ("refRMS", "CKM4", "reference10")],
            target,
            atol=5e-5,
            rtol=0,
        )
    np.testing.assert_allclose(
        [x["delta_deg"] for x in data[-2:]], [65.17, 70.47], atol=0.005, rtol=0
    )
    print("Corrected M_Z masses in MeV (t,b,c,s,d,u):", run(source(cases[1][1])))
    return data



def independent_review():
    """Independent equation and SLSQP checks; optional SciPy dependency."""
    from fractions import Fraction as Q
    from itertools import permutations
    from math import pi
    import numpy as np
    import mpmath as mp
    from scipy.optimize import minimize

    if not __debug__:
        raise RuntimeError("Run without -O/-OO.")

    def exact():
        flavors = "udcstb"
        C = [Q(3,13), Q(1,2), Q(1,2), -Q(1,4), Q(3,13), Q(1,2)]
        K = [i//2+c for i,c in enumerate(C)]
        for h in (Q(1,80), Q(1,40), Q(1,20), Q(9,10)):
            rows = []
            for i,j in permutations(range(6),2):
                d = [h*c*((k==i)-(k==j)) for k,c in enumerate(C)]
                if sum(d)==0:
                    rows.append((sum(v*v for v in d), sum(2*k*v+v*v for k,v in zip(K,d)),flavors[i]+flavors[j]))
            assert len(rows)==8
            assert min(rows)[2]=='ut'
            assert min(rows,key=lambda x:x[1])[2]=='db'
            assert {q for n,v,q in rows if n==min(r[0] for r in rows)}=={'ut','tu'}
            # If split transfers are allowed, the single-pair minimum no longer holds.
            # Move total response h, with both sums preserved and both gaps reduced.
            q = Q(169,205)
            d = [C[0]*q*h, C[1]*(1-q)*h, 0, 0, -C[4]*q*h, -C[5]*(1-q)*h]
            assert sum(d)==0 and sum(v*v for v in d)==Q(18,205)*h*h
            assert sum(v*v for v in d)<Q(18,169)*h*h
            assert sum(2*k*v+v*v for k,v in zip(K,d))<0
        flags = [(a,b) for a in range(1,8) for b in range(1,8) if bin(a&b).count("1")%2==0]
        assert len(flags)==21
        assert all(sum(a==p for a,b in flags)==3==sum(b==p for a,b in flags) for p in range(1,8))
        print("Exact pair selection and split-transfer limitation passed.")

    def mass(h):
        with mp.workdps(65):
            r,s=mp.mpf(13)/6,mp.mpf(31)/24
            D=8*r/s; U=mp.pi*r*D; m=mp.mpf("0.510998950690048")*3*r*r*s
            h=mp.mpf(h.numerator)/h.denominator
            return np.array(list(map(float,[m*(2+3*(1-h)/13)*U**2,m*mp.mpf("2.5")*D**2,
                m*mp.mpf("1.5")*U,m*mp.mpf(".75")*D,m/2,m*3*(1+h)/13])))
    LOW=np.array([172400,4180,1270,93,4.67,2.16])
    HIGH=np.array([168260,2839,620,53.16,2.67,1.23])
    T=np.array([[1,-.000044,-4.1e-7,0,0,0],[-.02,1.2,-4.1e-7,0,0,0],
        [-.033,-.026,1.4,0,0,0],[-.033,-.013,-4.1e-7,1,0,0],
        [-.033,-.013,-4.1e-7,0,1,0],[-.033,-.013,-4.1e-7,0,0,1]])
    REF=np.array([172560,4183,1273,93.5,4.70,2.16])
    WIDTH=np.array([310,7,4.6,.8,.07,.07])
    P=np.diag(np.exp(1j*np.array([-pi/2-1147/24192,0,1147/24192])))

    def run(h):
        ms=mass(h)
        z=HIGH*(1+T@(ms/LOW-1))
        am,bm=z[-1]/z[0],z[2]/z[0]
        ad,bd=z[-2]/z[1],z[3]/z[1]
        M6=np.sqrt(np.mean(((ms-REF)/WIDTH)**2))
        def mat(t,a,b,x):
            A0=np.sqrt(a*b/x)
            G0sq=(x-a)*(x+b)*(1-x)/x
            A=t[0]*A0; w=complex(t[1],t[2])/1000
            G=np.sqrt(G0sq+A0*A0-A*A-abs(w)**2)
            return np.array([[0,A,w],[A,1+a-b-x,G],[w.conjugate(),G,x]])
        def obs(t):
            X=mat(t[:3],am,bm,43/56)
            Y=mat(t[3:],ad,bd,41/56)
            ex,U=np.linalg.eigh(X)
            ey,D=np.linalg.eigh(Y)
            V=U[:,[1,0,2]].conj().T@P@D[:,[1,0,2]]
            J=(V[0,1]*V[1,2]*V[0,2].conj()*V[1,1].conj()).imag
            return X,Y,ex,ey,V,J
        _,_,_,_,seed,j0=obs([1,0,0,1,0,0])
        def constraints(t,fix):
            X,Y,_,_,V,J=obs(t)
            result=[np.linalg.det(X).real/(-am*bm)-1,np.linalg.det(Y).real/(-ad*bd)-1,
                    abs(V[0,1])**2/abs(seed[0,1])**2-1,abs(V[0,2])**2/abs(seed[0,2])**2-1]
            if fix: result.append(J/j0-1)
            return np.array(result)
        def objective(t):
            *_,V,J=obs(t)
            return 1000*(abs(V[1,2])**2+(bd**2-ad**2)/(1-bd**2)*abs(V[2,0])**2)
        def jacobian(t,fix):
            # Hermitian first-order eigenvector perturbation, independent of projectors.
            X,Y,_,_,V,J=obs(t)
            ex,U=np.linalg.eigh(X); ey,D=np.linalg.eigh(Y)
            order=[1,0,2]
            def derivatives(M,a,b,x,params,ev,W):
                A0=np.sqrt(a*b/x); A=M[0,1].real; G=M[1,2].real; w=M[0,2]
                out=[]
                for da,dw in [(A0,0j),(0,.001+0j),(0,.001j)]:
                    dg=-(A*da+(w.conjugate()*dw).real)/G
                    dM=np.array([[0,da,dw],[da,0,dg],[dw.conjugate(),dg,0]])
                    K=W.conj().T@dM@W
                    E=np.zeros((3,3),complex)
                    for i in range(3):
                        for j in range(3):
                            if i!=j: E[j,i]=K[j,i]/(ev[i]-ev[j])
                    dd=(np.trace(np.linalg.solve(M,dM))*np.linalg.det(M)).real/(-a*b)
                    out.append((dd,(W@E)[:,order]))
                return out
            cols=[]; grad=[]
            for i,(dd,dW) in enumerate(derivatives(X,am,bm,43/56,t[:3],ex,U)+derivatives(Y,ad,bd,41/56,t[3:],ey,D)):
                dv=dW.conj().T@P@D[:,order] if i<3 else U[:,order].conj().T@P@dW
                dp=2*np.real(V.conj()*dv)
                dj=(dv[0,1]*V[1,2]*V[0,2].conj()*V[1,1].conj()+
                    V[0,1]*dv[1,2]*V[0,2].conj()*V[1,1].conj()+
                    V[0,1]*V[1,2]*dv[0,2].conj()*V[1,1].conj()+
                    V[0,1]*V[1,2]*V[0,2].conj()*dv[1,1].conj()).imag
                col=[dd if i<3 else 0,dd if i>=3 else 0,dp[0,1]/abs(seed[0,1])**2,dp[0,2]/abs(seed[0,2])**2]
                if fix: col.append(dj/j0)
                cols.append(col)
                grad.append(1000*(dp[1,2]+(bd**2-ad**2)/(1-bd**2)*dp[2,0]))
            return np.array(cols).T,np.array(grad)
        for fix in (True,False):
            start=[13.88,4.35025,.648,.3145,-2.5242,6.6776] if fix else [14.11831,4.37933,.62741,.35765,-2.63639,6.26588]
            res=minimize(objective,start,method="SLSQP",jac=lambda t:jacobian(t,fix)[1], constraints=[{"type":"eq","fun":lambda t:constraints(t,fix),"jac":lambda t:jacobian(t,fix)[0]}],
                options={"ftol":1e-13,"maxiter":200})
            assert res.success and np.max(abs(constraints(res.x,fix)))<1e-8, res
            X,Y,ex,ey,V,J=obs(res.x)
            np.testing.assert_allclose(ex,[-bm,am,1],atol=1e-11)
            np.testing.assert_allclose(ey,[-bd,ad,1],atol=1e-11)
            np.testing.assert_allclose(V.conj().T@V,np.eye(3),atol=1e-12)
            ub,us,cb=abs(V[0,2]),abs(V[0,1]),abs(V[1,2])
            c13=np.sqrt(1-ub**2)
            s12,s13,s23=us/c13,ub,cb/c13
            c12,c23=np.sqrt(1-s12*s12),np.sqrt(1-s23*s23)
            sind=J/(s12*s23*s13*c12*c23*c13*c13)
            cosd=(abs(V[1,0])**2-s12*s12*c23*c23-c12*c12*s23*s23*s13*s13)/(2*s12*c12*c23*s23*s13)
            delta=np.arctan2(sind,cosd)
            pull=np.array([s12,s13,s23,delta])-np.array([.22501,.003732,.04183,1.147])
            pull/=np.where(pull>=0,[.00068,.000090,.00079,.026],[.00068,.000085,.00069,.026])
            C4=np.sqrt(np.mean(pull**2)); S10=np.sqrt((6*M6*M6+4*C4*C4)/10)
            # independently verify the exact affine dependence of alignment on r,s
            a=np.array([am*am,bm*bm,1]); b=np.array([ad*ad,bd*bd,1])
            p,q,r,s=abs(V[0,1])**2,abs(V[0,2])**2,abs(V[1,2])**2,abs(V[2,0])**2
            const=a[0]*(b[0]*(1-p-q)+b[1]*p+q)+a[1]*(b[0]*(p+q)+b[1]*(1-p-q))+b[1]*q+1-q
            # at r=s=0 the last row is (0,q,1-q); this affine base need not be feasible.
            expect=const-(1-bm*bm)*((1-bd*bd)*r+(bd*bd-ad*ad)*s)
            actual=np.trace(X@X@P@Y@Y@P.conj().T).real
            np.testing.assert_allclose(actual,expect,atol=1e-11)
            target = {(False,True):(64.83525,.485398,.613862),(False,False):(70.53496,1.661660,1.177721),
                      (True,True):(65.17159,.324338,.371018),(True,False):(70.46661,1.615939,1.067745)}[(bool(h),fix)]
            np.testing.assert_allclose([np.degrees(delta),C4,S10],target,atol=5e-4,rtol=0)
            print('h=',h,'fixed J=',fix,'M6,C4,S10,delta=',M6,C4,S10,np.degrees(delta),'solution',res.success)
        return ms,z

    exact()
    x,z=run(Q(0)); y,w=run(Q(1,40))
    np.testing.assert_allclose(y,[172565.17537991874,4184.843306281996,1273.6226956582439,93.55539122216962,4.647783858793683,2.198759287044704],rtol=1e-12)
    np.testing.assert_allclose(w,[168421.2,2842.89,622.44,53.475,2.6572,1.2520],atol=.005,rtol=0)
    v=(y-x)*40/WIDTH; u=(x-REF)/WIDTH; hstar=-np.dot(u,v)/np.dot(v,v)
    print("Mass-only optimum:", hstar,1/hstar)
    assert abs(hstar-.0212541)<1e-7
    print("All independent review checks passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--mass-only", action="store_true", help="Exact selection and masses only"
    )
    group.add_argument(
        "--full",
        action="store_true",
        help="Recalculate all 216 rows and audit rankings",
    )
    group.add_argument("--review", action="store_true", help="Independent review checks (NumPy, mpmath, SciPy)")
    parser.add_argument(
        "--jobs",
        type=int,
        default=min(8, os.cpu_count() or 1),
        help="Worker processes for --full",
    )
    parser.add_argument(
        "--csv", type=Path, help="Save --full results to a new CSV file"
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error(
            "Run without -O or -OO so that verification assertions are enabled."
        )
    if args.jobs < 1 or (args.csv and not args.full):
        parser.error("Use a positive worker count and specify --full for --csv.")
    if args.csv and args.csv.exists():
        parser.error("Output already exists. Choose a new CSV path.")
    L = exact_selection()
    check_masses()
    if args.mass_only:
        print("Mass and selection checks passed.")
        return
    if args.review:
        try:
            independent_review()
        except ImportError:
            parser.error("Install numpy, mpmath, and scipy for --review.")
        return
    if np is None:
        parser.error("Install numpy and mpmath for CKM checks, or use --mass-only.")
    quick = check_main_cases(L)
    if args.full:
        cases = all_cases()
        assert len(cases) == 108
        data = []
        with mp.Pool(args.jobs) as pool:
            for i, rows in enumerate(pool.imap(solve, cases), 1):
                data.extend(rows)
                if i % 12 == 0:
                    print("Cases:", i, "/", len(cases), flush=True)
        audit(data)
        lookup = {(x["model"], x["mode"]): x for x in data}
        for x in quick:
            y = lookup[x["model"], x["mode"]]
            np.testing.assert_allclose(
                [x[k] for k in fields[9:]],
                [y[k] for k in fields[9:]],
                atol=1e-10,
                rtol=1e-10,
            )
        if args.csv:
            with args.csv.open("x", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=fields)
                writer.writeheader()
                writer.writerows(data)
        print("Full scan passed: 108 cases, 216 rows.")
    print("All requested checks passed.")


if __name__ == "__main__":
    mp.freeze_support()
    main()
