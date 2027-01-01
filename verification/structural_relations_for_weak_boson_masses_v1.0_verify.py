#!/usr/bin/env python3
"""Structural Relations for Weak-Boson Masses, Version 1.0.

Run with Python 3.10+ and SymPy. Optional --json PATH writes a full record.
Use --compare-alpha to display the inverse-coupling sensitivity test (Section 6.4).
The checks cover algebra and numerical reproduction of the stated model.
They do not test the physical origin of the chosen prescriptions.
Includes independent review checks for the neutral deformation and input sensitivity.
"""
from __future__ import annotations

import argparse
from decimal import Decimal as D, localcontext
import json
from pathlib import Path

import sympy as sp
from sympy import Matrix, Rational as Q, diag, eye, sqrt, zeros


# Inputs of Section 2. Mass units are GeV throughout the calculation.
A_ELE = D("137.035999177055")  # electromagnetic model, retained baseline
A_OBS = D("137.035999177")     # CODATA 2022, tabulated center
U_OBS = D("0.000000021")
A_SNR = D("137.035999177035")  # Fano result rounded to 12 decimal places
A_SNR_LONG = D("137.035999177034716")  # Fano v1.1 as printed
ME = D("0.51099895069") / 1000
U_ME = D("0.00000000016") / 1000
PI = D("3.141592653589793")  # numerical convention of the original calculation

# Reference values for the comparisons (CODATA 2022 and PDG 2026).
GF, U_GF = D("1.1663787e-5"), D("0.0000006e-5")
RATIO, U_RATIO = D("0.88136"), D("0.00015")
REF_MASSES = {
    "mH_GeV": (D("125.13"), D("0.11")),
    "mW_GeV": (D("80.3625"), D("0.0077")),
    "mZ_GeV": (D("91.1879"), D("0.0020")),
}

# Exact structural quantities, Sections 2 and 3.
q, qs = sp.Integer(2), sp.Integer(3)


def X(n):
    return qs * q**n


def Y(n):
    return q**(n + 1) - 1


def P(n):
    return X(n) * Y(n) / qs


def R_of(n):
    return q * (X(n) + 1) / X(n)


def S_of(n):
    return q * Y(n) / X(n)


def terms(n):
    return P(n) / Y(n), S_of(n) / Y(n)


def factor(t):
    n_eff = A + t / A
    return n_eff / (n_eff - 1)


def dec(value):
    """Convert an exact integer or rational to the active decimal precision."""
    value = Q(value)
    return D(int(value.p)) / D(int(value.q))


R = R_of(q)
A = P(2) - 1
CH = (X(3) - 1) * Y(4)
b = Matrix([qs, q, 1])
Mv = Matrix([[CH, -1/q, 0], [-1/q, 0, 0], [0, 0, -1/qs]])
PSI_V = (b.T * Mv * b)[0]
T0, T1 = terms(q**2)
T = T0 + T1
PSI_W = CH * T
EPS = 1 / PSI_W
N = A + T/A
F = factor(T)
K = q * R**2 * F
H = Matrix([sqrt(T0), sqrt(T1)])
OMEGA = Matrix.vstack(Matrix([[0]]).row_join(H.T), (-H).row_join(zeros(2)))


class Checks:
    """Stop at the first failure, including when run with python -O."""

    def __init__(self):
        self.passed = []

    def __call__(self, name, condition):
        if not condition:
            raise ArithmeticError("Failed check: " + name)
        self.passed.append(name)

    def displayed(self, name, value, expected):
        digits = -D(expected).as_tuple().exponent
        actual = format(value, f".{digits}f")
        if actual != expected:
            raise ArithmeticError(f"{name}: expected {expected}, got {actual}")
        self(name, True)


def check_structure(check):
    check("Fixed sequences", (P(1), P(2), P(4)) == (6, 28, 496))
    check("Ratio evaluations", R == Q(13, 6) and S_of(4) == Q(31, 24))
    check("Base coefficient", P(1)*R == X(q)+1 == 13)
    check("Higgs correction", CH == 713)
    check("Vacuum quadratic form", PSI_V == qs**2 * CH - 2*qs - 1/qs == Q(19232, 3))
    check("Two terms", (T0, T1, T0*T1) == (16, Q(1, 24), Q(2, 3)))
    check("Common input", T == Q(385, 24) and A == 27)
    check("Mass denominator", PSI_W == Q(274505, 24))
    check("Schur scalar", N == Q(17881, 648))
    check("Angle factor", F == Q(17881, 17233) and K == Q(3021889, 310194))
    check("Elimination identity", EPS * (F/(F-1) - A) == 1/(A*CH))
    check("Reciprocal products at all six levels",
          all(sp.prod(terms(i)) == q/qs for i in range(1, 7)))


def check_plane(check):
    """Section 4, including the inverse for every real direction."""
    om = OMEGA
    m = A*eye(3) + om
    p = -om**2 / T
    w0 = Matrix([0, 1, -8*sqrt(6)]) / sqrt(385)
    check("Antisymmetric operator", om.T == -om)
    check("Vector norm and matrix norm", H.dot(H) == (om.T*om).trace()/2 == T)
    check("Cubic identity", om**3 == -T*om)
    check("Schur complement", m[0, 0] - (m[:1, 1:]*m[1:, 1:].inv()*m[1:, :1])[0] == N)
    check("Active projector", p.T == p == p**2 and p.rank() == p.trace() == 2)
    check("Unit null vector", w0.dot(w0) == 1 and om*w0 == zeros(3, 1))
    check("Complementary projector", eye(3)-p == w0*w0.T)
    inv = m.inv()
    check("Symmetric inverse on both subspaces",
          (inv + inv.T)/2 == A*p/(A**2 + T) + (eye(3)-p)/A)
    check("Trace invariant", 1/(1-(p*inv).trace()/2) == F)
    check("Determinant", m.det() == A*(A**2+T))
    e0 = Matrix([1, 0, 0])
    e1 = Matrix([0, *H]) / sqrt(T)
    for index, vec in enumerate((e0, e1, (3*e0 + 4*e1)/5), start=1):
        check(f"Rank-one determinant in direction {index}",
              vec.dot(vec) == 1 and p*vec == vec and m.det()/(m-vec*vec.T).det() == F)
    check("Kernel direction", m.det()/(m-w0*w0.T).det() == Q(27, 26))
    t = sp.Symbol("t", real=True)
    rayleigh = t*A/(A**2 + T) + (1-t)/A
    ratio = A*(A**2 + T) / ((A-1)*(A**2 + T) + t*T)
    check("General direction formula", sp.cancel(1/(1-rayleigh) - ratio) == 0)


def check_exchange(check):
    """Appendix A. Return J and G for the gauge calculation."""
    E = Matrix([[0, qs/q], [q/qs, 0]])
    px = diag(1, 0)
    J = px*E - E*px
    G = diag(q/qs, qs/q)
    check("Exchange squares", E**2 == eye(2) and J**2 == -eye(2))
    check("Metric invariance", J.T*G*J == G)
    a, b0, d = sp.symbols("a b0 d")
    test = Matrix([[a, b0], [b0, d]])
    sol = sp.solve(list(J.T*test*J - test), (b0, d), dict=True)
    check("Metric up to scale", sol == [{b0: 0, d: 9*a/4}])
    g, eps = sp.symbols("g epsilon")
    mg = A*eye(2) + g*J
    check("Weighted two-dimensional norm", mg.T*G*mg == (A**2+g**2)*G)
    check("Exchange determinant", mg.det() == A**2+g**2)
    D2 = diag(T0, T1)
    check("Reciprocal spectrum", D2.trace() == T and D2.det() == q/qs)
    check("Anticommutator", D2*J + J*D2 == T*J)
    check("Exchange conjugation", J*D2*J.inv() == q/qs*D2.inv())
    h0 = D2 - T*eye(2)/2
    check("Traceless part", h0 == Q(383, 48)*diag(1, -1) and h0*J + J*h0 == zeros(2))
    family = diag(a, q/(qs*a))
    check("Family of diagonal matrices", family.det() == q/qs and
          (family*J + J*family - family.trace()*J).applyfunc(sp.cancel) == zeros(2))
    meps = Matrix([[A, 16, 2], [-1, A, eps], [-Q(1, 48), 0, A]])
    check("Rational Schur deformation", sp.cancel(meps.det()/A**2 - N + eps/(3*A**2)) == 0)
    m0 = meps.subs(eps, 0)
    basis = diag(1, Matrix([[1, 1], [Q(1, 48), -8]]))
    check("Rational determinants", m0.det() == Q(160929, 8) and basis.det() == -Q(385, 48))
    check("Rational similarity",
          basis.inv()*m0*basis == Matrix([[A, T, 0], [-1, A, 0], [0, 0, A]]))
    return J, G


def check_gauge(check, J, G):
    """Appendix B. Solve the linear constraints on the algebra and its forms."""
    def comm(l, r):
        return l*r - r*l

    g4, j4 = diag(G, G), diag(J, J)
    I, O = eye(2), zeros(2)
    t1 = Matrix.vstack(O.row_join(I), (-I).row_join(O))/2
    t2 = Matrix.vstack(O.row_join(J), J.row_join(O))/2
    t3, y = diag(J, -J)/2, j4/2
    gens = (t1, t2, t3, y)
    check("Cyclic commutators", (comm(t1, t2), comm(t2, t3), comm(t3, t1)) == (t3, t1, t2))
    check("Central generator", all(comm(x, y) == zeros(4) for x in gens))
    check("Infinitesimal isometries", all(x.T*g4 + g4*x == zeros(4) for x in gens))
    check("Four independent generators", Matrix.hstack(*(x.reshape(16, 1) for x in gens)).rank() == 4)
    v = sp.symbols("x:16")
    x = Matrix(4, 4, v)
    constraints = list(x.T*g4 + g4*x) + list(comm(x, j4))
    check("Gauge algebra dimension", 16 - Matrix(constraints).jacobian(v).rank() == 4)
    gram = Matrix(4, 4, lambda i, j: -(gens[i]*gens[j]).trace())
    check("Common trace normalization", gram == eye(4))
    # Coordinates in the trace-orthonormal basis, followed by ad-invariance.
    ad = [Matrix(4, 4, lambda i, j: -(gens[i]*comm(gen, gens[j])).trace()) for gen in gens]
    u = sp.symbols("b:10")
    B = Matrix([[u[0], u[1], u[2], u[3]], [u[1], u[4], u[5], u[6]],
                [u[2], u[5], u[7], u[8]], [u[3], u[6], u[8], u[9]]])
    eqs = [entry for mat in ad for entry in (mat.T*B + B*mat)]
    check("Two invariant form coefficients", 10-Matrix(eqs).jacobian(u).rank() == 2)
    k2, ky = sp.symbols("k2 ky", positive=True)
    B0 = diag(k2, k2, k2, ky)
    check("General diagonal invariant form", all(m.T*B0 + B0*m == zeros(4) for m in ad))
    check("Two possible gauge angles", [Q(1, 1+c) for c in (1, 3)] == [Q(1, 2), Q(1, 4)])
    D4 = diag(T0*I, T1*I)
    check("Weighted trace violates invariance",
          -(D4*(t3*y+y*t3)).trace()/2 == (T0-T1)/2 == Q(383, 48))


def check_dynamics(check):
    """Sections 6 and 7, and Appendix C."""
    t, c, x, prefactor = sp.symbols("T c x prefactor", positive=True)
    n = A + t/A
    w = 1 + 1/(CH*t)
    s2 = c*factor(t)
    z = w/sqrt(1-s2)
    dw = -1/(t*(CH*t+1))
    dz = dw - s2/(2*(1-s2)*A*n*(n-1))
    check("Charged logarithmic slope", sp.cancel(w.diff(t)/w-dw) == 0)
    check("Neutral logarithmic slope", sp.cancel(z.diff(t)/z-dz) == 0)
    # The Jacobian formula extends to the full physical domain eta > -1.
    eta = sp.Symbol("eta", real=True)
    w = prefactor/sqrt(x)
    z = prefactor*sqrt(1+eta)/sqrt(x*(1-x))
    jac = Matrix([w, z]).jacobian([x, eta])
    check("Two-mass Jacobian", sp.simplify(jac.det() + w*z/(4*x*(1+eta))) == 0)
    coord, speed, kappa, u1, u2 = sp.symbols("z zdot kappa u1 u2", real=True)
    u = Matrix([u1, u2])
    xi = Matrix([coord, u1, u2])
    check("Static antisymmetric form", sp.expand(xi.dot(OMEGA*xi)) == 0)
    potential = A*(coord**2+u.dot(u))/2 + coord*H.dot(u)
    stationary = dict(zip(u, -H*coord/A))
    check("Static Schur term", sp.expand(potential.subs(stationary)-(A-T/A)*coord**2/2) == 0)
    lag = kappa*speed**2/2 - u.dot(H)*speed - A*(coord**2+u.dot(u))/2
    aux = dict(zip(u, -H*speed/A))
    check("Auxiliary equations", all(lag.diff(ui).subs(aux) == 0 for ui in u))
    check("Kinetic Schur term",
          sp.expand(lag.subs(aux) - (kappa + T/A)*speed**2/2 + A*coord**2/2) == 0)
    check("Frequency and charged shift", 0 < A/N < 1 < 1 + EPS)
    gv, mv, current = sp.symbols("g_V M_V current", positive=True)
    heavy = u.dot(u)*mv**2/2 + gv*u.dot(H)*current
    solution = sp.solve([heavy.diff(ui) for ui in u], list(u), dict=True)[0]
    coeff = sp.expand(heavy.subs(solution)).coeff(current, 2)
    check("Heavy vector matching", coeff == -gv**2*T/(2*mv**2))
    real, imag = sp.symbols("real imag", real=True)
    higgs = real + sp.I*imag
    jh = sp.I*(higgs - sp.conjugate(higgs))
    check("Higgs current identity", sp.expand(jh**2-4*higgs*sp.conjugate(higgs)+(2*real)**2) == 0)
    check("Neutral coefficient", 4*coeff == -2*gv**2*T/mv**2 and 4*coeff < 0)


def calculate(pi, alpha_inv=A_ELE):
    """Propagate one selected inverse coupling through the entire calculation."""
    bh = dec(P(1)*R)*alpha_inv**int(q)
    h_mass = (bh+dec(CH))*ME
    v_me = dec(q)*bh - dec(PSI_V)
    v = v_me*ME
    root = dec(q).sqrt()
    y_inv = v_me/root

    def bosons(epsilon, multiplier, vacuum=v):
        w_mass = vacuum/(root*dec(R))*(1+dec(epsilon))
        angle = (pi/alpha_inv)*dec(q*R**2*multiplier)
        z_mass = w_mass/(1-angle).sqrt()
        return {"mW_GeV": w_mass, "sin2_OS": angle, "mZ_GeV": z_mass}

    pair = bosons(EPS, F)
    main = {"B_H": bh, "mH_over_me": bh+dec(CH), "mH_GeV": h_mass, "v_over_me": v_me,
            "v_GeV": v, "y_e_inv": y_inv, "y_e": 1/y_inv, **pair}
    cross = {
        "earlier_pair": bosons(1/PSI_V, P(2)/A),
        "angle_only": bosons(1/PSI_V, F),
        "charged_only": bosons(EPS, P(2)/A),
        "coupled": pair,
    }
    levels = {}
    for level in range(1, 7):
        t = sum(terms(level))
        levels[level] = {"T": str(t), **bosons(1/(CH*t), factor(t))}
    powers = {power: bosons(EPS, F**power) for power in (0, 1, 2)}
    omit = bosons(1/(CH*T0), factor(T0))
    diff = {key.replace("GeV", "MeV"): 1000*(omit[key] - pair[key])
            for key in ("mW_GeV", "mZ_GeV")}
    w, s2 = pair["mW_GeV"], pair["sin2_OS"]
    g_angle, g_mass = (4*pi/(alpha_inv*s2)).sqrt(), 2*w/v
    dr = 1 - 1/(dec(F)*(1+dec(EPS))**2)
    weak = {"Delta_r_eff": dr, "g2_mass": g_mass, "g2_angle": g_angle,
            "g2_relative_gap": g_mass/g_angle-1}
    rounded = D("246.2196451")
    return {"main": main, "combinations": cross, "levels": levels, "powers": powers,
            "omitting_smaller_term_change_MeV": diff,
            "rounded_vacuum": {"v_GeV": rounded, **bosons(EPS, F, rounded)},
            "weak_normalization": weak}


def comparisons(model):
    """Only reference errors enter the local comparisons in Table 2."""
    vgf = 1/(D(2).sqrt()*GF).sqrt()
    uvgf = vgf*U_GF/(2*GF)
    rel = ((U_GF/(2*GF))**2 + (U_ME/ME)**2).sqrt()
    refs = {**REF_MASSES, "v_over_me": (vgf/ME, vgf/ME*rel),
            "sin2_OS": (1-RATIO**2, 2*RATIO*U_RATIO)}
    table = {}
    for name in ("mH_GeV", "v_over_me", "mW_GeV", "sin2_OS", "mZ_GeV"):
        center, sigma = refs[name]
        table[name] = {"reference": center, "sigma": sigma,
                       "z": (model["main"][name]-center)/sigma}
    z0, uz = refs["mZ_GeV"]
    cross = model["combinations"]
    changes = {k: 1000*(r["mZ_GeV"] - cross["earlier_pair"]["mZ_GeV"])
               for k, r in cross.items()}
    return {"v_GF_GeV": vgf, "u_v_GF_GeV": uvgf, "local": table,
            "z_Z": {k: (r["mZ_GeV"]-z0)/uz for k, r in cross.items()},
            "mZ_change_from_earlier_MeV": changes}


def display_values(model, comp):
    """Pairs of computed values and their decimal renderings in the paper."""
    main, norm = model["main"], model["weak_normalization"]
    for key, expected in {
        "mH_over_me": "244838.245915900", "mH_GeV": "125.1120868",
        "v_over_me": "481839.825165133", "v_GeV": "246.2196450600",
        "y_e_inv": "340712.207820006", "y_e": "0.000002935028382",
        "mW_GeV": "80.3625242663", "sin2_OS": "0.223336814102",
        "mZ_GeV": "91.1878990860",
    }.items():
        yield "Main " + key, main[key], expected
    for key, expected in {"Delta_r_eff": "0.036408085159", "g2_mass": "0.6527710187",
                          "g2_angle": "0.6407777724", "g2_relative_gap": "0.01871670"}.items():
        yield "Normalization " + key, norm[key], expected
    yield "Tree-level kinetic ratio", main["sin2_OS"]/(1-main["sin2_OS"]), "0.2875594185"
    yield "Fermi scale", comp["v_GF_GeV"], "246.219651"
    yield "Fermi scale uncertainty", comp["u_v_GF_GeV"], "0.000063"
    yield "Vacuum reference", comp["local"]["v_over_me"]["reference"], "481839.8364"
    yield "Vacuum uncertainty", comp["local"]["v_over_me"]["sigma"], "0.1239"
    yield "Angle reference", comp["local"]["sin2_OS"]["reference"], "0.22320455"
    yield "Angle uncertainty", comp["local"]["sin2_OS"]["sigma"], "0.00026441"
    for key, expected in {"mH_GeV": "-0.163", "v_over_me": "-0.091", "mW_GeV": "0.00315",
                          "sin2_OS": "0.500", "mZ_GeV": "-0.00046"}.items():
        yield "Table 2 z for " + key, comp["local"][key]["z"], expected
    for key, (w, z, zscore) in {
        "earlier_pair": ("80.3680334325", "91.1870084745", "-0.446"),
        "angle_only": ("80.3680334325", "91.1941503741", "3.125"),
        "charged_only": ("80.3625242663", "91.1807576760", "-3.571"),
        "coupled": ("80.3625242663", "91.1878990860", "-0.00046"),
    }.items():
        row = model["combinations"][key]
        yield "Table 3 W for " + key, row["mW_GeV"], w
        yield "Table 3 Z for " + key, row["mZ_GeV"], z
        yield "Table 3 z for " + key, comp["z_Z"][key], zscore
    for name, expected in (("angle_only", "7.14"), ("charged_only", "-6.25"), ("coupled", "0.89")):
        yield "Z change for " + name, comp["mZ_change_from_earlier_MeV"][name], expected
    rounded = model["rounded_vacuum"]
    yield "Rounded vacuum W", rounded["mW_GeV"], "80.3625242794"
    yield "Rounded vacuum Z", rounded["mZ_GeV"], "91.1878991008"
    for i, vals in enumerate((
        ("80.403799", "0.22349434", "91.243987"),
        ("80.382547", "0.22347292", "91.218612"),
        ("80.369441", "0.22342752", "91.201074"),
        ("80.362524", "0.22333681", "91.187899"),
        ("80.359018", "0.22316062", "91.173580"),
        ("80.357259", "0.22282998", "91.152188"),
    ), start=1):
        for key, expected in zip(("mW_GeV", "sin2_OS", "mZ_GeV"), vals):
            yield f"Level {i} {key}", model["levels"][i][key], expected
    for p, (angle, mass) in enumerate((("0.21524318", "90.716445"),
                                        ("0.22333681", "91.187899"),
                                        ("0.23173479", "91.684936"))):
        yield f"Power {p} angle", model["powers"][p]["sin2_OS"], angle
        yield f"Power {p} Z", model["powers"][p]["mZ_GeV"], mass
    change = model["omitting_smaller_term_change_MeV"]
    yield "Omission effect on W", change["mW_MeV"], "0.0183"
    yield "Omission effect on Z", change["mZ_MeV"], "0.0483"


# Table 1 rounding rules. Recompute the input-dependent scales before rounding.
FORMATS = {
    "mH_GeV": ".7f", "v_GeV": ".7f", "y_e": ".9E", "mW_GeV": ".10f",
    "sin2_OS": ".12f", "mZ_GeV": ".10f",
}


def inverse_coupling_comparison(check, baseline):
    """Compare the three sources and control for rounding of the Fano value."""
    inputs = {"obs": A_OBS, "ele": A_ELE, "snr": A_SNR, "snr_long": A_SNR_LONG}
    base = baseline["main"]
    base_z = comparisons(baseline)["local"]
    check("SNR rounding to 12 places", A_SNR_LONG.quantize(D("1e-12")) == A_SNR)
    check("Inverse-coupling separation", A_ELE - A_SNR == D("2e-11"))
    check("Relative separation in reference units",
          format((A_ELE-A_SNR)/U_OBS, ".6f") == "0.000952")
    table6 = {
        "obs": ("80.362524266251", "0.223336814101825", "91.187899085976"),
        "ele": ("80.362524266316", "0.223336814101735", "91.187899086045"),
        "snr": ("80.362524266293", "0.223336814101768", "91.187899086020"),
        "snr_long": ("80.362524266292", "0.223336814101768", "91.187899086019"),
    }
    table7 = {
        "obs": ("-0.10014", "-0.20027", "2.3873e-18", "-0.065366", "8.9637e-14", "-0.068909"),
        "snr": ("-0.036413", "-0.072826", "8.6812e-19", "-0.023769", "3.2595e-14", "-0.025058"),
    }
    z_alpha = {"ele": "0.002619", "snr": "0.001667", "snr_long": "0.001653"}
    rows = {}
    for key, a in inputs.items():
        model = baseline if key == "ele" else calculate(PI, a)
        m, local = model["main"], comparisons(model)["local"]
        z_a = (a-A_OBS)/U_OBS if key != "obs" else None
        if z_a is not None:
            check.displayed(key + " inverse-coupling residual", z_a, z_alpha[key])
        check(key + " common base scale", m["B_H"] == 13*a**2)
        check(key + " Higgs scale", m["mH_GeV"] == (13*a**2 + 713)*ME)
        check(key + " vacuum recalculated", abs(m["v_GeV"] - (26*a**2-D(19232)/3)*ME) < D("1e-53"))
        check(key + " charged mass tracks vacuum",
              abs(m["mW_GeV"]/base["mW_GeV"] - m["v_GeV"]/base["v_GeV"]) < D("1e-53"))
        check(key + " inverse scaling of angle", abs(a*m["sin2_OS"] - PI*dec(K)) < D("1e-53"))
        check(key + " neutral mass on shell",
              abs(m["mZ_GeV"]**2*(1-m["sin2_OS"])-m["mW_GeV"]**2) < D("1e-50"))
        check(key + " effective correction independent of input",
              abs(1-PI*m["v_GeV"]**2/(a*m["mW_GeV"]**2*m["sin2_OS"])
                  - baseline["weak_normalization"]["Delta_r_eff"]) < D("1e-53"))
        check(key + " identical Table 1 digits",
              all(format(m[k], fmt) == format(base[k], fmt) for k, fmt in FORMATS.items()))
        check(key + " identical abstract residuals",
              all(format(local[k]["z"], fmt) == format(base_z[k]["z"], fmt) for k, fmt in
                  (("mH_GeV", ".3f"), ("mW_GeV", ".5f"), ("sin2_OS", ".3f"), ("mZ_GeV", ".5f"))))
        for field, val in zip(("mW_GeV", "sin2_OS", "mZ_GeV"), table6[key]):
            check.displayed(key + " precision check for " + field, m[field], val)
        shifts = {k.replace("_GeV", "_eV"): (m[k]-base[k])*(D("1e9") if k.endswith("_GeV") else 1)
                  for k in FORMATS}
        if key in table7:
            for (field, value), expected in zip(shifts.items(), table7[key]):
                check(key + " Table 7 " + field, D(format(value, ".5g")) == D(expected))
        rows[key] = {
            "alpha_inverse": a, "z_alpha": z_a,
            "outputs": {k: m[k] for k in FORMATS}, "shift_from_ele": shifts,
            "z": {k: v["z"] for k, v in local.items()},
            "change_in_z_from_ele": {k: v["z"]-base_z[k]["z"] for k, v in local.items()},
        }
    shifts_z = rows["snr"]["change_in_z_from_ele"]
    check("W moves closer to center", D(format(shifts_z["mW_GeV"], ".3g")) == D("-3.09e-9"))
    check("Z moves farther from center", D(format(shifts_z["mZ_GeV"], ".3g")) == D("-1.25e-8"))
    for field in ("mW_GeV", "mZ_GeV"):
        diff = rows["snr_long"]["outputs"][field] - rows["snr"]["outputs"][field]
        check("SNR input rounding below 0.0004 eV for " + field, abs(diff)*D("1e9") < D("0.0004"))
    return {
        "baseline": "ele", "CODATA_2022_standard_uncertainty": U_OBS,
        "source_labels": {"obs": "CODATA 2022", "ele": "Electromagnetic v1.1",
                          "snr": "Fano v1.1 at 12 decimal places",
                          "snr_long": "Fano v1.1 printed value (rounding check)"},
        "rows": rows,
    }


def independent_review(check):
    """Independent Decimal calculation and restricted tree-level sign test."""
    # Direct determinant in the canonical active plane and a kernel direction.
    aa, tt, lam = sp.symbols("aa tt lam", positive=True)
    O = Matrix([[0, sqrt(tt), 0], [-sqrt(tt), 0, 0], [0, 0, 0]])
    M = aa*eye(3) + O
    # The direction choice (3/5,4/5,0) is arbitrary; lambda is subtraction strength.
    u = Matrix([Q(3,5), Q(4,5), 0])
    check("Review: general active-plane rank-one determinant",
          sp.factor((M-lam*u*u.T).det()) == aa*(aa**2-aa*lam+tt))
    check("Review: rank-one unit strength is a separate input",
          sp.cancel(M.det()/(M-lam*u*u.T).det() -
                    (aa**2+tt)/(aa**2-aa*lam+tt)) == 0)
    a = D("137.035999177055")
    massunit = D("0.00051099895069")
    t0 = D(385)/24
    # Recalculate using the explicit reduced equations rather than calculate().
    pi = D(str(sp.N(sp.pi, 60)))
    R0 = D(13)/6
    v = massunit*(26*a*a-D(19232)/3)
    c = 2*pi*R0**2/a
    baseline = v/(D(2).sqrt()*R0)
    def at(t):
        zeta = (D(729)+t)/(D(702)+t)
        w = baseline*(1+1/(713*t))
        angle = c*zeta
        return w, angle, w/(1-angle).sqrt()
    w, sw, z = at(t0)
    for label, actual, expected in [
        ("W", w, "80.3625242663"),
        ("on-shell angle", sw, "0.223336814102"),
        ("Z", z, "91.1878990860"),
    ]:
        check.displayed("Review: independent "+label, actual, expected)
    # Both measured mass centers and the separately compiled ratio must not be
    # treated as independent data or as exactly the same central ratio.
    rc = D("80.3625")/D("91.1879")
    check.displayed("Review: quotient of separate mass centers", rc, "0.881284688")
    check("Review: separate PDG ratio center differs", abs(rc-D("0.88136")) > D("0.00007"))
    # Invert the strictly decreasing Z(T), at fixed baseline alpha and mass unit.
    def invert_z(ref):
        lo, hi = D(1), D(100)
        check("Review: neutral inverse bracket "+str(ref), at(lo)[2] > ref > at(hi)[2])
        for _ in range(180):
            mid = (lo+hi)/2
            if at(mid)[2] > ref:
                lo = mid
            else:
                hi = mid
        return (lo+hi)/2
    lower, upper = invert_z(D("91.1899")), invert_z(D("91.1859"))
    check.displayed("Review: neutral lower T at one quoted width", lower, "14.3975")
    check.displayed("Review: neutral upper T at one quoted width", upper, "17.8480")
    check("Review: T(4) is in band, adjacent levels are outside",
          D(97)/12 < lower < t0 < upper < D(1537)/48)
    # At fixed e and v, the EFT mass equations uniquely invert to x and eta.
    e2 = 4*pi/a
    x = e2*v*v/(4*w*w)
    eta = (sw-x)/(1-sw)
    dr = 1-x/sw
    check.displayed("Review: required tree-level gauge angle", x, "0.21520555")
    check.displayed("Review: required neutral deformation", eta, "0.01046949")
    check("Review: positive neutral deformation", 0 < x < sw < 1 and eta > 0 and dr > 0)
    check("Review: equivalent positive correction", abs(eta-sw*dr/(1-sw)) < D("1e-55"))
    check("Review: invert EFT charged mass", abs(e2*v*v/(4*x)-w*w) < D("1e-52"))
    check("Review: invert EFT neutral mass", abs(e2*v*v*(1+eta)/(4*x*(1-x))-z*z) < D("1e-52"))
    # Input uncertainty only at fixed theoretical inverse alpha; not a model error.
    u_me = D("0.00000000000016")
    uw, uz = w*u_me/massunit*D("1e9"), z*u_me/massunit*D("1e9")
    check.displayed("Review: W electron mass uncertainty in eV", uw, "25.2")
    check.displayed("Review: Z electron mass uncertainty in eV", uz, "28.6")
    return {
        "scope": "individual neutral-mass band at fixed inputs; not a joint confidence interval",
        "T_band_one_reference_width": [lower, upper],
        "reference_mass_center_ratio": rc,
        "required_tree_gauge_angle": x,
        "required_tree_neutral_eta": eta,
        "electron_mass_input_uncertainty_eV": {"W": uw, "Z": uz},
        "heavy_singlet_vector_limitation": "eta<=0 cannot reproduce the pair in this restricted tree-level theory",
    }


def verify():
    check = Checks()
    check_structure(check)
    check_plane(check)
    check_gauge(check, *check_exchange(check))
    check_dynamics(check)
    model = calculate(PI)
    comp = comparisons(model)
    main = model["main"]
    w, z, angle = main["mW_GeV"], main["mZ_GeV"], main["sin2_OS"]
    check("Physical range", 0 < angle < 1 and 0 < w < z)
    check("On-shell equation", abs(z**2*(1-angle)-w**2) < D("1e-50"))
    check("Yukawa relation", abs(main["y_e"]*main["v_GeV"]/D(2).sqrt() - ME) < D("1e-55"))
    norm = model["weak_normalization"]
    dr = norm["Delta_r_eff"]
    check("Effective correction from masses", abs(1-PI*main["v_GeV"]**2 /
          (A_ELE*w**2*angle) - dr) < D("1e-54"))
    check("Coupling consistency", abs((norm["g2_mass"]/norm["g2_angle"])**2 -
          1/(1-dr)) < D("1e-54"))
    check("Correction decomposition",
          abs(dr-(1/dec(N)+(1-1/dec(N))*(1-(1+dec(EPS))**-2))) < D("1e-54"))
    levels = model["levels"]
    check("Six terms in Table 4", [r["T"] for r in levels.values()] ==
          ["7/3", "25/6", "97/12", "385/24", "1537/48", "6145/96"])
    for key in ("mW_GeV", "mZ_GeV"):
        closest = min(levels, key=lambda i: abs(levels[i][key]-REF_MASSES[key][0]))
        check("Closest of six levels for " + key, closest == 4)
    for name, value, expected in display_values(model, comp):
        check.displayed(name, value, expected)
    high = calculate(D(str(sp.N(sp.pi, 60))))
    check("Displayed precision with a higher-precision pi",
          all(format(value, f".{-D(expected).as_tuple().exponent}f") == expected
              for _, value, expected in display_values(high, comparisons(high))))
    sensitivity = inverse_coupling_comparison(check, model)
    review_results = independent_review(check)
    data = {"q": q, "q_sharp": qs, "R": R, "S4": S_of(4), "A": A,
            "C_H": CH, "Psi_v": PSI_V, "T0": T0, "T1": T1, "T_theta": T,
            "Psi_mW": PSI_W, "N_theta": N, "F_act": F, "K_theta": K}
    return {
        "paper": "Structural Relations for Weak-Boson Masses, Version 1.0",
        "inverse_coupling_comparison": sensitivity,
        "independent_review": review_results,
        "scope": "Reproduction of a conditional model. Mass comparisons informed its selection.",
        "inputs": {"alpha_inverse": A_ELE, "me_GeV": ME, "pi": PI},
        "comparison_inputs": {"u_me_GeV": U_ME, "GF_GeV_inv2": GF, "u_GF_GeV_inv2": U_GF,
                              "PDG_mass_ratio": RATIO, "u_PDG_mass_ratio": U_RATIO},
        "exact": {k: str(v) for k, v in data.items()},
        **model, "comparisons": comp, "checks_passed": len(check.passed),
        "checks": check.passed, "all_pass": True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", type=Path, metavar="PATH", help="write a JSON record")
    parser.add_argument("--compare-alpha", action="store_true",
                        help="display the inverse-coupling comparison, including the rounding check")
    args = parser.parse_args()
    with localcontext() as ctx:
        ctx.prec = 60
        result = verify()
        print("Structural Relations for Weak-Boson Masses | Version 1.0")
        for name, digits in (("mH_GeV", 7), ("v_GeV", 10), ("y_e", 15),
                             ("mW_GeV", 10), ("sin2_OS", 12), ("mZ_GeV", 10)):
            print(f"{name:10s} = {result['main'][name]:.{digits}f}")
        if args.compare_alpha:
            print("\nSource    inverse alpha         z_alpha      mW (GeV)         sin^2(theta)        mZ (GeV)")
            for key, row in result["inverse_coupling_comparison"]["rows"].items():
                m = row["outputs"]
                residual = "  --     " if row["z_alpha"] is None else f"{row['z_alpha']:+.6f}"
                print(f"{key:9} {row['alpha_inverse']:<20} {residual:>9}  {m['mW_GeV']:.12f}  "
                      f"{m['sin2_OS']:.15f}  {m['mZ_GeV']:.12f}")
            print("Shifts in eV relative to the electromagnetic calculation")
            for key in ("obs", "snr", "snr_long"):
                diff = result["inverse_coupling_comparison"]["rows"][key]["shift_from_ele"]
                print(f"{key:9} W {diff['mW_eV']:+.8f}   Z {diff['mZ_eV']:+.8f}")
        print(f"PASS | {result['checks_passed']} algebraic and numerical checks")
        if args.json:
            args.json.write_bytes((json.dumps(result, indent=2, default=str) + "\n").encode("utf-8"))
            print("JSON written to", args.json)


if __name__ == "__main__":
    main()
