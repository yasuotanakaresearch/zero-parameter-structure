# Zero Parameter Structure

No free parameters. No tuning. Only structure.

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/yasuotanakaresearch/zero-parameter-structure/blob/main/example.ipynb)

Run the complete end-to-end notebook directly in a web browser without installing Python or Jupyter locally.

---

## Can this really be computed from just a few lines?

```python
from fractions import Fraction
import math

me_c2 = 0.510998950690048  # MeV, electron-sector structural value

q = 2
q_sharp = q + 1

def X(n, s=0):
    return q_sharp * q**n + s

def Y(n):
    return q**(n + 1) - 1

R = Fraction(X(q, +1), X(1))
S = Fraction(Y(q**2), X(q_sharp))

# Cosmology
# This quick example displays the R(q) survivor.
# The full eight-candidate 8 -> 2 search is reproduced by:
#     python -m code.paper1_cosmology
Omega_b = 1 / (3 * R**2 + 3 * R)
Omega_m = 3 * R * Omega_b
Omega_L = 3 * R**2 * Omega_b
Omega_dm = Omega_m - Omega_b

# Quark Masses
K_q = {
    "u": (    1 / (2 * R)),
    "d": (    1 /  2),
    "c": (1 + 1 /  2),
    "s": (1 - 1 /  4),
    "t": (2 + 1 / (2 * R)),
    "b": (2 + 1 /  2),
}

B_q = (3 * R**2) * S
A_d = (8 * R) / S
A_u = math.pi * R * A_d

m_u = me_c2 * K_q["u"] * B_q
m_d = me_c2 * K_q["d"] * B_q
m_c = me_c2 * K_q["c"] * B_q * A_u
m_s = me_c2 * K_q["s"] * B_q * A_d
m_t = me_c2 * K_q["t"] * B_q * A_u**2 * 10**-3  # GeV
m_b = me_c2 * K_q["b"] * B_q * A_d**2 * 10**-3  # GeV

print("Cosmology — R(q) survivor")
print(f"Omega_L  = {float(Omega_L):.12f} = {Omega_L}")
print(f"Omega_m  = {float(Omega_m):.12f} = {Omega_m}")
print(f"Omega_dm = {float(Omega_dm):.12f} = {Omega_dm}")
print(f"Omega_b  = {float(Omega_b):.12f} = {Omega_b}")
print()
print("Quark Masses")
print("mu =", m_u, "MeV")
print("md =", m_d, "MeV")
print("mc =", m_c, "MeV")
print("ms =", m_s, "MeV")
print("mt =", m_t, "GeV")
print("mb =", m_b, "GeV")
```

```text
Cosmology — R(q) survivor
Omega_L  = 0.684210526316 = 13/19
Omega_m  = 0.315789473684 = 6/19
Omega_dm = 0.267206477733 = 66/247
Omega_b  = 0.048582995951 = 12/247

Quark Masses
mu = 2.1451310117507294 MeV
md = 4.647783858793247 MeV
mc = 1273.6226956581245 MeV
ms = 93.55539122216084 MeV
mt = 173.01262181563263 GeV
mb = 4.184843306281603 GeV
```

No fitting.  
No free parameters.  
Only structure.

---

