# Gravity

[Back to numerical comparisons](../README.md#gravity-v11) · [Verification](../verification/structural_origin_of_gravity_v1.1_verify.py)

This page describes *Structural Origin of Gravity: A Dimensionless Structural Reading of Newton's Law*, Version 1.1 (December 27, 2026), by Y. Tanaka. [Zenodo DOI: 10.5281/zenodo.25687447](https://doi.org/10.5281/zenodo.25687447).

The direct structural relation of the baseline is retained. Version 1.1 extends the charged-sector inputs using Fano response geometry and proposes a separate common mass correction. The numbered repository launcher still runs the earlier baseline implementation; its historical equations are recorded separately below.

## 1. Newton's law and SI normalization

For two point masses, Newton's law is

```math
F=G\frac{m_1m_2}{r^2},
\qquad [G]=L^3M^{-1}T^{-2}.
```

Choose reference scales $m_*$, $\ell_*$, $t_*$ and the force scale $F_*=m_*\ell_*/t_*^2$. With hats denoting the corresponding dimensionless quantities,

```math
\widehat F=\widehat G\frac{\widehat m_1\widehat m_2}{\widehat r^2},
\qquad
\widehat G=G\frac{m_*t_*^2}{\ell_*^3}.
```

Using $m_*=1\,\mathrm{kg}$, $\ell_*=1\,\mathrm m$, $t_*=1\,\mathrm s$ fixes the SI numerical coefficient $\widehat G_{\mathrm{SI}}$. The proposed relation concerns this dimensionless coefficient; physical dimensions are restored by the SI unit.

## 2. Direct gravity structure

The [minimal axioms](https://doi.org/10.5281/zenodo.25830721) supply the selected structural quantities:

```math
q=2,\quad q_\#=3,\quad
X(n)=3\cdot 2^n,\quad Y(n)=2^{n+1}-1,
\quad P(n)=\frac{X(n)Y(n)}{3}.
```

```math
P_1=P(1)=6,\qquad P_2=P(2)=28,
\qquad C_G=[X(3)-1]Y(3)=23\cdot15=345.
```

The direct gravity index is prescribed as

```math
\boxed{\Psi_G=q_\#\left(C_G+P_2+P_1+
\frac{q_\#}{P_2+q_\#}\right)=\frac{35256}{31}}.
```

The proposed structural relation is

```math
\boxed{\sqrt{\widehat G_{\mathrm{SI}}}
=\frac{4}{\pi}\frac{\alpha(0)}{\Psi_G}},
\qquad
G=\widehat G_{\mathrm{SI}}\;(\mathrm{m^3\,kg^{-1}\,s^{-2}}).
```

At the selected values $\Psi_G=1469/S(q^2)$ with $S(q^2)=31/24$. This is an equivalent identity; no independent $S$ factor is required in the direct index. The analytic factor $4/\pi$ is the reciprocal of the ordinary Leibniz series $\sum_{n=0}^{\infty}(-1)^n/(2n+1)=\pi/4$.

### Baseline charged inputs

The [electromagnetic paper v1.1](https://doi.org/10.5281/zenodo.22730591) gives

```math
\alpha^{-1}=137.035999177055,
\qquad \mu=\frac{m_p}{m_e}=1836.152673425975,
\qquad \Psi_{Gp}=\frac{67}{2}.
```

The baseline auxiliary and mass indices are

```math
\widehat\Psi_{Gp}=C_G+q-\Psi_{Gp}^{-1}
=347-\frac{2}{67}=\frac{23247}{67},
\qquad
\Psi_G^*=q^2C_G+q_\# P_2+q-\widehat\Psi_{Gp}^{-1}.
```

The auxiliary index is used for the mass conversion, not the direct gravity coefficient. The baseline direct result is $G\simeq6.674338186956\times10^{-11}\,\mathrm{m^3\,kg^{-1}\,s^{-2}}$.

## Gravity v1.1

The extended calculation imports the charged-sector model from [Fano response geometry (SNR v1.1)](https://doi.org/10.5281/zenodo.25835213). It keeps the direct index and SI rule unchanged, and replaces the charged inputs and the auxiliary mass correction together.

### 3. Charged-sector extension

The inverse purity $H_0$, proton index $P=\Psi_p$ (distinct from the sequence $P(n)$), and neutron-to-proton ratio $\kappa$ are

```math
H_0=\frac{(268+3/4)^2}{268+9/16}=\frac{1155625}{4297},
\qquad
P=661+\frac{12}{2074}(1-H_0^{-1})
=\frac{792138153593}{1198383125},
\qquad
\kappa=1+\frac1P-\frac1{7439}.
```

Using $R(q)=13/6$, $S(q^2)=31/24$ and $C_0=100R(q)=650/3$, define

```math
B_c=\frac{8R(q)}{S(q^2)}(1-P^{-1}),
\qquad U=\frac{C_0}{\arctan(2\pi/53)}.
```

The charged-sector branch is fixed by

```math
f_c(x)=\frac{3\kappa-2}{4}+\frac{3}{4x}
-\frac{2B_c}{x^2}-\frac{x}{4(1+\kappa x)},
\qquad
g(x)=\frac{x}{U}+f_c(x)^2-1.
```

```math
g(\mu)=0,
\quad \frac{U}{2}<\mu<U,
\qquad \alpha=\frac{B_c}{\mu}.
```

The specified interval contains exactly one root: on it $0<f_c<0.003$, $|f_c'|<2\times10^{-6}$ and $g'>0$, with opposite signs at the endpoints. No uniqueness outside the interval is assumed. The resulting inputs are

```math
\mu\simeq1836.152673426633,
\qquad
\alpha^{-1}\simeq137.035999177034716.
```

The same direct index $\Psi_G=35256/31$ now gives

```math
G\simeq6.674338186958\times10^{-11}
\;\mathrm{m^3\,kg^{-1}\,s^{-2}}.
```

The two direct values differ only through the charged input. The explicit $S(q^2)$ factors cancel in the equivalent expression $\alpha/\Psi_G=8R(q)(1-P^{-1})/(1469\mu)$, but $\mu$ still depends on $S$ through the charged-sector branch.

### 4. Shared mass correction

The proposed shared denominator $D$ is determined by the proton index:

```math
\Psi_p=661+\frac2D,
\qquad D=\frac2{\Psi_p-661}\simeq346.956767895.
```

With $q^2C_G+q_\#P_2+q=1466$, the gravity mass index becomes

```math
\boxed{\Psi_G^*=1466-\frac1D
=1466-\frac{\Psi_p-661}{2}
=\frac{1756826207266}{1198383125}}.
```

At fixed charged inputs, this correction affects the masses but does not change the direct $G$. Changing $\Psi_p$ itself can change $\alpha$ and hence $G$ indirectly.

### 5. SI masses and dimensionless gravitational couplings

Let $z=\Psi_G^*>0$, and use the exact SI values of $h$ and $c$, with $\hbar=h/(2\pi)$:

```math
M_{\mathrm{Pl}}=\sqrt{\frac{\hbar c}{G}},
\qquad K=M_{\mathrm{Pl}}\alpha^{12}\mu,
\qquad r(z)=\sqrt{\frac{z}{1+z}}.
```

```math
\boxed{m_e=Kr(z)},\qquad
\boxed{m_p=\mu m_e},\qquad
R_\infty=\frac{m_e\alpha^2c}{2h}.
```

The dimensionless gravitational couplings follow from the same mass conversion:

```math
\alpha_{Ge}=\frac{Gm_e^2}{\hbar c}=\alpha^{24}\mu^2 r(z)^2,
\qquad
\alpha_{Gp}=\frac{Gm_p^2}{\hbar c}=\alpha^{24}\mu^4 r(z)^2.
```

Their ratio is identically $\mu^2$. At fixed $\alpha,\mu,G$, a target electron mass $0<m<K$ determines $z=m^2/(K^2-m^2)$ uniquely. If both $G$ and $z$ vary, the masses constrain only $r(z)^2/G$ at fixed charged inputs, not each separately.

### Structure map

```mermaid
flowchart TB
    Ax["Minimal axioms: q=2, q#=3, P1=6, P2=28"]
    CG["CG = 345"]
    DIR["Direct ΨG = 35256/31"]
    FANO["Fano response: H0 = 1155625/4297"]
    P["Proton Ψp"]
    BR["Charged-sector branch"]
    MU["μ = mp/me"]
    AL["α(0)"]
    G["Ghat = ((4/π) α/ΨG)²"]
    SI["Restore SI units: G"]
    AUX["ΨG* = 1466 − (Ψp−661)/2"]
    PL["MPl = √(ℏc/G)"]
    M["me = MPl α¹² μ √(ΨG*/(1+ΨG*))"]
    MP["mp = μ me"]
    RY["R∞ = me α² c/(2h)"]
    Ax --> CG --> DIR --> G
    FANO --> P --> BR
    BR --> MU
    BR --> AL
    AL --> G --> SI --> PL --> M
    P --> AUX --> M
    AL --> M
    MU --> M
    MU --> MP
    M --> MP
    M --> RY
    AL --> RY
```

### 6. Finite-geometry results and assumptions

For a finite connected simple cubic bipartite graph with $t$ vertices in each part, let $f=3t$ be the edge count, $a=2(t-1)$ the centered lift-space dimension, $c=t+1$ its remaining nonconstant complement, $h$ the number of edges fixed by a nonidentity part-preserving involution, and $m=(f+h)/2$ the fixed-space dimension.

If the graph has no four-cycles, then the conditions

```math
m^2-h^2=a^2,\qquad
\mathcal S=\frac{(a-c)^2}{2c}=1
```

are each equivalent to the graph being the Heawood graph (the incidence graph of the Fano plane). In this case $(h,a,m)=(5,12,13)$. The paper also gives a counterexample if four-cycles are admitted: the numerical triple and dimension statistic then need not identify the Fano plane.

For the uniform average $A$ of the 21 nonidentity part-preserving involutions on the Fano flags, let $B$ be the projection onto constants, $P_L,L$ the centered point and line lift projections, and $Q$ the projection onto their combined image. (Here $A,B,P_L,L,Q$ are local operators, not the scalar structural indices.)

```math
\boxed{3(A-B)=Q=\frac97(L-P_L)^2}.
```

The eigenvalues of $A$ are $1,1/3,0$ with multiplicities $1,12,8$. Its 13-dimensional image is not necessarily the fixed space of a single involution. A different averaging measure can preserve the trace but change the second moment; the chosen average is part of the model.

An oriented three-cycle construction gives 350 orbit marks and 1470 flag marks. Removing the specified centered three-dimensional contrast space gives 347 and 1467, while also removing the constant gives 1466 in the flag space. Compression and negative centering produce the exact response ratio $2:-1:-1$. Assigning the first component to the proton and one of the equal components to gravity, with the prescribed SNR amplitude, recovers the shared half correction.

The dimension counts and response ratio are mathematical results under the stated constructions. The physical assignment and the selection of the correction amplitude remain hypotheses. In particular, the lower dimension 347 is not the exact value of the shared denominator $D$.

### 7. Numerical comparison

| Calculation | $G$ [10⁻¹¹ m³ kg⁻¹ s⁻²] | Source |
|---|---:|---|
| Baseline | 6.674338186956 | [Repository comparison](12-comparisons.md#gravity) |
| Extension | 6.674338186958 | [Version 1.1](https://doi.org/10.5281/zenodo.25687447) |

| Quantity and unit | Model value | Reference value | $z$ |
|---|---:|---:|---:|
| $G$ [10⁻¹¹ m³ kg⁻¹ s⁻²] | 6.674338186958 | 6.67430(15) | +0.255 |
| $m_e$ [10⁻³¹ kg] | 9.109383713922 | 9.1093837139(28) | +0.008 |
| $m_p$ [10⁻²⁷ kg] | 1.672621925959 | 1.67262192595(52) | +0.017 |
| $R_\infty$ [m⁻¹], CODATA 2022 | 10973731.56815415 | 10973731.568157(12) | -0.238 |
| $R_\infty$ [m⁻¹], hydrogen spectroscopy | 10973731.56815415 | 10973731.568152(14) | +0.153 |

The first four references are from [CODATA 2022](https://physics.nist.gov/cuu/Constants/Table/allascii.txt). The last compares the same model Rydberg constant with the hydrogen-spectroscopy reference given in the paper. Each residual uses the quoted reference uncertainty and is evaluated before rounding. These values share inputs and are not independent statistical tests.

The mass relations and the direct index are conditional structural prescriptions. Their numerical agreement does not derive the gravitational interaction, the SI unit, or the physical assignment of the finite-geometry contrasts.

### 8. Reproduction

Run the standalone verification from the repository root (Python 3.10 or later, with the required dependencies):

```bash
python verification/structural_origin_of_gravity_v1.1_verify.py
```

To reproduce the extension directly from [Zenodo v1.1](https://doi.org/10.5281/zenodo.25687447), download both Python files and run in their download directory with Python 3.10 or later and `mpmath` installed:

```bash
python structural_origin_of_gravity_v1.1.py
python structural_origin_of_gravity_v1.1_verify.py
```

The verifier checks finite geometry and numerical results. Keep assertions enabled. See [verification instructions](17-reproduction.md#verification).


<details>
<summary>Historical numbered Paper 3 equations (repository baseline)</summary>

The gravity-sector structural indices are

```math
\Psi_G
=
8R
\left[
(3R)(3S)-P_{\min}^2
\right],
\qquad
\Psi_{G0}
=
RS^2(12\cdot24),
```

```math
\Psi_G^{*}
=
4\Psi_G
-
3\left(
1+\frac{1}{\Psi_{G0}}
\right).
```

Using the inherited electromagnetic coupling and the common branch

```math
A_d=\frac{8R}{S},
```

the gravitational relation is written as

```math
G^{-1/2}
=
\alpha^{-1}
A_d
\pi
\left[
(3R)(3S)-P_{\min}^2
\right].
```

Equivalently,

```math
\sqrt{G}
=
\left\{
\alpha^{-1}
A_d
\pi
\left[
(3R)(3S)-P_{\min}^2
\right]
\right\}^{-1},
\qquad
G=(\sqrt{G})^2.
```

The SI mass scales are connected through

```math
M_{\mathrm{Pl}}
=
\sqrt{\frac{\hbar c}{G}},
```

```math
M_p
=
M_{\mathrm{Pl}}
\alpha^{12}
\left(
\frac{m_p}{m_e}
\right)^2
\left(
1+\frac{1}{\Psi_G^{*}}
\right)^{-1/2},
```

```math
M_e
=
M_{\mathrm{Pl}}
\alpha^{12}
\left(
\frac{m_p}{m_e}
\right)
\left(
1+\frac{1}{\Psi_G^{*}}
\right)^{-1/2}.
```

**Structure map — Gravity-Sector Inheritance**

```mermaid
---
config:
  theme: 'base'
  themeVariables:
    primaryColor: '#000000'
    primaryTextColor: '#ffffff'
    primaryBorderColor: '#ffffff'
    secondaryColor: '#0000ff'
    lineColor: '#00ffff'
---
flowchart TB
    subgraph Common["Common Structure"]
        R["R = 13/6"]
        S["S = 31/24"]
        Pmin["Pmin = 2"]
    end

    subgraph CommonBranch["Common Branch Structure"]
        Ad["Ad = 8R/S"]
    end

    subgraph Electron["Electron structure"]
        alpha["α⁻¹ = 4πBα(1 + 1/Ψe_eff)"]
        mp_me["mp/me = α⁻¹Ad(1 − 1/Ψp_eff)"]
    end

    subgraph Gravity["Gravity"]
        Ginv["G⁻¹⁄² = α⁻¹Adπ[(3R)(3S) − Pmin²]"]
        M_p["Mp = MPl α¹²(mp/me)²(1 + 1/ΨG*)⁻¹⁄²"]
        M_e["Me = MPl α¹²(mp/me)(1 + 1/ΨG*)⁻¹⁄²"]
    end

    R --> Ad
    S --> Ad
    R --> Ginv
    S --> Ginv
    Pmin --> Ginv
    Ad --> Ginv
    alpha --> mp_me
    alpha --> Ginv
    alpha --> M_p
    alpha --> M_e
    mp_me --> M_p
    mp_me --> M_e
```

</details>
