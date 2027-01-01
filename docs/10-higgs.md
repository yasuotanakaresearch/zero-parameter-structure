# Higgs and Electroweak Scales (w v1.0)

[Back to numerical comparisons](../README.md#higgs-and-electroweak-scales-w-v10) · [Verification](../verification/structural_relations_for_weak_boson_masses_v1.0_verify.py)

This page describes the standalone paper *Structural Relations for Weak-Boson Masses: The Higgs Scale, the Electroweak Vacuum, and the On-Shell Weak Mixing Angle*, Version 1.0, by Y. Tanaka. The earlier numbered Paper 6 implementation is retained separately in the repository; its strong-coupling term is **not** part of w v1.0.

## 1. Common structural inputs

The model adopts the multiplicative generation framework of [Minimal Axioms v1.3](https://doi.org/10.5281/zenodo.25830721):

```math
q=2,\quad q_{\#}=3,\quad
X(n)=q_{\#}q^n,\quad Y(n)=q^{n+1}-1,
\quad P(n)=\frac{X(n)Y(n)}{q_{\#}}.
```

```math
R(n)=q\frac{X(n)+1}{X(n)},\qquad
S(n)=q\frac{Y(n)}{X(n)}.
```

The selected ratios and integers are $R=R(q)=13/6$, $S(4)=31/24$, $P(1)=6$, $P(2)=28$, and $P(4)=496$.

The baseline inverse fine-structure constant and the electron mass energy equivalent are

```math
a=\alpha_{\mathrm{ele}}^{-1}(0)=137.035999177055,
\qquad m_e=0.51099895069\;\mathrm{MeV}.
```

Natural units $\hbar=c=1$ are used. The electron mass converts dimensionless ratios into physical masses.

## 2. Higgs mass and electroweak vacuum

The common base and Higgs correction are prescribed by

```math
B_H=P(1)R\alpha^{-2}=13\alpha^{-2},
\qquad
C_H=[X(3)-1]Y(4)=23\cdot31=713.
```

```math
\boxed{\frac{m_H}{m_e}=B_H+C_H}.
```

The vacuum correction is represented by a quadratic form with $\boldsymbol b=(3,2,1)^\mathsf{T}$:

```math
M_v=\begin{pmatrix}
C_H&-1/2&0\\
-1/2&0&0\\
0&0&-1/3
\end{pmatrix},
\qquad
\Psi_v=\boldsymbol b^\mathsf{T}M_v\boldsymbol b
=9C_H-6-\frac13=\frac{19232}{3}.
```

```math
\boxed{\frac{v}{m_e}=2B_H-\Psi_v},
\qquad
y_e=\frac{\sqrt{2}\,m_e}{v}.
```

The Yukawa relation is the tree-level normalization, not a running Yukawa coupling evaluated at a specified renormalization scale.

## 3. A shared weak-boson prescription

At the selected level $n=q^2=4$,

```math
T_0=\frac{P(4)}{Y(4)}=16,
\qquad
T_1=\frac{S(4)}{Y(4)}=\frac1{24},
\qquad
T_0T_1=\frac23.
```

```math
T_\theta=T_0+T_1=\frac{385}{24},
\quad A=P(2)-1=27,
\quad N_\theta=A+\frac{T_\theta}{A}=\frac{17881}{648}.
```

The charged correction and proposed on-shell weak mixing angle use the same $T_\theta$:

```math
\epsilon_W=\frac1{C_HT_\theta}=\frac{24}{274505},
\qquad
\boxed{m_W=\frac{v}{\sqrt{2}R}(1+\epsilon_W)}.
```

```math
F_{\mathrm{act}}=\frac{N_\theta}{N_\theta-1}
=\frac{17881}{17233},
\qquad
\boxed{\sin^2\theta_W=2\pi\alpha(0)R^2 F_{\mathrm{act}}}.
```

The on-shell definition fixes the neutral mass:

```math
\boxed{m_Z=\frac{m_W}{\sqrt{1-\sin^2\theta_W}}}.
```

The angle differs from the effective leptonic and running electroweak mixing angles.

### Internal consistency

With $r_W=\sqrt2 Rm_W/v$ and $k=\sin^2\theta_W/(2\pi\alpha R^2)$, eliminating the common $T_\theta$ gives

```math
(r_W-1)\left(\frac{k}{k-1}-A\right)=\frac1{AC_H}.
```

This is an exact identity for the two assumed prescriptions, not a derivation of the selected level.

### Structure map

```mermaid
flowchart TB
    C["Minimal axioms: q = 2, q# = 3"]
    R["R = 13/6"]
    alpha["Inverse α(0)"]
    B["BH = 13α⁻²"]
    CH["CH = 713"]
    V["v/me = 2BH − 19232/3"]
    H["mH/me = BH + CH"]
    Y["ye = √2 me/v"]
    T["Tθ = 16 + 1/24 = 385/24"]
    N["Nθ = 27 + Tθ/27"]
    F["Fact = Nθ/(Nθ−1)"]
    W["mW = v/(√2 R) × (1 + 1/(CH Tθ))"]
    S["sin²θW = 2παR² Fact"]
    Z["mZ = mW/√(1−sin²θW)"]
    C --> R
    C --> CH
    C --> T
    alpha --> B
    B --> V
    B --> H
    CH --> V
    CH --> H
    V --> Y
    V --> W
    CH --> W
    R --> W
    T --> W
    T --> N --> F --> S
    alpha --> S
    R --> S
    W --> Z
    S --> Z
```

## 4. Exact determinant identity and its scope

Set

```math
h=\begin{pmatrix}4\\1/\sqrt{24}\end{pmatrix},
\qquad
\Omega_T=\begin{pmatrix}0&h^\mathsf{T}\\-h&0_{2\times2}\end{pmatrix},
\qquad M=AI_3+\Omega_T.
```

Then $h^\mathsf{T}h=T_\theta$, and the lower-block Schur complement is $A+T_\theta/A=N_\theta$. The active-plane projector is $P_{\mathrm{act}}=-\Omega_T^2/T_\theta$.

For a real unit vector $u$ in this plane,

```math
u^\mathsf{T}M^{-1}u=\frac{A}{A^2+T_\theta}.
```

By the matrix determinant lemma,

```math
\boxed{\frac{\det M}{\det(M-uu^\mathsf{T})}
=\frac{A^2+T_\theta}{A(A-1)+T_\theta}
=F_{\mathrm{act}}}.
```

The direction independence on the active plane is exact. The choice of the plane, the subtraction strength, the use of the first power of this ratio, and its physical role as a weak-angle multiplier are additional hypotheses.

## 5. Numerical comparisons

| Quantity | Model value | Reference value | $z$ |
|---|---:|---:|---:|
| $m_H$ [GeV] | 125.1120868 | 125.13 ± 0.11 | -0.163 |
| $v/m_e$ | 481839.8252 | 481839.8364 ± 0.1239 | -0.091 |
| $m_W$ [GeV] | 80.3625242663 | 80.3625 ± 0.0077 | +0.00315 |
| $\sin^2\theta_W$ (on shell) | 0.223336814102 | 0.22320455 ± 0.00026441 | +0.500 |
| $m_Z$ [GeV] | 91.1878990860 | 91.1879 ± 0.0020 | -0.00046 |

The same calculation gives $v=246.2196451$ GeV and $y_e=2.935028382\times10^{-6}$.

The mass references are from [PDG 2026](https://pdg.lbl.gov/2026/tables/rpp2026-sum-gauge-higgs-bosons.pdf). The vacuum comparison uses $v_{G_F}=(\sqrt2 G_F)^{-1/2}$ with [CODATA 2022](https://physics.nist.gov/cuu/Constants/Table/allascii.txt). The angle reference is computed from the separately tabulated W/Z mass ratio $r=0.88136\pm0.00015$ as $1-r^2$, with first-order uncertainty $2r\,u_r$. This is not the quotient of the individual mass centers.

The signed residual $z$ uses the quoted reference uncertainty alone. Mass and angle comparisons share information; they are not independent tests or a joint fit. The extra digits allow arithmetic reproduction, not equivalent physical precision.

## 6. Comparison of the three inverse-coupling inputs

| Source | $\alpha^{-1}(0)$ | $z_\alpha$ |
|---|---:|---:|
| CODATA 2022 | 137.035999177(21) | — |
| [Electromagnetic v1.1](https://doi.org/10.5281/zenodo.22730591) (baseline) | 137.035999177055 | +0.002619 |
| [Fano/SNR v1.1](https://doi.org/10.5281/zenodo.25835213) | 137.035999177035 | +0.001667 |

The same selected input is propagated through both the Higgs/vacuum scale and the weak mixing angle.

| Input | $m_W$ [GeV] | $\sin^2\theta_W$ | $m_Z$ [GeV] |
|---|---:|---:|---:|
| CODATA | 80.362524266251 | 0.223336814101825 | 91.187899085976 |
| Electromagnetic | 80.362524266316 | 0.223336814101735 | 91.187899086045 |
| SNR | 80.362524266293 | 0.223336814101768 | 91.187899086020 |

The SNR substitution shifts $m_W$ and $m_Z$ by approximately -0.02377 eV and -0.02506 eV. All six headline quantities round identically for the three inputs. The CODATA electron-mass uncertainty alone propagates to about 25.2 eV in $m_W$ and 28.6 eV in $m_Z$ at fixed theoretical $\alpha$, far above the model-input differences. These widths do not quantify uncertainty of the structural model itself.

## 7. Structural sensitivity and physical limitations

- Changing only the charged correction relative to the earlier prescription lowers $m_Z$ by 6.25 MeV. Changing only the angle raises it by 7.14 MeV. The combined change is about +0.89 MeV, demonstrating partial cancellation.
- The continuous family $T(n)=2^n+2/(3\cdot2^n)$ gives monotonically decreasing W and Z masses at the fixed inputs. Inverting the individual Z-mass reference band of one quoted uncertainty gives $14.3975\le T\le17.8480$. Among positive integer levels, only $n=4$ lies in this interval. A continuum of values remains compatible; the exact sum $385/24$ is not selected by this comparison.
- Dropping $1/24$ changes the W and Z masses by only about +0.0183 MeV and +0.0483 MeV. The present uncertainties do not resolve this small term.
- In the $1/(1-\Delta r)$ convention the effective correction required by the assumed relations is

```math
\Delta r_{\mathrm{eff}}
=1-\frac1{F_{\mathrm{act}}(1+\epsilon_W)^2}
\simeq0.036408085159.
```

This is an inferred consistency relation, not an electroweak loop calculation. The corresponding tree-level gauge-angle and neutral-deformation parameters needed to match both masses in the restricted illustrative theory are $x_*\simeq0.21520555$ and $\eta_*\simeq+0.01046949$. A heavy singlet-vector example instead induces $\eta\le 0$ and cannot reproduce the pair within that restricted model.

The numerical comparisons informed the choice of the prescriptions. No continuous parameter is adjusted in the subsequent fixed calculation, but the coefficients are not yet derived from electroweak dynamics. A physical derivation must explain the selected level, relative gauge normalization, charged correction, and the weak-angle multiplier together.

## 8. Reproduction

Run the standalone verification from the repository root (Python 3.10 or later, with SymPy installed):

```bash
python verification/structural_relations_for_weak_boson_masses_v1.0_verify.py
```

To reproduce the calculation directly from the w v1.0 paper files, download both Python files and run in their download directory with Python 3.10 or later:

```bash
python structural_relations_for_weak_boson_masses_v1.0.py
python structural_relations_for_weak_boson_masses_v1.0_verify.py
```

The compact program uses only the Python standard library and reproduces the headline numerical values. The verifier requires SymPy and checks the structural identities, numerical comparisons, and sensitivity tests. Keep assertions enabled. Add `--compare-alpha` to the verification command to display the three inverse-coupling comparisons. See [verification instructions](17-reproduction.md#verification).

The original numbered launcher remains available as a separate baseline. Its historical formulas are recorded below to distinguish them from the published w v1.0 equations.


<details>
<summary>Historical numbered Paper 6 formulas (repository baseline; not w v1.0)</summary>

The Higgs-sector base structure is

```math
B_H
=
12R\alpha^2_{[1\to2]}
=
12R\alpha^{-2}.
```

The Higgs mass and electroweak vacuum expectation value are represented by

```math
\frac{m_H}{m_e}
=
\frac{1}{2}B_H+\Psi_H,
\qquad
\frac{v}{m_e}
=
B_H-\Psi_v,
```

The Higgs-sector structural indices are generated directly from the common branch ratio $R$:

```math
\Psi_H
=
12\left[
4(3R^2)+3
\right]
=
712,
\qquad
\Psi_v
=
3^2\Psi_H
=
6408.
```

The electron Yukawa coupling follows from the vacuum-scale ratio:

```math
 y_e
 =
 \frac{\sqrt{2}}{v/m_e}
 =
 \frac{\sqrt{2}\,m_e}{v}.
```

The weak mixing relation is

```math
\sin^2\theta_W
=
2\pi\alpha R^2
\left(
1+3^{-3}
\right),
\qquad
\cos\theta_W
=
\sqrt{1-\sin^2\theta_W}.
```

The $W$-boson mass ratio and physical mass scale are

```math
\frac{m_W}{m_e}
=
\frac{y_e^{-1}}{R}
\left(
1+\frac{1}{\Psi_v}
\right).
```

The $Z$-boson mass is then

```math
m_Z
=
\frac{m_W}{\cos\theta_W}.
```

Finally, the structural boundary value of the strong coupling is

```math
\alpha_s(m_Z)
=
1-\frac{m_W}{m_Z}.
```

**Structure map — Higgs, Electroweak, and Strong-Coupling Structure**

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
    end

    subgraph Electron["Electron structure"]
        alpha["α⁻¹ = 4πBα(1 + 1/Ψe_eff)"]
    end

    subgraph Neutrino["Neutrino"]
        B_nu["Bν = 12S α²[2→0] = 12Sα⁴"]
    end

    subgraph HiggsElectroweak["Higgs, Electroweak, and Strong-Coupling Scales"]
        B_H["BH = 12R α²[1→2] = 12Rα⁻²"]
        mH_me["mH/me = (1/2)BH + ΨH"]
        v_me["v/me = BH − Ψv"]
        y_e["ye = √2/(v/me) = √2 me/v"]
        mW_me["mW/me = ye⁻¹/R (1 + 1/Ψv)"]
        sin2theta_W["sin²θW = 2παR²(1 + 3⁻³)"]
        mZ["mZ = mW/√(1 − sin²θW) = mW/cosθW"]
        alpha_s["αs(mZ) = 1 − mW/mZ"]
    end

    R --> B_H
    R --> mW_me
    R --> sin2theta_W

    B_nu <-->|structural duality| B_H

    alpha --> B_H
    alpha --> sin2theta_W

    B_H --> mH_me
    B_H --> v_me
    v_me --> y_e
    y_e --> mW_me
    sin2theta_W --> mZ
    mW_me --> alpha_s
    mZ --> alpha_s

    linkStyle 3 stroke:#FF0000
```

</details>
