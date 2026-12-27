### Electromagnetic Coupling and Mass Hierarchy

Paper 2 Version 1.1 rewrites the charged-particle sector directly in the generated
$q/X/Y/P$ hierarchy and derives the common electron--proton precursor internally
before the starred corrections are evaluated.

Define

```math
C_e
=
X(q,+1)Y(q^2)
=
13\cdot31
=
403,
```

```math
C_G
=
X(q_\sharp,-1)Y(q_\sharp)
=
23\cdot15
=
345.
```

The common precursor is

```math
\Psi_{Gp}
=
\frac{C_e-Y(0)}{X(q)}
=
\frac{67}{2}.
```

This gives the forward structural ordering

```math
C_e
\longrightarrow
\Psi_{Gp}
\longrightarrow
\left(\Psi_e^*,\Psi_p^*\right).
```

The electron and proton starred corrections are

```math
\Psi_e^*
=
\frac{X(q)}{\Psi_{Gp}-P(1)^{-1}}
=
\frac{9}{25},
```

```math
\widehat{\Psi}_{Gp}
=
C_G+q-\Psi_{Gp}^{-1},
\qquad
\Psi_p^*
=
\frac{q^3}{\widehat{\Psi}_{Gp}}
=
\frac{536}{23247}.
```

The charged-sector backbones are evaluated as sparse weighted contractions. For the electron,

```math
\Psi_{e0}
=
K(0)
\begin{pmatrix}1&-1\end{pmatrix}
\begin{pmatrix}
C_eY(q^2)\\
Y(q)^2
\end{pmatrix}
=
6222,
```

```math
\Psi_e
=
K(0)
\begin{pmatrix}1&-1&-q_\sharp\end{pmatrix}
\begin{pmatrix}
C_eY(q^2)\\
Y(q)^2\\
\Psi_e^*
\end{pmatrix}
=
6222-\frac{27}{50}.
```

For the proton,

```math
\Psi_{p0}
=
\frac{K(1)}{X(q)}
\begin{pmatrix}1&1\end{pmatrix}
\begin{pmatrix}
C_eX(q,+1)\\
Y(q)^2
\end{pmatrix}
=
661,
```

```math
\Psi_p
=
\frac{K(1)}{X(q)}
\begin{pmatrix}1&1&q\end{pmatrix}
\begin{pmatrix}
C_eX(q,+1)\\
Y(q)^2\\
\Psi_p^*
\end{pmatrix}
=
661+\frac{134}{23247}.
```

For the neutron,

```math
\Psi_n^*
=
\frac{1}{q_\sharp^4}
\frac{P(q)-q_\sharp^{-1}}{P(q)+1},
```

```math
\Psi_{n0}
=
K(1)X(q)
\begin{pmatrix}1&1\end{pmatrix}
\begin{pmatrix}C_e\\q^2\end{pmatrix}
=
7326,
```

```math
\Psi_n
=
K(1)X(q)
\begin{pmatrix}1&1&-q_\sharp\end{pmatrix}
\begin{pmatrix}C_e\\q^2\\\Psi_n^*\end{pmatrix}
=
7326-\frac{166}{261}.
```

For the muon,

```math
\Psi_{\mu0}
=
\frac{K(1)}{X(q^2)}
\begin{pmatrix}1&1\end{pmatrix}
\begin{pmatrix}C_eX(q,+1)\\Y(q)^2\end{pmatrix}
=
\frac{661}{4},
```

```math
\Psi_\mu^*
=
\frac{q^4K(q)}{Y(q)^2}
\frac{\Psi_{e0}-Y(q)}{\Psi_{p0}},
```

```math
\Psi_\mu
=
\frac{K(1)}{X(q^2)}
\begin{pmatrix}1&1&-q\end{pmatrix}
\begin{pmatrix}
C_eX(q,+1)\\
Y(q)^2\\
\Psi_\mu^*
\end{pmatrix}
=
\frac{661}{4}-\frac{31075}{64778}.
```

The tau index remains

```math
\Psi_\tau=662.
```

At the observable level, the two common correction maps remain

```math
1+\Psi_i^{-1},
\qquad
1-\Psi_i^{-1}.
```

The inverse electromagnetic coupling and mass ratios are

```math
\alpha^{-1}(0)
=
4\pi B_\alpha
\left(1+\frac{1}{\Psi_e}\right),
```

```math
\frac{m_p}{m_e}
=
\alpha^{-1}(0)A_d
\left(1-\frac{1}{\Psi_p}\right),
\qquad
\frac{m_n}{m_e}
=
\alpha^{-1}(0)A_d
\left(1-\frac{1}{\Psi_n}\right),
```

```math
\frac{m_\mu}{m_e}
=
K(1)\,4\pi B_\alpha
\left(1+\frac{1}{\Psi_\mu}\right),
\qquad
\frac{m_\tau}{m_\mu}
=
K(1;4,-1)A_\tau
\left(1+\frac{1}{\Psi_\tau}\right),
```

with

```math
\frac{m_\tau}{m_e}
=
\frac{m_\tau}{m_\mu}
\frac{m_\mu}{m_e}.
```

The electron mass-energy normalization retains the Version 1.0 product-map representation

```math
\Psi_{me}
=
\begin{pmatrix}q&q^{-1}&-1\end{pmatrix}
\begin{pmatrix}
P(1)P(q)P(q^2)\\
P(q)\Psi_{p0}\\
P(q)
\end{pmatrix}
=
175882,
```

and Version 1.1 makes explicit the equivalent neutron-backbone form

```math
\Psi_{me}
=
qX(q)\Psi_{n0}+qP(q)+q
=
175882.
```

The secondary electron-mass quantity is

```math
\Psi_{me}^*
=
\frac{\Psi_{me}-\Psi_{e0}/q_\sharp}{X(q)}
=
14484,
```

with the exact equivalent representations

```math
\Psi_{me}^*
=
\frac{Y(q)}{q_\sharp}\Psi_{e0}-P(q)-P(1),
```

```math
\Psi_{me}^*
=
Y(q)\left(q_\sharp\Psi_{p0}+P(q)\right)
+
\frac{\Psi_{n0}}{K(1)X(q)},
```

```math
\Psi_{me}^*
=
q\Psi_{n0}-P(1)P(q).
```

The electron--neutron backbones also reconstruct the same precursor through

```math
\Psi_{Gp}
=
\frac{1}{q}
\left(
\Psi_{n0}-\frac{Y(q)}{P(1)}\Psi_{e0}
\right)
=
\frac{1}{2}
\left(
\Psi_{n0}-\frac{7}{6}\Psi_{e0}
\right)
=
\frac{67}{2}.
```

This second route is an internal closure check; the defining route remains

```math
C_e\longrightarrow\Psi_{Gp}.
```

Finally,

```math
m_e c^2
=
\frac{(c/10^3)^2}
{\Psi_{me}\left[1+(\Psi_{me}^*)^{-2}\right]}
10^{-6}
\ \mathrm{MeV}.
```

**Structure map — Electromagnetic and Charged-Particle Structure**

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
    subgraph CommonBranch["Common Branch Structure"]
        Balpha["Bα = 3R²/S"]
        Ad["Ad = 8R/S"]
        Atau["Aτ = 8RS"]
    end

    subgraph Precursor["Version 1.1 Common Precursor"]
        Ce["Ce = X(q,+1)Y(q²) = 403"]
        Gp["ΨGp = (Ce − Y(0))/X(q) = 67/2"]
        Estar["Ψe* = 9/25"]
        Pstar["Ψp* = 536/23247"]
        EN["(Ψn0 − (7/6)Ψe0)/2 = 67/2"]
    end

    subgraph Charged["Charged-Particle Structure"]
        alpha["α⁻¹ = 4πBα(1 + 1/Ψe)"]
        mp_me["mp/me = α⁻¹Ad(1 − 1/Ψp)"]
        mn_me["mn/me = α⁻¹Ad(1 − 1/Ψn)"]
        mmu_me["mμ/me = K(1)4πBα(1 + 1/Ψμ)"]
        mtau_mmu["mτ/mμ = K(1;4,−1)Aτ(1 + 1/Ψτ)"]
    end

    subgraph ElectronMass["Electron Mass-Energy Closure"]
        Pme["Ψme = 175882"]
        Pmestar["Ψme* = 14484"]
        Ee["me c² = (c/10³)² / [Ψme(1 + Ψme*⁻²)]"]
    end

    Ce --> Gp
    Gp --> Estar
    Gp --> Pstar
    EN --> Gp

    Balpha --> alpha
    Ad --> mp_me
    Ad --> mn_me
    Atau --> mtau_mmu
    alpha --> mp_me
    alpha --> mn_me
    Balpha --> mmu_me

    Pme --> Pmestar
    Pme --> Ee
    Pmestar --> Ee
```

