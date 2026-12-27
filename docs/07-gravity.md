### Gravity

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

