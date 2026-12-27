### Higgs, Electroweak, and Strong-Coupling Scales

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

