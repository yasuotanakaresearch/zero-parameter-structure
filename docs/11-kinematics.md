### Cosmological and Local Kinematic Scales

Using the common branch scale $B_{\alpha}$ and the inherited effective electron index,
the physical baryon density parameter and structural Hubble scale are written as

```math
\Omega_{b,\mathrm{st}}
=
\frac{1}{3R^2+3R},
\qquad
\omega_{\mathrm{st}}
=
\frac{4\pi B_{\alpha}}
{\Psi_e^{\mathrm{eff}}},
```

```math
H_{\mathrm{st}}
=
100
\sqrt{
\frac{\omega_{\mathrm{st}}}
{\Omega_{b,\mathrm{st}}}
}
\ \mathrm{km\,s^{-1}\,Mpc^{-1}}.
```

The corresponding local distance-ladder scale is

```math
H_{\mathrm{ladder,st}}
=
\left(
\frac{R}{2}
\right)
H_{\mathrm{st}}.
```

For the time, acceleration, closure, and velocity relations,
$H_{\mathrm{st}}$ is first converted to SI units:

```math
H_{\mathrm{st}}^{\mathrm{SI}}
=
H_{\mathrm{st}}
\frac{10^3}{\mathrm{Mpc}}
\ \mathrm{s^{-1}}.
```

The structural time and acceleration scales are then

```math
T_{\alpha,\mathrm{st}}
=
B_{\alpha}
\left(
H_{\mathrm{st}}^{\mathrm{SI}}
\right)^{-1},
\qquad
a_{\mathrm{st}}
=
2c
T_{\alpha,\mathrm{st}}^{-1}.
```

The speed-of-light closure relation is

```math
c
=
\frac{1}{2}
a_{\mathrm{st}}
B_{\alpha}
\left(
H_{\mathrm{st}}^{\mathrm{SI}}
\right)^{-1}.
```

The corresponding Local Sheet velocity scale is

```math
v_{\mathrm{LS,st}}
=
\frac{1}{8}
a_{\mathrm{st}}
B_{\alpha}^{-1}
\left(
H_{\mathrm{st}}^{\mathrm{SI}}
\right)^{-1}.
```

**Structure map — Cosmological and Local Kinematic Structure**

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
    end

    subgraph Cosmology["Cosmology"]
        Omage_b["Ωb = 1/(3R² + 3R)"]
    end

    subgraph CosmologicalKinematic["Cosmological and Local Kinematic Scales"]
        omega_st["ωst = 4πBα/Ψe_eff"]
        H_st["Hst = 100√(ωst/Ωb,st) km s⁻¹ Mpc⁻¹"]
        H_ladder["Hladder,st = (R/2)Hst"]
        T_st["Tα,st = Bα(Hst,SI)⁻¹"]
        a_st["ast = 2c(Tα,st)⁻¹"]
        c["c = (1/2)ast Bα(Hst,SI)⁻¹"]
        v_LS["vLS,st = (1/8)ast Bα⁻¹(Hst,SI)⁻¹"]
    end

    Balpha --> omega_st
    Balpha --> T_st
    Balpha --> c
    Balpha --> v_LS

    Omage_b --> H_st

    omega_st --> H_st
    H_st --> H_ladder
    H_st --> T_st
    H_st --> c
    H_st --> v_LS
    T_st --> a_st
    a_st --> c
    a_st --> v_LS
```

---

