### Cosmology

Paper 1 no longer assumes a single cosmological ratio at the start.  
The cosmological sector begins from the finite pre-exception L1 candidate set

```math
\mathcal U_8
=
\{R(1),R(2),R(3),R(4),S(1),S(2),S(3),S(4)\}.
```

For a positive structural ratio $T$, define the normalized density realization

```math
\Omega_\Lambda(T)=\frac{T}{T+1},
\qquad
\Omega_m(T)=\frac{1}{T+1},
```

```math
\Omega_b(T)=\frac{1}{3T(T+1)},
\qquad
\Omega_{dm}(T)=\Omega_m(T)-\Omega_b(T).
```

Equivalently,

```math
\Omega_\Lambda:\Omega_b:\Omega_m
=
1:\frac{1}{3T^2}:\frac{1}{T}.
```

Every candidate therefore satisfies the exact quadratic relation

```math
\Omega_m^2=3\Omega_\Lambda\Omega_b.
```

For each of the eight candidates, define the normalization-independent structural ratio

```math
Z_c(T)
=
\frac{\Omega_{dm}(T)+\Omega_m(T)}
{\Omega_\Lambda(T)}
=
\frac{6T-1}{3T^2}.
```

The exact rational square-root closure

```math
\sqrt{Z_c(T)}\in\mathbb{Q}
```

reduces the finite L1 set directly as

```math
8\longrightarrow2,
```

with the two survivors

```math
R(q)=R(2)=\frac{13}{6},
\qquad
S(q^2)=S(4)=\frac{31}{24}.
```

Their exact square-root factors are

```math
\sqrt{Z_c(R(q))}=\frac{12}{13},
\qquad
\sqrt{Z_c(S(q^2))}=\frac{36}{31}.
```

The corresponding exact density quadruples are

```math
(\Omega_\Lambda,\Omega_{dm},\Omega_b,\Omega_m)_{R(q)}
=
\frac{1}{247}(169,66,12,78),
```

```math
(\Omega_\Lambda,\Omega_{dm},\Omega_b,\Omega_m)_{S(q^2)}
=
\frac{1}{1705}(961,552,192,744).
```

The $R(q)$ survivor also admits the real timelike Lorentz/light-cone factorization

```math
\gamma=\frac{13}{12},
\qquad
\beta=\frac{5}{13},
\qquad
\gamma\beta=\frac{5}{12},
```

with reciprocal light-cone eigenvalues

```math
\lambda_+=\frac{3}{2},
\qquad
\lambda_-=\frac{2}{3}.
```

This Lorentz/light-cone factorization is an internal structural interpretation of the $R(q)$ survivor; it is **not** used as an additional L1 filter. The theoretical selection therefore terminates at the pair

```math
\{R(q),S(q^2)\}.
```

Observational values are used only downstream for comparison and are not used in the `8 -> 2` selection.

**Structure map — Cosmological Candidate Reduction**

```mermaid
---
config:
  theme: 'base'
  themeVariables:
    primaryColor: '#000000'
    primaryTextColor: '#ffffff'
    primaryBorderColor: '#ffffff'
    lineColor: '#00ffff'
---
flowchart TB
    L1["L1 pre-exception window n = 1,2,3,4"]
    U8["8 candidates: R(1..4), S(1..4)"]
    Density["Density map: ΩΛ, Ωdm, Ωb, Ωm"]
    Zc["Zc(T) = (Ωdm + Ωm)/ΩΛ"]
    Closure["sqrt(Zc) ∈ Q"]
    U2["2 survivors: R(q)=13/6, S(q²)=31/24"]
    Lorentz["R(q): γ=13/12, β=5/13, λ±=3/2,2/3"]
    Obs["Downstream observational comparison"]

    L1 --> U8
    U8 --> Density
    Density --> Zc
    Zc --> Closure
    Closure --> U2
    U2 --> Lorentz
    U2 --> Obs
```

