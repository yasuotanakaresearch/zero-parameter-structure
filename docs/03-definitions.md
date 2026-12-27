## Common Structural Definitions

### Minimal-axiom backbone

Use the discrete unit-shift notation

```math
A_\sharp:=A+1,
\qquad
A^\flat:=A-1.
```

The minimal causal-inheritance conditions select

```math
q=2,
\qquad
q_\sharp=q+1=3.
```

The generated structural sequences are

```math
X(n,s)=q_\sharp q^n+s,
\qquad
X(n):=X(n,0),
```

```math
Y(n)=q^{n+1}-1.
```

### Normalized product map

The unit-normalized bilinear product is

```math
P(n)
=
\frac{X(n)Y(n)}{q_\sharp}.
```

At the distinguished arguments $1,q,q^2$,

```math
\bigl(P(1),P(q),P(q^2)\bigr)
=
(6,28,496).
```

These coincide with the first three even perfect numbers, but this correspondence is downstream of the minimal $q\to X/Y$ construction.

### Structural ratios $R$ and $S$

The structural ratios are defined directly from the generated $X/Y$ hierarchy:

```math
R
=
\frac{X(q)_\sharp}{X(1)}
=
\frac{13}{6},
```

```math
S
=
\frac{Y(q^2)}{X(q_\sharp)}
=
\frac{31}{24}.
```

Since

```math
X(q^2)=qX(q_\sharp)
```

for the selected pair, the second relation gives

```math
\frac{q}{S}
=
\frac{X(q^2)}{Y(q^2)}
=
\frac{48}{31}.
```

The product map provides exact equivalent closure representations,

```math
R
=
q+\frac{1}{P(1)},
```

```math
S
=
\frac{P(q^2)}
{P(1)q^{P(1)}},
```

```math
R-S
=
\frac{P(q)}
{q^{P(1)-1}}
=
\frac{7}{8},
```

but these are retained as equivalent forms rather than as the primary definitions of $R$ and $S$.

### Legacy downstream interface

The existing sector-level formulas use the legacy labels

```math
P_{\min}=2,
\qquad
P_{\mathrm{mid}}=5,
\qquad
P_{\max}=7.
```

These values are retained unchanged for compatibility with the current paper-series formulas. They are downstream compatibility labels and should not be confused with the foundational product-map values

```math
\bigl(P(1),P(q),P(q^2)\bigr)=(6,28,496).
```

### Derived common branch structure

The four common branch quantities are defined compactly by

```math
\begin{pmatrix}
B_{\alpha} & B_q \\
A_d & A_{\tau}
\end{pmatrix}
=
\begin{pmatrix}
3R^2 \\
8R
\end{pmatrix}
\begin{pmatrix}
S^{-1} & S
\end{pmatrix}.
```

Expanding the matrix gives

```math
B_{\alpha}=\frac{3R^2}{S},
\qquad
B_q=3R^2S,
\qquad
A_d=\frac{8R}{S},
\qquad
A_{\tau}=8RS.
```

The factorization implies

```math
\frac{B_q}{B_{\alpha}}
=
\frac{A_{\tau}}{A_d}
=
S^2,
\qquad
B_{\alpha}A_{\tau}
=
B_qA_d
=
24R^3.
```

The up-branch amplification factor can be written in either form

```math
A_u
=
\pi R A_d
=
\frac{8\pi R^2}{S}
=
\frac{8\pi}{3}B_{\alpha}.
```

These branch quantities are derived algebraic descendants of `R` and `S`, not additional independent structural inputs. They provide the common interface to the sector-specific relations below.

**Structure map — Minimal-Axiom and Common Branch Structure**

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
    subgraph MinimalAxioms["Minimal Axiomatic Structure"]
        C["causal inheritance update identity"]
        Q["q = 2,  q♯ = 3"]
        XY["X(n,s) = q♯qⁿ+s;  Y(n) = qⁿ⁺¹−1"]
        P["P(1), P(q), P(q²) = 6, 28, 496"]
        RS["R = 13/6;  S = 31/24;  q/S = 48/31"]
    end

    subgraph CommonBranch["Derived Common Branch Structure"]
        branch_matrix["[Bα  Bq; Ad  Aτ] = [3R²; 8R] [S⁻¹  S]"]
        Balpha["Bα = 3R²/S"]
        Bq["Bq = 3R²S"]
        Ad["Ad = 8R/S"]
        Atau["Aτ = 8RS"]
        Au["Au = πRAd = (8π/3)Bα"]
    end

    C --> Q
    Q --> XY
    XY --> P
    XY --> RS
    RS --> branch_matrix
    branch_matrix --> Balpha
    branch_matrix --> Bq
    branch_matrix --> Ad
    branch_matrix --> Atau
    Ad --> Au
```

---

