## Overview

This repository presents a minimal structural framework in which selected physical quantities are examined through fixed dimensionless ratios rather than parameter fitting.

Version 1.0 of the foundational paper derives the common structure from a minimal causal-inheritance update identity. Within the stated conditions, the construction selects

```math
q=2,
\qquad
q_\sharp=q+1=3,
```

and generates the structural sequences

```math
X(n,s)=q_\sharp q^n+s,
\qquad
X(n):=X(n,0),
\qquad
Y(n)=q^{n+1}-1.
```

The fixed `R`- and `S`-branches are then extracted directly from this generated $X/Y$ hierarchy:

```math
R
=
\frac{X(q)_\sharp}{X(1)}
=
\frac{13}{6},
\qquad
S
=
\frac{Y(q^2)}{X(q_\sharp)}
=
\frac{31}{24}.
```

The same branches are carried unchanged across cosmological density relations, electromagnetic coupling, charged-particle mass hierarchy, gravity-sector relations, quark-mass hierarchy, neutrino mass relations, Higgs, electroweak, Yukawa, and strong-coupling scale relations, and cosmological and local kinematic scales.

Finite geometry is retained only as an independent mathematical consistency check of the already-derived structure; it is not used as the generative basis of $q$, $X$, $Y$, $P$, $R$, or $S$.

The repository provides reproducible Python implementations and paper-level numerical comparisons for the **Structural Origin of** series.

---

## Research Concept

The framework separates three levels explicitly:

1. the pre-observational minimal-axiom layer $L1$,
2. downstream structural constructions generated from $L1$,
3. sector-specific physical relations built from the fixed structural ratios.

The logical direction of the foundational construction is

```math
\text{causal inheritance}
\longrightarrow
(q,q_\sharp)
\longrightarrow
(X,Y),
```

followed by the two downstream constructions

```math
(X,Y)\longrightarrow P,
\qquad
(X,Y)\longrightarrow(R,S).
```

No spacetime dimension, physical time, particle property, coupling constant, finite geometry, group theory, string theory, or cosmological observable is used to select $q$ or to define the generated $X/Y$ hierarchy.

The same fixed branches are carried unchanged across different sectors:

- cosmological density relations
- electromagnetic coupling and charged-particle mass hierarchy
- gravity-sector structural relations
- quark-mass hierarchy
- neutrino mass relations
- Higgs, electroweak, Yukawa, and strong-coupling scale relations
- cosmological and local kinematic scales

The central question is whether a common fixed structure can organize numerical relations across particle physics, gravity, and cosmology without observable-by-observable tuning.

For the full research position, assumptions, scope, and limitations, see [CONCEPT.md](CONCEPT.md).

---

## Key Principle

Physical quantities are not adjusted individually to data.  
They are reconstructed from a common fixed structure.

- No adjustable parameters
- No observable-specific fitting
- Fully reproducible relations
- Direct numerical comparison with observation
- Common structural rules across physical categories

---

