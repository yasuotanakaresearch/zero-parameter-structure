# Quark Mass Hierarchy (v1.0)

[Back to numerical comparisons](../README.md#quark-masses) · [Verification](../verification/structural_origin_of_quark_mass_v1.0_verify.py)

This page describes *Structural Origin of Quark Mass Hierarchy: A Conservative Transfer Between Generations and Its Effect on CKM Mixing*, Version 1.0 (December 31, 2026), by Y. Tanaka. [Zenodo DOI: 10.5281/zenodo.25838409](https://doi.org/10.5281/zenodo.25838409).

Version 1.0 retains the numbered repository baseline and introduces a conservative transfer between the first and third up-type generations, followed by a conditional CKM alignment calculation. The numbered launcher still evaluates the earlier baseline; its original equations are preserved separately below.

## 1. Common structural inputs

The [minimal axioms v1.3](https://doi.org/10.5281/zenodo.25830721) supply the selected ratios

```math
R=\frac{13}{6},\qquad S=\frac{31}{24}.
```

The mass normalization and branch amplification factors are

```math
B=3R^2 S,\qquad D_d=\frac{8R}{S},
\qquad D_u=\pi R D_d.
```

The electron mass energy equivalent $m_ec^2=0.510998950690048$ MeV is taken from the [electromagnetic paper v1.1](https://doi.org/10.5281/zenodo.22730591).

## 2. Generation structure

For generation index $N_q=0,1,2$ and sector $f=u,d$, write

```math
\boxed{\frac{m_q}{m_e}=B D_f^{N_q}K_q},
\qquad K_q=N_q+C_q E_q.
```

Here $C_q$ is the offset and $E_q$ is its response. The baseline takes $E_q=1$.

| Flavor | $u$ | $d$ | $c$ | $s$ | $t$ | $b$ |
|---|---:|---:|---:|---:|---:|---:|
| $N_q$ | 0 | 0 | 1 | 1 | 2 | 2 |
| $C_q$ | $3/13$ | $1/2$ | $1/2$ | $-1/4$ | $3/13$ | $1/2$ |
| $K_q^0$ | $3/13$ | $1/2$ | $3/2$ | $3/4$ | $29/13$ | $5/2$ |

The second-generation offsets differ from a direct extension of the endpoint rule. This discrete assignment (the second-generation twist) is retained as a hypothesis.

## 3. Conservation and selection of the transfer

The [Vacancy Axiom](https://doi.org/10.5281/zenodo.25832070) supplies an elementary row-preserving update,

```math
\Delta W=h e_\ell(e_i-e_j)^{\mathsf T},
\qquad \Delta W\mathbf1=0.
```

Model the six flavors as six response channels in a row. This is an additional interpretation, not a particle conversion or energy transfer. For a nonzero single-pair response change,

```math
E=\mathbf1+h(e_i-e_j),\qquad 0<h<1,
\qquad
\sum_q\Delta E_q=0,\qquad
\sum_q\Delta K_q=h(C_i-C_j).
```

Preserving both sums requires equal offsets; the admissible unordered pairs are $\{u,t\},\{d,b\},\{d,c\},\{c,b\}$.

The squared displacement in the coefficient vector is $2h^2C_i^2$. Since $3/13<1/2$, the unique minimum among single-pair transfers at fixed step is the up/top pair. Let $a=3h/13$. Transferring $a$ from $K_t^0$ to $K_u^0$ changes their sum of squares by

```math
\Delta\sum K_q^2=-4a+2a^2<0.
```

The reverse direction gives $4a+2a^2>0$. Thus the ordered rules (minimum displacement, then decreased variance) select $t\to u$.

### Normalization of the step

The [Fano response geometry v1.1](https://doi.org/10.5281/zenodo.25835213) supplies 21 incident point-line flags. The space $W$ of zero-sum functions on these flags has dimension 20. Under the assumed normalized rank-one trace on $r$ copies,

```math
h=\frac{\operatorname{Tr}P}{\dim W^{\oplus r}}=\frac{1}{20r}.
```

Choosing two copies gives $h=1/40$. Neither the copy number nor the rank-one trace prescription follows from conservation alone.

## 4. Corrected quark masses

The selected response and resulting coefficients are

```math
\boxed{E_u=\frac{41}{40},\qquad E_t=\frac{39}{40}},
\qquad E_d=E_c=E_s=E_b=1.
```

```math
K_u=\frac{123}{520},\qquad K_t=\frac{89}{40},
\qquad K_u+K_t=\frac{32}{13}.
```

With $M_0=m_e B$, the three generation pairs become

```math
\begin{aligned}
(m_u,m_d)&=M_0\left(\frac{1+h}{2R},\frac12\right),\\
(m_c,m_s)&=M_0\left(\frac32 D_u,\frac34 D_d\right),\\
(m_t,m_b)&=M_0\left(\left[2+\frac{1-h}{2R}\right]D_u^2,\frac52D_d^2\right).
\end{aligned}
```

Only the up and top masses change:

```math
\frac{\Delta m_u}{m_u^0}=\frac{1}{40},
\qquad
\frac{\Delta m_t}{m_t^0}=-\frac{3}{1160}.
```

Conservation of the coefficients is not mass conservation: the mass sum changes by $m_e B a(1-D_u^2)$.

### Structure map

```mermaid
flowchart TB
    RS["Minimal axioms: R = 13/6, S = 31/24"]
    D["B = 3R²S; Dd = 8R/S; Du = πR Dd"]
    N["Generation index N and offsets C"]
    V["Vacancy axiom: conserve sum E and sum K"]
    F["Fano flags: 21 − 1 = 20"]
    H["Two copies, rank-one trace: h = 1/40"]
    T["Single-pair minimum displacement and variance decrease: t → u"]
    K["Ku = 123/520; Kt = 89/40"]
    M["Six masses: mq/me = B Dfⁿ Kq"]
    Z["Linearized running masses at MZ"]
    CK["Four-zero seed and constrained local CKM alignment"]
    RS --> D
    RS --> N
    N --> T
    V --> T
    F --> H --> T
    T --> K
    K --> M
    N --> M
    D --> M
    M --> Z --> CK
```

## 5. Numerical comparisons

| Quantity | Baseline | Model v1.0 | PDG 2025 reference | $z$ |
|---|---:|---:|---:|---:|
| $m_u$ [MeV] | 2.145131 | 2.198759 | 2.16 ± 0.07 | +0.554 |
| $m_d$ [MeV] | 4.647784 | 4.647784 | 4.70 ± 0.07 | -0.746 |
| $m_c$ [MeV] | 1273.622696 | 1273.622696 | 1273 ± 4.6 | +0.135 |
| $m_s$ [MeV] | 93.555391 | 93.555391 | 93.5 ± 0.8 | +0.069 |
| $m_t$ [GeV] | 173.012622 | 172.565175 | 172.56 ± 0.31 | +0.017 |
| $m_b$ [GeV] | 4.184843 | 4.184843 | 4.183 ± 0.007 | +0.263 |

The reference values are from the [PDG 2025 quark summary table](https://pdg.lbl.gov/2025/tables/rpp2025-sum-quarks.pdf). The $u,d,s$ entries are $\overline{\mathrm{MS}}$ masses at 2 GeV; $c,b$ use their own mass scales. The top entry is a direct reconstruction benchmark, not a specified running or exact pole mass.

The signed residual is $z_q=(m_q-m_q^{\mathrm{ref}})/w_q$, with $w_q$ the quoted reference width. The five lighter-quark widths are 90% confidence-level half-widths, not Gaussian one-standard-deviation errors. Accordingly the six-mass RMS $M_6=\sqrt{\sum_q z_q^2/6}$ is a descriptive score, not a chi-square significance.

The baseline score $M_6=0.6863$ becomes $0.3991$ with the transfer. The top discrepancy decreases while the up discrepancy increases. Using the earlier top benchmark $172.57\pm0.29$ GeV gives $0.7099\to0.3991$ with the other references unchanged.

## 6. Connection to CKM mixing

The model estimates running masses at $M_Z$ using the linear-response matrix $T$ of [Huang and Zhou](https://arxiv.org/abs/2009.04851):

```math
m_i^Z=\bar m_i^Z\left[1+\sum_jT_{ij}
\left(\frac{m_j}{\bar m_j}-1\right)\right].
```

The corrected output in MeV, ordered $(t,b,c,s,d,u)$, is approximately $(168421.2,2842.89,622.44,53.475,2.6572,1.2520)$. The input top scheme and linear approximation introduce uncertainties not included in the following scores.

### Mass textures and local alignment

For each sector let $a,b$ be the light and intermediate running masses normalized by the heaviest. The fixed inputs are $x_u=43/56$, $x_d=41/56$. Starting from the [four-zero Hermitian texture](https://doi.org/10.1016/S0370-2693(03)00048-0), use

```math
M=\begin{pmatrix}
0&A&z\\
A&1+a-b-x&G\\
z^*&G&x
\end{pmatrix},
\qquad A_0^2=\frac{ab}{x},\qquad
G_0^2=\frac{(x-a)(x+b)(1-x)}{x}.
```

The seed has $z=0$, $A=A_0$, $G=G_0$. Deformation with $G^2=G_0^2+A_0^2-A^2-|z|^2$ and $\det M=-ab$ preserves the eigenvalues $(a,-b,1)$.

Let $U,D$ be the ordered eigenvectors in the two sectors and $p=1147/24192$:

```math
P=\operatorname{diag}(e^{-i(\pi/2+p)},1,e^{ip}),
\qquad V=U^\dagger P D,
\qquad J=\operatorname{Im}(V_{us}V_{cb}V_{ub}^*V_{cs}^*).
```

The alignment objective is

```math
F=\frac{\operatorname{Tr}(H_uH_d)}
{\operatorname{Tr}H_u\,\operatorname{Tr}H_d},
\qquad H_u=M_u^2,\qquad H_d=PM_d^2P^\dagger.
```

Both local solution branches preserve the seed's $|V_{us}|,|V_{ub}|$; only the fixed branch preserves $J$. Seed values are recomputed for each mass assignment. The calculation tests local stationarity and negative reduced curvature within the imposed texture chart, not global optimization.

| Solution (corrected masses) | $\lvert V_{cb}\rvert$ | $\lvert V_{td}\rvert$ | $10^5 J$ | $\delta$ [degrees] |
|---|---:|---:|---:|---:|
| Seed | 0.04213 | 0.011475 | 3.0848 | 115.12 |
| Fixed $J$ | 0.04203 | 0.008589 | 3.0848 | 65.17 |
| Free $J$ | 0.04203 | 0.008921 | 3.2032 | 70.47 |

The common seed magnitudes for the corrected case are $|V_{us}|=0.224944$ and $|V_{ub}|=0.003693$. The fixed-$J$ phase is approximately supplementary to the seed phase, consistent with the dependence of $J$ on $\sin\delta$ (with a small change in $\theta_{23}$).

Using the [PDG 2025 CKM review](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-ckm-matrix.pdf), define $C_4$ as the RMS of the residuals for three mixing-angle sines and $\delta$ (radians), using the side-specific quoted width. The combined score is

```math
S_{10}=\sqrt{\frac{6M_6^2+4C_4^2}{10}}.
```

| Model | $M_6$ | Fixed $J$: $C_4$ | Fixed $J$: $S_{10}$ | Free $J$: $S_{10}$ |
|---|---:|---:|---:|---:|
| Baseline | 0.6863 | 0.4854 | 0.6139 | 1.1777 |
| $t\to u$, $h=1/40$ | 0.3991 | 0.3243 | 0.3710 | 1.0677 |

These comparisons share inputs and neglect correlations, running-mass uncertainties, and model-selection effects. They are not independent statistical tests.

## 7. Structural sensitivity and physical limitations

- The minimum-displacement result requires exactly one nonzero pair transfer at fixed $h$ and the Euclidean norm in $K$. Splitting the response between $t\to u$ and $b\to d$ in proportions $169:36$ gives a smaller squared displacement $18h^2/205<18h^2/169$ while preserving both sums. Conservation alone does not select a unique update.
- One, two or four copies of the Fano zero-sum space yield $h=1/20,1/40,1/80$ under the same rank-one normalization. The two-copy choice needs an independent physical explanation.
- In the 90-case scan of 15 pairs, two directions and $L=20,40,80$ ($h=1/L$), $t\to u$ at $L=40$ minimizes $S_{10}$ in both branches. The alternate $M_Z$ score favors $L=20$; nearby denominators 42 and 43 improve $S_{10}$ slightly. A mass-only continuous fit chooses $h_*\simeq0.0212541$ ($1/h_*\simeq47.05$), not $1/40$.
- With fixed spectra and seed $|V_{us}|,|V_{ub}|$, the numerator of $F$ is exactly an affine penalty on two magnitudes:

```math
\operatorname{Tr}(H_uH_d)=\text{const}
-(1-b_u^2)\left[(1-b_d^2)|V_{cb}|^2+
(b_d^2-a_d^2)|V_{td}|^2\right].
```

The phase is selected through the imposed texture and constraints, not from an independent dynamical derivation. The fixed structural prescriptions were formulated after numerical exploration. Their numerical reproduction does not establish a physical origin for quark flavor, the texture inputs, or the two-copy normalization. A derivation from heterotic compactification and a proof of global optimality remain open.

## 8. Reproduction

Run the standalone verification from the repository root (Python 3, with NumPy and mpmath installed):

```bash
python verification/structural_origin_of_quark_mass_v1.0_verify.py
```

To reproduce the calculation directly from [Zenodo v1.0](https://doi.org/10.5281/zenodo.25838409), download both Python files and run in their download directory:

```bash
python structural_origin_of_quark_mass_v1.0.py
python structural_origin_of_quark_mass_v1.0_verify.py
```

The compact program uses only the Python standard library. Set `h = 0` for the baseline. The verifier checks exact geometry, mass selection, and both CKM branches. Keep assertions enabled. Use `--mass-only` for standard-library-only checks and `--full` for the 108-case scan in both branches (add `--csv results.csv` to save all 216 rows). The repository's integrated review mode `--review` requires SciPy in addition to NumPy and mpmath and checks the masses, counterexample, and independent CKM solver. See [verification instructions](17-reproduction.md#verification).

<details>
<summary>Historical numbered Paper 4 equations (repository baseline)</summary>

The quark masses are generated by the unified relation

```math
\frac{m_q}{m_e}
=
K_q B_q A_q^{n_q},
\qquad
B_q = 3R^2S.
```

The branch amplification factors are

```math
A_q =
\begin{cases}
A_u & (q=u,c,t), \\
A_d & (q=d,s,b),
\end{cases}
\qquad
A_d = \frac{8R}{S},
\qquad
A_u = \pi R A_d.
```

Equivalently,

```math
A_d = \frac{8R}{S},
\qquad
A_u = \frac{8\pi R^2}{S}
= \frac{8\pi}{3}B_{\alpha}.
```

Here, $A_d$ is the down-branch amplification factor. Its additional appearance in the proton and neutron relations above is treated as the same quark-sector structural connection at the common nucleon scale, rather than as a constituent-counting rule.

The structural coefficients are written directly as

```math
(K_u,K_d,K_c,K_s,K_t,K_b)
=
\left(
\frac{1}{2R},\,
\frac{1}{2},\,
1+\frac{1}{2},\,
1-\frac{1}{4},\,
2+\frac{1}{2R},\,
2+\frac{1}{2}
\right).
```

The generation index is

```math
n_q =
\begin{cases}
0 & (u,d), \\
1 & (c,s), \\
2 & (t,b).
\end{cases}
```

**Structure map — Quark Mass Branch Structure**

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

    subgraph CommonBranch["Common Branch Structure"]
        branch_matrix["[Bα  Bq; Ad  Aτ] = [3R²; 8R] [S⁻¹  S]"]
        Bq["Bq = 3R²S"]
        Ad["Ad = 8R/S"]
        Au["Au = πRAd = (8π/3)Bα"]
    end

    subgraph Quark["Quark"]
        Aq["Aq = Au for q = u,c,t;  Ad for q = d,s,b"]
        Kq["(Ku,Kd,Kc,Ks,Kt,Kb) = (1/(2R), 1/2, 1+1/2, 1−1/4, 2+1/(2R), 2+1/2)"]
        mq_me["mq/me = Kq Bq Aqⁿ"]
    end

    R --> Kq
    branch_matrix --> Bq
    branch_matrix --> Ad
    Ad --> Au
    Ad --> Aq
    Au --> Aq
    Bq --> mq_me
    Aq --> mq_me
    Kq --> mq_me
```

</details>
