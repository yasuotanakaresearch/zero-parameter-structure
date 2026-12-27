# December 2026 publications

[Home](../README.md) · [Original paper list](16-papers.md) · [Documentation](README.md)

## Mathematical model

Y. Tanaka, **Structural Origin of Fano Response Geometry: Signal-to-Noise Selection, Balanced Involutions, and Nucleon Mass Ratios**. Version 1.0, December 26, 2026. [Zenodo DOI 10.5281/zenodo.25659463](https://doi.org/10.5281/zenodo.25659463).

The paper studies a finite incidence geometry and a covariance construction. Section 10 introduces additional assumptions that relate the proton index to mass ratios and the fine-structure constant. Run the [Fano verification script](../verification/structural_origin_of_fano_response_geometry_v1.0_verify.py) separately from the paper launcher.

## Gravity

Y. Tanaka, **Structural Origin of Gravity: A Dimensionless Structural Reading of Newton's Law**. Version 1.1, December 27, 2026. [Zenodo DOI 10.5281/zenodo.25687447](https://doi.org/10.5281/zenodo.25687447).

Sections 2–9 present the baseline. Sections 10–16 extend the calculation using the charged-sector model above. The extension retains the SI normalization and the direct index $\Psi_G=35256/31$. It proposes a shared mass correction

$$
\Psi_G^*=1466-\frac{\Psi_p-661}{2}.
$$

This assignment affects the calculated masses. The direct value of $G$ depends on the charged input $\alpha$ and the direct gravity index.

| Calculation | Numerical coefficient of $G$ in units of $10^{-11}$ m³ kg⁻¹ s⁻² | Source |
|---|---:|---|
| Baseline | 6.674338186956 | [Original table](12-comparisons.md#gravity) |
| Extension | 6.674338186958 | [Version 1.1](https://doi.org/10.5281/zenodo.25687447) |

For the repository checks, follow the [verification instructions](17-reproduction.md#verification). To reproduce the extension directly from Zenodo, download both Python files from the version 1.1 record. Run these commands in the download directory with Python 3.10 or later and `mpmath` installed.

```bash
python structural_origin_of_gravity_v1.1.py
python structural_origin_of_gravity_v1.1_verify.py
```

The second program includes finite-geometry and numerical checks. Keep Python assertions enabled.
