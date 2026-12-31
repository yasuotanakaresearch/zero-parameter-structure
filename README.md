# Zero Parameter Structure

## Why is this so close to 1?

![Adding dark matter and ordinary matter gives 0.317. Dividing its square by three times 0.683 times 0.049 gives 1.000876…](image/cosmology-near-one.webp)

*An illustrative calculation using rounded cosmic density fractions. [What If Both Einstein and Hubble Were Right?](https://zenn.dev/yasuotanaka/articles/4d2b75fc0e74d4?locale=en) (Zenn, English translation).*

Try it in Python with the three rounded values shown above.

```python
print((0.268 + 0.049)**2 / (3 * 0.683 * 0.049))  # 1.000876485293971
```

The [cosmology model](docs/05-cosmology.md) gives exactly one. How closely do other datasets follow the same relation? [See the comparison tables](#theory-vs-observation-summary).

## What does “zero parameter” mean?

This project explores whether common mathematical rules can describe cosmic densities, particle mass ratios and gravity. Once the rules are specified, the scripts evaluate them without adjusting parameters to improve agreement with measurements. The rules are hypotheses. Some comparisons are retrospective, and a close numerical match alone cannot identify a physical mechanism.

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/yasuotanakaresearch/zero-parameter-structure/blob/main/example.ipynb)

## Run a calculation

From the repository root, run the cosmology example or open the interactive menu.

```bash
python -m code.paper1_cosmology
python run_papers.py
```

Run all seven numbered papers with `python run_papers.py --all`. The [reproduction guide](docs/17-reproduction.md) covers individual scripts, the notebook and the verification scripts.

## Mathematical models

| Study | Main question | Publication |
|---|---|---|
| [Minimal axioms](docs/03-definitions.md) | How does the update rule generate the two structural ratios? | [Zenodo](https://doi.org/10.5281/zenodo.18371034) |
| The Vacancy Axiom | How can the contributions from individual parents change while the total inherited by each child stays fixed? | [Zenodo](https://doi.org/10.5281/zenodo.25832069) |
| [Fano response geometry](docs/publications.md#mathematical-model) | How does signal-to-noise selection lead to the Fano plane, and how does the model use it to calculate nucleon mass ratios? | [Zenodo](https://doi.org/10.5281/zenodo.25659462) |

The [Fano model (SNR v1.1)](#fano-response-geometry-snr-v11) connects conservative transfers to a model of charged-lepton mass ratios. The [gravity extension](docs/publications.md#gravity) uses the same proton index to calculate the fine-structure constant and tests a shared correction for the electron and proton masses.

## Physical applications

The IDs match the launcher. Follow a topic for the equations or a module name for the implementation.

| ID | Equations and notes | Python module | Paper |
|---|---|---|---|
| 1 | [Cosmological density ratios](docs/05-cosmology.md) | [`paper1_cosmology`](code/paper1_cosmology.py) | [Zenodo](https://doi.org/10.5281/zenodo.19028107) |
| 2 | [Electromagnetic coupling and charged particles](docs/06-electromagnetism.md) | [`paper2_electron`](code/paper2_electron.py) | [Zenodo](https://doi.org/10.5281/zenodo.19426366) |
| 3 | [Gravity](docs/publications.md#gravity) | [`paper3_gravity`](code/paper3_gravity.py) (baseline) | [Zenodo](https://doi.org/10.5281/zenodo.19427361) |
| 4 | [Quark masses](docs/08-quarks.md) | [`paper4_quark_mass`](code/paper4_quark_mass.py) | [Zenodo](https://doi.org/10.5281/zenodo.20569711) |
| 5 | [Neutrino masses](docs/09-neutrinos.md) | [`paper5_neutrino`](code/paper5_neutrino.py) | [Zenodo](https://doi.org/10.5281/zenodo.20627554) |
| 6 | [Higgs, electroweak and strong coupling](docs/10-higgs.md) | [`paper6_higgs_electroweak`](code/paper6_higgs_electroweak.py) | [Zenodo](https://doi.org/10.5281/zenodo.21429612) |
| 7 | [Cosmological and local kinematics](docs/11-kinematics.md) | [`paper7_cosmological_kinematics`](code/paper7_cosmological_kinematics.py) | [Zenodo](https://doi.org/10.5281/zenodo.21455596) |

## Verification

Run these checks from the repository root. Each script runs independently of the numbered paper launcher.

| Study | Version | Verification script |
|---|---|---|
| Minimal axioms | v1.3 | [`finite_geometric_verification_v1.3.py`](verification/finite_geometric_verification_v1.3.py) |
| The Vacancy Axiom | v1.0 | [`vacancy_axiom_v1.0_verify.py`](verification/vacancy_axiom_v1.0_verify.py) |
| Fano response geometry (SNR) | v1.1 | [`structural_origin_of_fano_response_geometry_v1.1_verify.py`](verification/structural_origin_of_fano_response_geometry_v1.1_verify.py) |
| Gravity | v1.1 | [`structural_origin_of_gravity_v1.1_verify.py`](verification/structural_origin_of_gravity_v1.1_verify.py) |

```bash
python verification/finite_geometric_verification_v1.3.py
python verification/vacancy_axiom_v1.0_verify.py
python verification/structural_origin_of_fano_response_geometry_v1.1_verify.py
python verification/structural_origin_of_gravity_v1.1_verify.py
```

For the [SNR v1.1 results](#fano-response-geometry-snr-v11), Appendix E of the [Fano paper](https://doi.org/10.5281/zenodo.25659462) also includes a compact Python program. Both the compact program and the SNR verification script use Python 3.10 or later and the standard library. Add `--sensitivity` to the SNR verification command to run the optional sensitivity scan.

See the [verification instructions](docs/17-reproduction.md#verification) for dependencies and expected output.

## Theory vs Observation Summary

[SNR v1.1](#fano-response-geometry-snr-v11) · [Gravity v1.1](#gravity-v11) · [Cosmology](#cosmology)

In the two v1.1 tables, $z$ is the model value minus the reference value, divided by the quoted standard uncertainty. Parentheses give the uncertainty in the last digits. The papers calculate residuals before rounding the displayed values. These retrospective comparisons share inputs and do not provide independent tests of the model.

### Cosmology

The table reports $Q = \Omega_m / \sqrt{3\Omega_\Lambda\Omega_b}$. The opening calculation uses $Q^2$ and rounded example values.

<details>
<summary>Explore the three components of the cosmic energy budget</summary>

```mermaid
pie
    title Cosmic energy budget (rounded values)
    "Dark energy (68.3%)" : 68.3
    "Dark matter (26.8%)" : 26.8
    "Ordinary matter (4.9%)" : 4.9
```

</details>

| Case | $\Omega_\Lambda$ | $\Omega_{dm}$ | $\Omega_b$ | $\Omega_m$ | $Q$ |
|---|---:|---:|---:|---:|---:|
| $R(q)$ universe | 0.684211 | 0.267206 | 0.048583 | 0.315789 | 1.000000 |
| $S(q^2)$ universe | 0.563636 | 0.323754 | 0.112610 | 0.436364 | 1.000000 |
| Planck 2018 Plik best fit | 0.684200 | 0.266411 | 0.049389 | 0.315800 | 0.991848 |
| DESI+CMB+Pantheon+ | 0.688600 | 0.262734 | 0.048666 | 0.311400 | 0.982114 |
| DESI+CMB+DESY5 | 0.680900 | 0.269305 | 0.049795 | 0.319100 | 1.000530 |

### Electromagnetic Coupling and Mass Hierarchy

| Quantity | Theory | Observation | σ |
|---|---:|---:|---:|
| $\alpha^{-1}$ | 137.035999177055 | 137.035999177000 | +0.002638 |
| $m_p/m_e$ | 1836.152673425975 | 1836.152673426000 | -0.000791 |
| $m_n/m_e$ | 1838.683662002614 | 1838.683662000000 | +0.003533 |
| $m_\mu/m_e$ | 206.768282701257 | 206.768282700000 | +0.000273 |
| $m_\tau / m_\mu$ | 16.817031722054 | 16.817000000000 | +0.028838 |
| $m_\tau / m_e$ | 3477.228769301753 | 3477.230000000000 | -0.005351 |
| $m_e c^2$ [MeV] | 0.510998950690048 | 0.510998950690 | +0.000301 |

### Fano Response Geometry (SNR v1.1)

The [Fano paper](https://doi.org/10.5281/zenodo.25659462) retains the v1.0 nucleon calculation and extends the comparison to the inverse fine-structure constant and the muon and tau mass ratios. The table below uses the Fano model. The preceding table uses the separate electromagnetic model.

| Quantity | Model value | CODATA 2022 | $z$ |
|---|---:|---:|---:|
| $\alpha^{-1}$ | 137.035999177034716 | 137.035999177(21) | +0.001653 |
| $m_p/m_e$ | 1836.152673426633111 | 1836.152673426(32) | +0.019785 |
| $m_n/m_e$ | 1838.683661967779108 | 1838.68366200(52) | -0.043542 |
| $m_\mu/m_e$ | 206.768282784724758 | 206.7682827(46) | +0.018418 |
| $m_\tau/m_e$ | 3477.229419365928259 | 3477.23(23) | -0.002524 |

### Gravity

#### Repository baseline

The numbered launcher runs `paper3_gravity`. Its baseline results are shown here for comparison with the [v1.1 extension](#gravity-v11).

| Quantity | Theory | Observation | σ |
|---|---:|---:|---:|
| $G$ | 6.674338186956e-11 | 6.674300000000e-11 | +0.254580 |
| $M_Pl$ [kg] | 2.176428116519e-8 | 2.176434000000e-8 | -0.245145 |
| $M_p$ [kg] | 1.672621925955e-27 | 1.672621925950e-27 | +0.009054 |
| $M_e$ [kg] | 9.109383713904e-31 | 9.109383713900e-31 | +0.001533 |

#### Gravity v1.1

The [extended gravity paper](https://doi.org/10.5281/zenodo.25687447) tests a shared correction linking the proton and gravitational indices. The two Rydberg rows compare the same model value with two references. All other reference values in this table are from CODATA 2022.

| Quantity and unit | Model value | Reference value | $z$ |
|---|---:|---:|---:|
| $G$ [10⁻¹¹ m³ kg⁻¹ s⁻²] | 6.674338186958 | 6.67430(15) | +0.255 |
| $m_e$ [10⁻³¹ kg] | 9.109383713922 | 9.1093837139(28) | +0.008 |
| $m_p$ [10⁻²⁷ kg] | 1.672621925959 | 1.67262192595(52) | +0.017 |
| $R_\infty$ [m⁻¹], CODATA 2022 | 10973731.56815415 | 10973731.568157(12) | -0.238 |
| $R_\infty$ [m⁻¹], hydrogen spectroscopy | 10973731.56815415 | 10973731.568152(14) | +0.153 |

See the [comparison of gravity models](docs/publications.md#gravity) for details.

### Quark Masses

| Quark | Theory | Observation | σ |
|---|---:|---:|---:|
| $m_u$ | 2.145131 MeV | 2.160000 MeV | -0.212414 |
| $m_d$ | 4.647784 MeV | 4.700000 MeV | -0.745945 |
| $m_c$ | 1273.622696 MeV | 1273.000000 MeV | +0.135369 |
| $m_s$ | 93.555391 MeV | 93.500000 MeV | +0.069239 |
| $m_t$ | 173.012622 GeV | 172.560000 GeV | +1.460070 |
| $m_b$ | 4.184843 GeV | 4.183000 GeV | +0.263329 |

### Neutrino Masses

| Quantity | Prediction |
|---|---:|
| $m_{\nu1}$ [eV] | 0.022460 |
| $m_{\nu2}$ [eV] | 0.024055 |
| $m_{\nu3}$ [eV] | 0.055287 |
| $\sum m_\nu$ [eV] | 0.101802 |

| Quantity | Theory | Observation | σ |
|---|---:|---:|---:|
| $\Delta m_{21}^2$ [eV²] | 7.418258e-5 | 7.500000e-5 | -0.430222 |
| $\Delta m_{32}^2$ [eV²] | 2.477963e-3 | 2.451000e-3 | +1.037042 |


### Higgs, Electroweak, and Strong-Coupling Scales

| Quantity | Structural value | Reference value | Relative difference | σ |
|---|---:|---:|---:|---:|
| $m_H$ [GeV] | 125.111576 | 125.200000 | -0.070626 % | -0.803857 |
| $v$ [GeV] | 246.221008 | 246.219700 | +0.000531 % | — |
| $y_e$ | 2.9350121385e-6 | 2.935028e-6 | -0.000540 % | — |
| $\sin^2\theta_W$ | 0.223215151 | 0.223202700 | +0.005578 % | — |
| $m_W$ [GeV] | 80.368483 | 80.369200 | -0.000892 % | — |
| $m_Z$ [GeV] | 91.187519 | 91.187600 | -0.000089 % | — |
| $\alpha_s(m_Z)$ | 0.118646014 | 0.118000000 | +0.547469 % | +0.717793 |

### Cosmological and Local Kinematic Scales

| Quantity | Structural value | Reference value | Relative difference | σ |
|---|---:|---:|---:|---:|
| $H_{\mathrm{st}}$ [km s⁻¹ Mpc⁻¹] | 67.327754811 | 67.32[^1] | +0.011519 % | — |
| $H_{\mathrm{ladder,st}}$ [km s⁻¹ Mpc⁻¹] | 72.938401045 | $73.04\pm1.04$[^2] | -0.139100 % | -0.097691 |
| $a_{\mathrm{st}}$ [m s⁻²] | $1.199884047\times10^{-10}$ | $1.20\times10^{-10}$[^3] | -0.009663 % | — |
| $v_{\mathrm{LS,st}}$ [km s⁻¹] | 630.450072078 | $631\pm20$[^4] | -0.087152 % | -0.027496 |

[^1]: Planck 2018 base-ΛCDM Plik best-fit value.
[^2]: SH0ES Cepheid–SN Ia distance-ladder measurement.
[^3]: Radial-acceleration-relation characteristic scale. The source separately quotes random and systematic uncertainties.
[^4]: Local Sheet velocity relative to the CMB frame.

## Documentation

- [All sections](docs/README.md) · [Research assumptions](CONCEPT.md) · [Interpretation and limitations](docs/18-interpretation.md)
- [Worked example](docs/01-example.md) · [Numerical comparisons](docs/12-comparisons.md) · [Visualization tools](tools/README.md)
- [Publication updates](docs/publications.md) · [Original bibliography](docs/16-papers.md)

## Repository layout

`core/` contains the formulas, `code/` the paper scripts, and `observed_data/` the reference values. The `verification/` directory contains standalone checks. See the [repository guide](docs/15-repository.md) for details.

## License

MIT License
