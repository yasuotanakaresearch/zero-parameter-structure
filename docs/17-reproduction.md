## Reproducibility

### Verification

Use Python 3.10 or newer from the repository root. The first two scripts use the standard library. The gravity script also requires `mpmath`. To install it in your active environment, run `python -m pip install mpmath`. Keep assertions enabled and omit `-O`.

```bash
python verification/finite_geometric_verification.py
python verification/structural_origin_of_fano_response_geometry_v1.0_verify.py
python verification/structural_origin_of_gravity_v1.1_verify.py
```

| Study | Expected message |
|---|---|
| Minimal axioms | `all exact verification checks passed` |
| Fano response geometry | `All checks passed.` |
| Gravity | `Gravity checks passed` |

For six additional Fano comparisons, append `--sensitivity` to the second command. These checks test the implemented mathematics and calculations. They do not establish a physical mechanism.

### Run in Google Colab

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/yasuotanakaresearch/zero-parameter-structure/blob/main/example.ipynb)

Google Colab opens and executes `example.ipynb` directly in a web browser. No local Python or Jupyter installation is required.

### Run the notebook locally

With Jupyter Notebook:

```bash
jupyter notebook example.ipynb
```

With JupyterLab:

```bash
jupyter lab example.ipynb
```

### Run the paper scripts interactively

```bash
python run_papers.py
```

Select one paper, multiple papers, a range, or all papers from the displayed menu.

The same selections can be supplied directly:

```bash
python run_papers.py 1
python run_papers.py 1 3 7
python run_papers.py 1-4
python run_papers.py --all
```

### Run the command-line example

```bash
python example.py
```

The notebook and command-line versions compute cosmological density relations, electron-sector quantities, the gravity relation, quark masses, neutrino mass relations, and the main Higgs, electroweak, and strong-coupling structural values from the same fixed structural constants.

The notebook separates the equations, calculations, intermediate quantities, and results into physical-sector cells for step-by-step inspection.

For detailed theory-vs-observation comparisons, see the paper-level scripts listed in the Papers section.

The paper-level outputs report:

- structural constants
- structural coefficients
- theoretical values
- observed reference values
- absolute differences
- relative differences
- sigma-level comparisons where uncertainties are available

---

