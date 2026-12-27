## Repository Structure

```text
zero-parameter-structure/
├── docs/
├── image/
├── core/
├── code/
├── observed_data/
├── tools/
├── example.py
├── example.ipynb
├── verification/
│   ├── finite_geometric_verification.py
│   ├── structural_origin_of_fano_response_geometry_v1.0_verify.py
│   └── structural_origin_of_gravity_v1.1_verify.py
├── run_papers.py
├── CONCEPT.md
└── README.md
```

### `core/`

Structural formula implementations.

### `code/`

Paper-level executable scripts.

### `observed_data/`

Observed reference values used for numerical comparison.

### `tools/`

Visualization and utility tools built on the structural calculations in `core/`.

See [tools/README.md](tools/README.md) for details.

### `example.py`

A dependency-free end-to-end example that computes cosmological density relations, electron-sector quantities, the gravity relation, quark masses, neutrino mass relations, and the main Higgs, electroweak, and strong-coupling structural values from the same fixed structural constants.

### `example.ipynb`

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/yasuotanakaresearch/zero-parameter-structure/blob/main/example.ipynb)

An interactive Jupyter Notebook version of the end-to-end example. It presents each physical sector in separate Markdown and Python cells so that the structural equations, intermediate quantities, and final numerical values can be examined step by step.

The notebook can be opened and executed directly in Google Colab without installing Python or Jupyter locally. This provides a browser-based execution path for environments where a local development setup is unavailable.

### `verification/`

The [three standalone scripts](17-reproduction.md#verification) check finite geometry, Fano response geometry and gravity. Run them from the repository root with Python assertions enabled.

### `run_papers.py`

An interactive launcher for the paper-level scripts. It allows one or more papers to be selected without manually entering each module command.

```bash
python run_papers.py
```

It also supports direct command-line selection:

```bash
python run_papers.py 1
python run_papers.py 1 3 7
python run_papers.py 1-4
python run_papers.py --all
```

---

