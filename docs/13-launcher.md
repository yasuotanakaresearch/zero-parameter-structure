
Full results can be reproduced through the interactive paper launcher:

```bash
python run_papers.py
```

The launcher supports a single paper, multiple papers, ranges, or all papers:

```text
1
1 3 7
1-4
a
```

Paper selections can also be passed directly from the command line:

```bash
python run_papers.py 2
python run_papers.py 1 3 7
python run_papers.py 1-4
python run_papers.py --all
```

Individual paper modules remain directly executable:

```bash
python -m code.paper1_cosmology
python -m code.paper2_electron
python -m code.paper3_gravity
python -m code.paper4_quark_mass
python -m code.paper5_neutrino
python -m code.paper6_higgs_electroweak
python -m code.paper7_cosmological_kinematics
```

---

