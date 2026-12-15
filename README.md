# Deutsch–Jozsa Algorithm Simulations

Companion code for the thesis on the Deutsch–Jozsa algorithm by Aimal Khan, COMSATS University Islamabad. It contains two independent simulations of the algorithm:

| Script | What it simulates |
|---|---|
| `src/dj_qiskit.py` | Gate-model circuit (Hadamards, oracle, measurement) run on the Qiskit Aer simulator, for any oracle `f(x) = b·x ⊕ c` or constant `f(x) = c`. |
| `src/dj_optical.py` | Optical realisation of the Deutsch algorithm: orbital-angular-momentum (Laguerre–Gaussian) and polarisation qubits, half-wave plate, Sagnac-ring oracle (mirrors + Dove prism), rotating polariser and CCD. Each optical element is simulated explicitly with Jones matrices on a 2D field grid. |

## Repository layout

```
deutsch-jozsa-simulations/
├── src/
│   ├── dj_qiskit.py          # Qiskit circuit simulation
│   └── dj_optical.py         # optical (OAM + polarisation) simulation
├── expected/                 # reference results produced with the pinned versions
│   ├── qiskit_output.txt
│   ├── optical_output.txt
│   ├── malus_curves.csv
│   ├── LG_beam.png
│   └── Malus_all_oracles.png
├── check_reproduction.py     # runs everything and compares against expected/
├── requirements.txt          # exact library versions
├── CITATION.cff
├── LICENSE
└── README.md
```

Running the scripts writes new results to `output/` (git-ignored), so the reference copies in `expected/` are never overwritten.

## Setup

Tested with **Python 3.13**. Use a fresh virtual environment so nothing already installed on your machine interferes:

```bash
git clone https://github.com/aimalkm9/deutsch-jozsa-simulations.git
cd deutsch-jozsa-simulations

python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate

pip install -r requirements.txt
```

`requirements.txt` pins exact versions (`qiskit==2.6.3`, `qiskit-aer==0.18.4`, `numpy==2.5.5`, `scipy==1.18.1`, `matplotlib==3.11.2`). Installing newer versions will probably still work, but only the pinned versions are guaranteed to reproduce the reference results.

## Running

Always run from the repository root.

```bash
python src/dj_qiskit.py                # prints measurement counts and the verdict
python src/dj_optical.py               # saves results to output/ and opens plot windows
python src/dj_optical.py --no-show     # same, without plot windows (servers, CI)
```

### Verify that you get the same results

```bash
python check_reproduction.py
```

Expected:

```
[PASS] Qiskit circuit output
[PASS] Optical simulation summary
[PASS] Optical simulation data (malus_curves.csv)
```

## Expected results

**Qiskit circuit** (`n = 2`, 1024 shots, fixed seed). Constant oracles always return the all-zeros string; balanced oracles never do:

```
({'00': 1024}, 'constant')    # f(x) = 0
({'00': 1024}, 'constant')    # f(x) = 1
({'11': 1024}, 'balanced')    # f(x) = x1 ⊕ x2
({'01': 1024}, 'balanced')    # f(x) = x1
```

**Optical simulation.** The analyser angle at which the simulated CCD signal peaks identifies the oracle type: 45° (diagonal) means constant, 135° (anti-diagonal) means balanced.

| Oracle | Dove prism in H arm | Dove prism in V arm | Peak (mod 180°) | Verdict |
|---|---|---|---|---|
| f1(x) = 0 | yes | yes | 45° | constant |
| f2(x) = 1 | no | no | 45° | constant |
| f3(x) = x | yes | no | 135° | balanced |
| f4(x) = x ⊕ 1 | no | yes | 135° | balanced |

The corresponding figures are `expected/LG_beam.png` and `expected/Malus_all_oracles.png`.

## Reproducibility notes

- The Qiskit script fixes both the simulator seed and the transpiler seed (`SEED = 12345`). For these oracles the outcome is deterministic anyway, so counts are identical on every machine.
- The optical simulation has no randomness. Its plotted curves are saved as `malus_curves.csv` (6 decimals) so runs can be compared number by number.
- PNG files can differ slightly between operating systems because of font rendering. Compare the CSV, not the image bytes.
- Output paths are relative to the repository, so the scripts work from any location on any operating system.

## Citation

If you use this code, please cite it using the metadata in `CITATION.cff` (GitHub shows a "Cite this repository" button).

## License

MIT, see `LICENSE`.
