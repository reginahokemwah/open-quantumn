# Numerical Simulation of Entanglement Dynamics in Open Quantum Systems

How does phase noise change the entanglement that neighboring spins can build up? This project follows an alternating spin pattern through a finite XX chain. It compares an isolated chain with six strengths of independent local dephasing and measures entanglement between the two halves.

**Project status.** This is a new, AI-assisted computational demonstration with simulated data. It carries no claim of publication, thesis submission or university affiliation. Its conclusions concern the specific model and parameter grid below.

![Logarithmic negativity in the eight-spin chain for three dephasing rates](results/trajectories.png)

For eight spins, increasing γ/J from 0 to 0.2 lowered the sampled peak from **3.711 to 1.600**, a 56.9% reduction. The peak shifted from Jt = 2.85 to 2.35. At γ/J = 4, all four chain lengths had peaks between 0.27 and 0.29. These finite-size comparisons give no thermodynamic scaling law.

## Explore the results

- Open [Entanglement_Explorer.html](Entanglement_Explorer.html) locally in a browser. It works offline. Pick the number of spins, the noise strength and the observable. Click the chart or use the time slider. Use **Go to peak** to inspect the occupations there. **Export selected CSV** saves a trajectory.
- Read [the three-page report](Entanglement_Dynamics.pdf) for the results and numerical checks.
- Use [the notebook](notebooks/entanglement.ipynb) to change a parameter and rerun a calculation.
- Read [the model and derivations](docs/methods.md) for the dephasing convention, symmetry reduction, mixed-state measure and analytical benchmark.

## Reproduce from source

Use Python 3.12. Open a terminal in this directory. On macOS or Linux, run

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-tested.txt
python -m unittest discover -s tests -v
python run.py --output reproduced
```

On Windows PowerShell, the corresponding commands are

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-tested.txt
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
.\.venv\Scripts\python.exe run.py --output reproduced
```

The output directory will contain fresh data, plots, an offline explorer and a PDF. The default `python run.py` regenerates the files in the project directory. `python run.py --from-csv` refreshes only the visual outputs using the supplied CSVs. The report and explorer assume the fixed grid below. For other parameters use the notebook or the example below. The direct dependency versions from the reference run are in `requirements-tested.txt`. For compatible alternatives see `requirements.txt`. Minor floating-point differences across BLAS implementations are expected.

To run the notebook interactively, install JupyterLab in the same environment with `python -m pip install jupyterlab` and launch `python -m jupyterlab` from this folder.

## Try a different dephasing rate

```python
import numpy as np
from src.model import make_chain, evolve, observables

chain = make_chain(6)
times = np.linspace(0.0, 6.0, 121)
rho = evolve(chain, rate=0.35, times=times)
obs = observables(chain, rho)
k = obs["log_negativity"].argmax()
print(f'Peak {obs["log_negativity"][k]:.4f} at Jt = {times[k]:.2f}')
```

## Reference experiment

| Quantity | Setting |
|---|---|
| Chain | Open ends, N = 2, 4, 6, 8 sites |
| Initial product state | 10 repeated N/2 times, leftmost bit first |
| Dephasing γ/J | 0, 0.05, 0.2, 0.5, 1, 2, 4 |
| Time Jt | 0 through 8 inclusive, spacing 0.05, ℏ = 1 |
| Partition | Equally sized left and right halves |
| Entanglement | Logarithmic negativity, base 2 |
| Dynamics | Sparse action of the Lindblad exponential in the half-filled sector |
| Independent comparison | Exact diagonalization of the Hamiltonian plus Strang splitting |

Each of the 28 trajectories contains 161 density matrices. The program saves the observables and diagnostics for all 4,508 samples. No experimental measurements or private datasets are used.

## What was verified

- The analytic two-spin result matches all seven rates to within 2 × 10⁻¹³ on the reference machine. The four-spin test independently constructs the entire generator from Pauli matrices.
- The partial transpose implementation agrees with a direct full-Hilbert-space calculation on random mixed states. It also gives zero for a separable mixture and one for a Bell state.
- For N = 6 and γ/J = 0.5, halving the split step reduces the maximum density-matrix error by approximately four. The smallest step gives a maximum logarithmic-negativity error of 2.51 × 10⁻⁶ over 41 comparison times.
- The sweep checks trace, Hermiticity, positivity, excitation number, purity and entanglement bounds to tolerance 10⁻¹⁰. The raw states undergo no clipping or renormalization.

![Step refinement against the sparse reference solution](results/convergence.png)

## File guide

| File | Contents |
|---|---|
| [src/model.py](src/model.py) | Spin basis, generator, propagators, partial transpose and observables |
| [src/experiment.py](src/experiment.py) | Parameter sweep and numerical checks |
| [tests/test_model.py](tests/test_model.py) | Nine tests with independent small-system constructions |
| [results/trajectories.csv](results/trajectories.csv) | All samples, diagnostics and per-site occupations |
| [results/summary.csv](results/summary.csv) | Sampled peaks, time averages, final values and numerical errors |
| [results/two_spin.csv](results/two_spin.csv) | Maximum analytical discrepancy by dephasing rate |
| [results/convergence.csv](results/convergence.csv) | Solver error versus time step |
| [results/peak_grid.csv](results/peak_grid.csv) | Effect of observation spacing on one peak |
| [results/settings.json](results/settings.json) | Grid, conventions, software versions and tolerances |
| [src/figures.py](src/figures.py), [src/report.py](src/report.py), [src/explorer.py](src/explorer.py) | Plot, report and interactive page builders |

The summary mean is the time integral estimated by the trapezoidal rule divided by the duration. Site fields beyond N are empty. Values close to zero retain floating-point roundoff. Consult [the derivations and references](docs/methods.md) before interpreting a change in the model.
