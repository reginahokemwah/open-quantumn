"""Run the parameter sweep, refuse failed checks, and write tidy results."""
import csv
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from threadpoolctl import threadpool_limits

from .model import CentralCut, make_chain, evolve, observables, split_evolve, two_spin_exact

SIZES = (2, 4, 6, 8)
RATES = (0., .05, .2, .5, 1., 2., 4.)
TAU = np.linspace(0, 8, 161)
TOL = 1.e-10


def save_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def require(condition, description):
    if not condition:
        raise ArithmeticError("Validation failed: " + description)


def convergence():
    """Compare at all 41 common times. Avoid conflating sampling with step size."""
    chain = make_chain(6)
    cut = CentralCut(chain)
    grid = np.linspace(0., 4., 41)
    rate = 0.5
    reference = evolve(chain, rate, grid)
    exact_en = cut.log_negativity(reference)
    rows = []
    old = None
    for factor in (1, 2, 4, 8, 16):
        fine_grid = np.linspace(0., 4., 40 * factor + 1)
        split = split_evolve(chain, rate, fine_grid)[::factor]
        error = float(np.max(np.linalg.norm(split - reference, axis=(1, 2))))
        en_error = float(np.max(np.abs(cut.log_negativity(split) - exact_en)))
        order = None if old is None else float(np.log2(old / error))
        rows.append(dict(n=6, rate=rate, dt=0.1/factor, max_state_error=error,
                         max_log_negativity_error=en_error, order=order))
        old = error
    require(all(1.95 < r["order"] < 2.05 for r in rows[1:]), "second-order splitting")
    return rows


def peak_grid_check():
    """Refine the observation grid for the eight-site example, using direct evolution."""
    c = make_chain(8)
    grid = np.linspace(0., 8., 641)
    values = CentralCut(c).log_negativity(evolve(c, 0.2, grid))
    rows = []
    for step in (8, 4, 2, 1):
        k = int(np.argmax(values[::step])) * step
        rows.append(dict(n=8, rate=0.2, sample_dt=step * .0125,
                         peak_log_negativity=float(values[k]), peak_tau=float(grid[k])))
    return rows


def metrics(n, g, v):
    y = v["log_negativity"]
    k = int(np.argmax(y))
    avg = np.mean((y[:-1] + y[1:]) / 2)
    row = dict(n=n, rate=g, peak_log_negativity=float(y[k]), peak_tau=float(TAU[k]),
               mean_log_negativity=float(avg), final_log_negativity=float(y[-1]),
               final_purity=float(v["purity"][-1]), minimum_eigenvalue=float(v["minimum_eigenvalue"].min()),
               max_purity_increase=float(np.maximum(0, np.diff(v["purity"])).max()),
               min_log_negativity=float(y.min()))
    for key in ("trace_error", "hermiticity_error", "number_error"):
        row["max_" + key] = float(v[key].max())
    for key, result in row.items():
        require(np.isfinite(result), f"{key}, N={n}, rate={g}")
    for key in ("max_trace_error", "max_hermiticity_error", "max_number_error", "max_purity_increase"):
        require(row[key] < TOL, key)
    require(row["minimum_eigenvalue"] > -TOL, "positivity")
    require(-TOL < y.min() and y.max() <= n/2 + TOL, "entanglement bounds")
    if g == 0:
        require(np.max(np.abs(v["purity"] - 1)) < TOL, "closed state purity")
    return row


def run(directory):
    """Regenerate the reference experiment from scratch on a single BLAS thread."""
    with threadpool_limits(limits=1, user_api="blas"):
        return _run(Path(directory))


def _run(out):
    out.mkdir(exist_ok=True, parents=True)
    summaries, series, checks = [], [], []
    for n in SIZES:
        chain = make_chain(n)
        cut = CentralCut(chain)
        for g in RATES:
            states = evolve(chain, g, TAU)
            v = observables(chain, states, cut)
            summary = metrics(n, g, v)
            summaries.append(summary)
            for k, t in enumerate(TAU):
                row = dict(n=n, rate=g, tau=round(float(t), 8))
                row.update({s: float(a[k]) for s, a in v.items() if s != "occupation"})
                row.update({f"site_{j+1}": float(v["occupation"][k, j]) if j < n else ""
                            for j in range(max(SIZES))})
                series.append(row)
            if n == 2:
                error = np.abs(v["log_negativity"] - two_spin_exact(g, TAU))
                checks.append(dict(n=n, rate=g, max_abs_error=float(error.max())))
                require(error.max() < TOL, "two-spin benchmark")
            print(f"N={n}   g={g:4.2f}    sampled peak={summary['peak_log_negativity']:.6f}", flush=True)
    refinement = convergence()
    peaks = peak_grid_check()
    base = next(s for s in summaries if s["n"] == 8 and s["rate"] == .2)
    require(abs(peaks[1]["peak_log_negativity"] - base["peak_log_negativity"]) < TOL,
            "grid consistency")
    data = dict(summary=summaries, trajectories=series, two_spin=checks,
                convergence=refinement, peak_grid=peaks)
    for name, rows in data.items():
        save_csv(out / f"{name}.csv", rows)
    manifest = dict(sizes=SIZES, rates=RATES, start=0, stop=8, samples=len(TAU),
                    rate_units="gamma/J", time_units="J t with hbar=1", initial="10 repeated N/2 times",
                    boundaries="open", log_base=2, cut="central", tolerance=TOL,
                    max_analytic_error=max(x["max_abs_error"] for x in checks),
                    python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    (out / "settings.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return data


def read(directory):
    """Read previously generated CSV files without rerunning the simulation."""
    data = {}
    for name in ("summary", "trajectories", "two_spin", "convergence", "peak_grid"):
        with (Path(directory) / f"{name}.csv").open(encoding="utf-8") as f:
            data[name] = [{k: (int(v) if k == "n" else float(v)) if v else None
                           for k, v in row.items()} for row in csv.DictReader(f)]
    return data
