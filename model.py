"""Spin-1/2 XX chains with local phase noise. Units: hbar = J = 1.

States are stored in the half-filled sector in ascending bit-string order.
Bit 1 denotes an occupied site. The most significant bit is the leftmost site.
"""
from dataclasses import dataclass
from itertools import combinations
from math import comb

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply


@dataclass(frozen=True)
class Chain:
    n: int
    labels: np.ndarray
    bits: np.ndarray
    H: np.ndarray
    distance: np.ndarray
    rho0: np.ndarray


def make_chain(n: int) -> Chain:
    """Construct the open-ended chain in the N/2-excitation sector."""
    if n not in (2, 4, 6, 8) or not isinstance(n, (int, np.integer)):
        raise ValueError("Choose N from 2, 4, 6, 8 for this finite-size experiment.")
    labels = np.array(sorted(sum(1 << j for j in occupied)
                             for occupied in combinations(range(n), n // 2)))
    bits = (labels[:, None] >> np.arange(n - 1, -1, -1)) & 1
    index = {label: i for i, label in enumerate(labels)}
    d = comb(n, n // 2)
    h = np.zeros((d, d))
    for col, label in enumerate(labels):
        for j in range(n - 1):
            # Exchange one excitation between neighbors with matrix element J.
            if ((label >> j) & 3) in (1, 2):
                h[index[label ^ (3 << j)], col] = 1.0
    distance = np.count_nonzero(bits[:, None, :] != bits[None, :, :], axis=-1)
    start = index[int("10" * (n // 2), 2)]
    rho0 = np.zeros_like(h, dtype=complex)
    rho0[start, start] = 1
    return Chain(n, labels, bits, h, distance, rho0)


def _check_rate(rate):
    if not np.isfinite(rate) or rate < 0:
        raise ValueError("The dimensionless dephasing rate must be finite and nonnegative.")


def _times(times):
    t = np.asarray(times, dtype=float)
    if (t.ndim != 1 or len(t) < 2 or not np.all(np.isfinite(t)) or t[0] != 0
            or t[1] <= 0 or not np.allclose(t, np.linspace(0, t[-1], len(t)),
                                            atol=1e-13, rtol=1e-12)):
        raise ValueError("Use a uniform, increasing time grid starting at zero.")
    return t


def generator(chain: Chain, rate: float):
    """Row-major vectorization of -i[H,rho] - rate * distance * rho."""
    _check_rate(rate)
    h = sparse.csr_matrix(chain.H)
    eye = sparse.eye(h.shape[0], format="csr")
    comm = sparse.kron(h, eye, format="csr") - sparse.kron(eye, h.T, format="csr")
    return -1j * comm - sparse.diags(float(rate) * chain.distance.ravel(), format="csr")


def evolve(chain: Chain, rate: float, times) -> np.ndarray:
    """Direct action of the full sector generator at uniformly spaced times."""
    t = _times(times)
    L = generator(chain, rate)
    states = expm_multiply(L, chain.rho0.ravel(), start=0, stop=t[-1],
                           num=len(t), traceA=L.diagonal().sum())
    return states.reshape(len(t), *chain.rho0.shape)


def split_evolve(chain: Chain, rate: float, times) -> np.ndarray:
    """Strang splitting with exact spectral unitary and pure-dephasing stages."""
    t = _times(times)
    _check_rate(rate)
    dt = t[1]
    eigenvalues, v = np.linalg.eigh(chain.H)
    u = (v * np.exp(-1j * dt * eigenvalues)) @ v.conj().T
    ud = u.conj().T
    half = np.exp(-0.5 * dt * rate * chain.distance)
    result = np.empty((len(t), *chain.rho0.shape), dtype=complex)
    result[0] = chain.rho0
    for k in range(1, len(t)):
        result[k] = half * (u @ (half * result[k - 1]) @ ud)
    return result


def two_spin_exact(rate: float, times):
    """Exact logarithmic negativity from the damped population difference.

    z'' + 2*rate*z' + 4*z = 0, z(0)=1, z'(0)=0. 2|rho_10,01|=|z'|/2.
    """
    _check_rate(rate)
    t = np.asarray(times, dtype=float)
    if rate < 2.0:
        w = np.sqrt(4.0 - rate**2)
        coherence = t * np.exp(-rate * t) * np.sinc(w * t / np.pi)
    elif rate == 2.0:
        coherence = t * np.exp(-2.0 * t)
    else:
        w = np.sqrt(rate**2 - 4.0)
        # exp(-rate*t) sinh(w*t)/w, avoiding overflow and cancellation.
        coherence = np.exp(-4.0 * t / (rate + w)) * (-np.expm1(-2 * w * t)) / (2 * w)
    return np.log1p(2 * np.abs(coherence)) / np.log(2)


class CentralCut:
    """Index the full-space partial transpose using its conserved charge blocks.

    On transposing A, (a,b ; c,d) maps to (c,b ; a,d). These states need
    not be half filled. Their left-minus-right charges are equal, so splitting
    by charge retains the complete nonzero spectrum in the full Hilbert space.
    """
    def __init__(self, chain: Chain):
        n, half = chain.n, chain.n // 2
        side = 1 << half
        a, b = np.divmod(chain.labels, side)
        row = side * a[None, :] + b[:, None]
        col = side * a[:, None] + b[None, :]
        charge = np.array([(i // side).bit_count() - (i % side).bit_count()
                           for i in range(1 << n)])
        assert np.array_equal(charge[row], charge[col])
        self.blocks = []
        for q in range(-half, half + 1):
            labels = np.flatnonzero(charge == q)
            i, j = np.where(charge[row] == q)
            rr = np.searchsorted(labels, row[i, j])
            cc = np.searchsorted(labels, col[i, j])
            self.blocks.append((len(labels), i, j, rr, cc))

    def log_negativity(self, states):
        """Compute log2 ||rho^(T_A)||_1 for an array of Hermitian density matrices."""
        norms = np.zeros(len(states))
        for size, i, j, rr, cc in self.blocks:
            block = np.zeros((len(states), size, size), dtype=complex)
            block[:, rr, cc] = states[:, i, j]
            norms += np.abs(np.linalg.eigvalsh(block)).sum(axis=1)
        return np.log2(norms)


def observables(chain, states, cut=None):
    """All diagnostics refer to the raw states, without trace or PSD corrections."""
    diagonals = np.diagonal(states, axis1=1, axis2=2)
    occupations = diagonals.real @ chain.bits
    delta = states - states.conj().transpose(0, 2, 1)
    return {
        "log_negativity": (cut or CentralCut(chain)).log_negativity(states),
        "purity": np.einsum("tij,tji->t", states, states).real,
        "imbalance": (2 / chain.n) * (occupations @ ((-1.) ** np.arange(chain.n))),
        "occupation": occupations,
        "trace_error": np.abs(diagonals.sum(axis=1) - 1),
        "hermiticity_error": np.linalg.norm(delta, axis=(1, 2)),
        "minimum_eigenvalue": np.linalg.eigvalsh(states)[:, 0],
        "number_error": np.abs(occupations.sum(axis=1) - chain.n / 2),
    }
