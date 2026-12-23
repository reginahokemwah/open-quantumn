# Model and derivations

## 1. Why phase noise?

Two neighboring spins can share an excitation coherently. An environment that distinguishes the two possible positions damps the off-diagonal elements of their density matrix. To separate this mechanism from particle loss, this calculation uses independent, memoryless phase noise. There is no pumping, relaxation, disorder or external drive.

We prepare the alternating product state $|1010\ldots\rangle$ on an even, open-ended chain of $N$ spin-1/2 sites. The occupation of site $j$ is $n_j=(I-Z_j)/2$. The leftmost site is site 1. In units with $\hbar=1$,

$$
H = \frac{J}{2}\sum_{j=1}^{N-1} (X_j X_{j+1}+Y_j Y_{j+1}),
\qquad L_j=\sqrt{\gamma/2}\,Z_j .
$$

Here $J>0$ is the exchange matrix element and $\gamma\geq0$ is the single-site coherence decay rate. We report dimensionless time $\tau=Jt$ and rate $g=\gamma/J$. Substituting the jump operators into the Lindblad equation gives

$$
\frac{d\rho}{d\tau}=-i[H/J,\rho]+\frac{g}{2}\sum_{j=1}^N (Z_j\rho Z_j-\rho).
$$

Each term in $H$ swaps 10 and 01 while leaving 00 and 11 uncoupled. All $L_j$ are diagonal. As a result, excitation number stays at $N/2$ throughout. For the four sizes the Hilbert-space sector dimensions are 2, 6, 20 and 70. At eight spins this reduces the number of density-matrix entries from 65,536 to 4,900.

## 2. Two numerical routes

If two basis strings $s,u$ differ on $d(s,u)$ sites, then each differing site contributes $-g\rho_{su}$ to the dephasing derivative. The diagonal elements are unchanged by that derivative alone. Let $D_{su}=d(s,u)$ and $K=H/J$. In row-major order the full generator acting on the vectorized density matrix is

$$
\mathcal L=-i(K\otimes I-I\otimes K^{\mathsf T})-g\,\operatorname{diag}(\operatorname{vec}D).
$$

**Main sweep.** SciPy's sparse matrix-exponential action evaluates $\exp(\tau\mathcal L)\operatorname{vec}(\rho_0)$ at the requested times. The method approximates the action to numerical precision without materializing a dense exponential. The sampling interval controls the times at which we inspect the state.

**Convergence study.** We independently diagonalize the finite Hamiltonian $K=V\Lambda V^\dagger$ with a Hermitian eigensolver. For each step $h$, define $U_h=V\exp(-ih\Lambda)V^\dagger$ and $(B_h)_{su}=\exp[-ghD_{su}/2]$. Symmetric splitting gives

$$
\rho_{k+1}= B_h\odot \left[U_h(B_h\odot\rho_k)U_h^\dagger\right],
$$

where $\odot$ is entrywise multiplication. Diagonalization treats the unitary stage exactly up to floating-point error. The dephasing stage also has a closed form. Their composition has a finite-step error for noncommuting stages. At zero noise it agrees with unitary propagation.

At $N=6,g=0.5$ we check the largest Frobenius error $e_h$ of the state and the largest absolute observable error on a common grid of 41 times from 0 through 4. The empirical order is $\log_2(e_h/e_{h/2})$. The separate peak-grid check at $N=8,g=0.2$ varies the observation interval using the direct generator, keeping solver and sampling questions distinct.

## 3. A mixed-state entanglement measure

Partition the chain into equally sized halves A and B. The logarithmic negativity is

$$
E_\mathcal N=\log_2\left\|\rho^{T_A}\right\|_1
=\log_2\sum_k \left|\lambda_k(\rho^{T_A})\right|.
$$

The partial transpose is Hermitian. Its trace norm is the sum of absolute eigenvalues. A positive value certifies entanglement. Zero permits positive-partial-transpose entanglement in higher dimensions. A product state gives zero, a maximally entangled pair gives one and the maximum for this cut is $N/2$.

**A subtlety in the reduction.** The density matrix lives in one sector, but its partial transpose can leave that sector. For example, $|10\rangle\langle01|$ maps to $|00\rangle\langle11|$. Truncating the transpose to the original sector would discard this term. Instead the code maps each element $|a,b\rangle\langle c,d|$ to $|c,b\rangle\langle a,d|$ in the full product basis. Since $|a|+|b|=|c|+|d|=N/2$ in occupation counts, $|c|-|b|=|a|-|d|$. Sorting by this difference makes the transpose block diagonal. A test compares the summed block norms with a full-space singular value decomposition.

We also report purity $P=\mathrm{Tr}(\rho^2)$, occupations $\langle n_j\rangle$ and imbalance

$$
I=\frac{2}{N}\sum_{j=1}^N(-1)^{j+1}\langle n_j\rangle .
$$

The alternating state has $I=1$. Under this unital dephasing model $dP/d\tau=-2g\sum_{su}D_{su}|\rho_{su}|^2\leq0$. Purity can drop even as entanglement grows.

## 4. Two-spin analytic solution

In the ordered basis $(|10\rangle,|01\rangle)$, let $z=\rho_{10,10}-\rho_{01,01}$ and $b=\operatorname{Im}(\rho_{10,01})$. Then $z'=-4b$ and $b'=z-2gb$. The real part of the coherence starts at zero and remains zero. Therefore

$$
z''+2g z'+4z=0,\qquad z(0)=1,\quad z'(0)=0 .
$$

For $g<2$, $b=e^{-g\tau}\sin(\omega\tau)/\omega$ with $\omega=\sqrt{4-g^2}$. At $g=2$ the limit is $\tau e^{-2\tau}$. For $g>2$, replace the sine by a hyperbolic sine and use $\omega=\sqrt{g^2-4}$. The numerical implementation uses a difference of decaying exponentials to avoid overflow.

The partial transpose has eigenvalues equal to the two populations and $\pm|b|$, so $E_\mathcal N=\log_2(1+2|b|)$. Without noise the first exact maximum is 1 at $\tau=\pi/4$. The time of the largest *sample* may occur near a later recurrence because the grid misses the first exact maximum.

## 5. Scope and further experiments

The finite chains start in a single product state. Comparing selected rates over this finite window does not prove monotonicity at every instant. A useful follow-up is to replace independent dephasing with a single collective jump proportional to $\sum_j Z_j$. In the fixed half-filled sector that operator vanishes, providing an analytic control. To study excitation loss, the solver would need to represent additional sectors.

## Method references

1. G. Lindblad (1976). [On the generators of quantum dynamical semigroups](https://doi.org/10.1007/BF01608499). Communications in Mathematical Physics 48, 119–130.
2. G. Vidal and R. F. Werner (2002). [A computable measure of entanglement](https://arxiv.org/abs/quant-ph/0102117). Physical Review A 65, 032314.
3. M. B. Plenio (2005). [The logarithmic negativity: A full entanglement monotone that is not convex](https://arxiv.org/abs/quant-ph/0505071). Physical Review Letters 95, 090503.
4. A. H. Al-Mohy and N. J. Higham (2011). [Computing the Action of the Matrix Exponential, with an Application to Exponential Integrators](https://doi.org/10.1137/100788860). SIAM Journal on Scientific Computing 33, 488–511.
5. G. Strang (1968). [On the Construction and Comparison of Difference Schemes](https://doi.org/10.1137/0705041). SIAM Journal on Numerical Analysis 5, 506–517.
