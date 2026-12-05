#Eigenvalue Solver (RK4–Secant Boundary-Value Method)

A native Python numerical boundary-value solver coupling a 4th-order Runge-Kutta (`RK4`) ODE integrator with a derivative-free Secant root-finding algorithm to compute bound-state energy eigenvalues and normalised wavefunctions for 1D quantum potentials.

## Overview & Mathematical Formulation

The solver transforms the 1D time-independent Schrödinger equation (TISE) into a coupled system of first-order ordinary differential equations:

$$\frac{d\psi}{dx} = \phi, \qquad \frac{d\phi}{dx} = \frac{2m}{\hbar^2}\bigl[V(x) - E\bigr]\psi$$

1. **Shooting Integration (`RK4`):** Starting from the left boundary condition $\psi(-a) = 0$ with an arbitrary non-zero initial slope $\phi(-a) = 1$, the wavefunction $\psi(x; E)$ is integrated across a uniform spatial grid of $N$ points.
2. **Root Bracketing:** An energy sweep evaluates the right-boundary residual $g(E) = \psi(+a; E)$ across a configurable energy domain $[E_{\min}, E_{\max}]$ to isolate sign-change intervals without requiring prior analytical energy formulas.
3. **Root Refinement (Secant Method):** Each bracketed interval is refined iteratively via the Secant method until $\vert{}E_{k+1} - E_k\vert{} < \text{tol}$ and the right-boundary condition $\psi(+a; E) \approx 0$ is satisfied.
4. **Trapezoidal Normalisation:** Eigenstates are normalised via composite trapezoidal integration so that $\int_{-a}^{a} \vert{}\psi(x)\vert{}^2 \, dx = 1$.

---

## Numerical Validation & Discrete Grid Convergence

### 1. Eigenstate Spectrum & Wavefunction Comparison ($n = 1\text{--}4$)
Validated against an electron ($m_e$) confined in a $d = 6.0\text{ nm}$ infinite square well ($N = 2400$ grid points), the solver recovers the lowest four bound states with relative energy errors on the order of $10^{-8}\text{--}10^{-11}$ and matches the exact analytical eigenstates $\psi_n(x) = \sqrt{2/d}\,\cos(n\pi x/d)$ (odd $n$) and $\sqrt{2/d}\,\sin(n\pi x/d)$ (even $n$).

![Eigenstates Comparison](results/eigenstates.png)

### 2. Discrete Grid Convergence ($\mathcal{O}(h^4)$ Scaling)
To verify the numerical order of accuracy of the coupled solver, the ground-state ($n = 1$) relative error $\vert{}E_{\text{num}} - E_1\vert{} / E_1$ was evaluated across six progressively finer spatial grids ($N \in \{30, 50, 80, 120, 200, 400\}$) with a tight root-finding tolerance ($\text{tol} = 10^{-34}\text{ J}$).

![RK4 Grid Convergence](results/convergence.png)

On a log–log scale, the measured relative error tracks the theoretical $\mathcal{O}(h^4)$ reference slope across nearly five orders of magnitude—dropping from $\sim 2.4 \times 10^{-6}$ at $N = 30$ to $\sim 6.8 \times 10^{-11}$ at $N = 400$. This confirms fourth-order global spatial convergence of the RK4 boundary-value integration and justifies selecting $N = 2400$ for production eigenvalue sweeps.

---
