# Transmon Qubit Simulation

Numerical simulation of a superconducting transmon qubit, built up step by step in Jupyter notebooks.

## Contents

| Notebook | Topic |
|---|---|
| [`1_transmon_hamiltonian.ipynb`](notebooks/1_transmon_hamiltonian.ipynb) | Charge-basis Hamiltonian, spectrum, charge dispersion, anharmonicity, physical parameters |
| [`2_microwave_drive.ipynb`](notebooks/2_microwave_drive.ipynb) | Time-dependent driving, Rabi oscillations, amplitude scan, off-resonant drive, leakage |
| [`3_gaussian_pulse.ipynb`](notebooks/3_gaussian_pulse.ipynb) | Gaussian pulse envelope, pi-pulse calibration, fidelity, rotating-frame phase |
| `4_RWA.ipynb` | Rotating wave approximation, drive-phase control of the rotation axis |
| `5_resonator_coupling.ipynb` | Qubit-resonator coupling, dispersive shift |

Shared code lives in [`transmon_func.py`](transmon_func.py):

| Function | Purpose |
|---|---|
| `transmon_hamiltonian` | Builds the charge-basis Hamiltonian matrix |
| `get_energy_levels` | Diagonalizes it and returns the energies and the charge operator in the energy basis |
| `gaussian_envelope` | Gaussian pulse envelope, truncated at 5 sigma |
| `driven_hamiltonian` | Static Hamiltonian plus the pulsed microwave drive |
| `schrodinger_equation` | Right-hand side passed to the ODE solver |


## 1. Static transmon Hamiltonian

The transmon Hamiltonian is

```math
\hat{H}_0
=
4 E_C \left( \hat{n} - n_g \right)^2
-
E_J \cos \hat{\varphi}
```

Writing the cosine in terms of charge-translation operators,

```math
-E_J \cos \hat{\varphi}
=
-\frac{E_J}{2}
\left(
e^{i \hat{\varphi}}
+
e^{-i \hat{\varphi}}
\right)
```

```math
e^{i \hat{\varphi}} \, | N \rangle
=
| N + 1 \rangle
```

```math
e^{-i \hat{\varphi}} \, | N \rangle
=
| N - 1 \rangle
```

After truncating the charge states to $N = -N_{\max}, \ldots, N_{\max}$, the Hamiltonian is a tridiagonal matrix:

```math
H_{nn}
=
4 E_C \left( n - n_g \right)^2
```

```math
H_{n,n+1}
=
H_{n+1,n}
=
-\frac{E_J}{2}
```

The lowest levels are compared against the analytic (Duffing oscillator) approximation from Koch et al. (2007):

```math
E_m
\approx
-E_J
+
\sqrt{8 E_J E_C} \left( m + \frac{1}{2} \right)
-
\frac{E_C}{12} \left( 6 m^2 + 6 m + 3 \right)
```

**Charge dispersion** is the sensitivity of each level to the offset charge:

```math
\epsilon_m
=
\left|
E_m \left( n_g = 0 \right)
-
E_m \left( n_g = 0.5 \right)
\right|
```

**Anharmonicity** is the difference between the 1-2 and 0-1 transitions:

```math
\alpha
=
\left( E_2 - E_1 \right)
-
\left( E_1 - E_0 \right)
=
E_2 - 2 E_1 + E_0
```

**Physical parameters.** The circuit parameters are converted to energies with

```math
E_C
=
\frac{e^2}{2 C}
```

```math
E_J
=
\frac{\hbar I_c}{2 e}
```

Parameters used: $C = 70$ fF, $I_c = 40$ nA, giving $E_C / h = 0.28$ GHz, $E_J / h = 19.9$ GHz, $E_J / E_C = 71.8$.

**Results:**
- 0-1 transition frequency: 6.34 GHz
- Anharmonicity: -0.31 GHz
- Agreement with the Duffing approximation: levels 0 and 1 match it closely already at the minimum cutoff (error of 0.1% at N = 5), while higher levels move away from it. This is expected, since the approximation expands the cosine potential only to fourth order in the phase, which is accurate for the lowest levels when $E_J / E_C$ is large but breaks down higher up the well.

<img width="600" height="453" alt="01_cutoff_convergence" src="https://github.com/user-attachments/assets/37c46a2c-8cf9-4f91-82d1-bbbac220544f" />

<img width="578" height="433" alt="01_charge_dispersion" src="https://github.com/user-attachments/assets/c0a555bd-e629-4e24-8db1-584249ca6bef" />

<img width="579" height="438" alt="01_anharmonicity" src="https://github.com/user-attachments/assets/2069a486-73e6-4f5a-bfa8-aad06aad7d96" />

## 2. Microwave drive and Rabi oscillations

The gate charge is driven at the microwave frequency:

```math
n_g(t)
=
n_g^{(0)}
+
n_g^{(\mathrm{ac})} \cos \left( \omega_d t \right)
```

Expanding the Hamiltonian and dropping terms that only contribute a global phase, the drive Hamiltonian is

```math
H_{\mathrm{drive}}(t)
=
-8 E_C \, n_g^{(\mathrm{ac})} \, \hat{n} \, \cos \left( \omega_d t \right)
```

The charge operator is transformed into the basis of the lowest 6 energy eigenstates:

```math
n_{jk}
=
\langle j | \hat{n} | k \rangle
```

which shows which levels the drive couples strongly (the nearest-neighbour elements dominate).

The state evolves according to the time-dependent Schrodinger equation:

```math
\frac{d}{dt} | \psi(t) \rangle
=
-\frac{i}{\hbar}
H(t)
| \psi(t) \rangle
```

integrated with an adaptive Runge-Kutta solver (DOP853) with the maximum step limited to 1/40 of a drive period.

For a weak resonant drive, the two-level approximation predicts

```math
P_1(t)
=
\sin^2 \left( \frac{\Omega_R \, t}{2} \right)
```

with Rabi frequency

```math
\Omega_R
=
\frac{8 E_C \, n_g^{(\mathrm{ac})}}{\hbar}
\left| \langle 0 | \hat{n} | 1 \rangle \right|
```

Leakage out of the qubit subspace is tracked as

```math
P_{\mathrm{leak}}(t)
=
1
-
P_0(t)
-
P_1(t)
```

**Results:**
- Simulated Rabi oscillations vs the analytic prediction agree to 0.0005%
- Rabi frequency scales with drive amplitude (scanned $n_g^{(\mathrm{ac})} = 0.0005, 0.002, 0.01$)
- Maximum leakage out of the {0, 1} subspace: 0.0003 (at $n_g^{(\mathrm{ac})} = 0.001$)
- Drive detuned to 1.2 times the 0-1 frequency: level 1 population stays below 5e-6.

<img width="567" height="453" alt="02_populations" src="https://github.com/user-attachments/assets/72392926-572d-4331-ad87-22a0f63cf02a" />

<img width="567" height="453" alt="02_amplitude_scan" src="https://github.com/user-attachments/assets/caee84b2-585b-4bc4-8699-986758d9497f" />

## 3. Gaussian pulse

A Gaussian envelope, truncated at 5 sigma, multiplies the drive:

```math
A(t)
=
\exp \left( -\frac{(t - t_0)^2}{2 \sigma^2} \right)
```

The width is chosen so the pulse area gives a rotation of pi:

```math
\Omega_R \, \sigma \, \sqrt{2 \pi}
=
\pi
```

```math
\sigma
=
\frac{\sqrt{\pi}}{\sqrt{2} \, \Omega_R}
```

The fidelity is measured against the target state $|1\rangle$:

```math
F
=
\left|
\langle 1 | \psi_{\mathrm{final}} \rangle
\right|^2
```

and the relative phase between the two qubit levels is evaluated in the frame rotating at the drive frequency:

```math
\phi
=
\arg \left(
\frac{c_1(T)}{c_0(T)}
\, e^{i \omega_d T}
\right)
```

**Results:**
- Final fidelity: 0.9999
- Final populations $P_0$ and $P_1$: 0.0001 and 0.9999
- Final leakage: 4e-7
- Rotating-frame phase: 0.009

<img width="624" height="483" alt="hero" src="https://github.com/user-attachments/assets/aaa755d2-6b02-4d49-9086-519510d4fd19" />

## 4. Rotating wave approximation

If we define the drive with a phase:

```math
n_g(t)=n_g^{(ac)}\cos(\omega_dt+\phi)
```

And define a unitary operator oscillating with the natural frequency of the system,

```math
U(t)=e^{i\omega_dt\sigma_z/2},
```

If the drive is relatively weak compared to the qubit frequency, the terms oscillating at $2\omega_d$ average approximately to zero over the timescale of the qubit dynamics, and we can neglect them. It then follows:

```math
H_{\mathrm{RWA}}=
-\frac{\hbar\Delta}{2}\sigma_z
-\frac{\hbar\Omega_R}{2}
\left(
\cos\phi\,\sigma_x-\sin\phi\,\sigma_y
\right),
```

Where $ \Delta = \omega_{01} − \omega_d $. This constitutes a resonant two-level RWA model.
(The full derivation is left inside the notebook for conciseness of the README)

Then, by changing the phase of the drive $\phi$, we are able to change the rotation axis of the qubit, defined as follows:

```math
\hat{n}(\phi)
=
\left(
-\cos \phi,
\;
\sin \phi,
\;
0
\right)
```

<img width="1027" height="316" alt="04_bloch_spheres" src="https://github.com/user-attachments/assets/b26efbbc-3d10-4f0f-999b-ad2d6265e630" />

<img width="989" height="402" alt="04_populations" src="https://github.com/user-attachments/assets/94ca67d5-71da-4a03-aaef-d61999f209d1" />

**Results:**
- Identical populations dynamics not depending on the drive phase, as expected
- $\phi$ = 0, $−\pi/2$ and $\pi/4$ give axes $−x$, $−y$ and $(−x + y)$

## 5. Resonator coupling

The system is modeled as a lumped circuit of a transmon qubit capacitively coupled to an LC resonator:

<img width="837" height="587" alt="05_lumped_circuit" src="https://github.com/user-attachments/assets/071e0a6e-2011-4d61-9321-6b870b5ddea7" />

The combined Hilbert space is then defined as a tensor product of the two system's Hilbert spaces:

```math
\mathcal H=\mathcal H_q\otimes\mathcal H_r
```

Following from that is (fuller derivation in the notebook):

```math
H = [ H_q\otimes I_r ] + [ I_q\otimes\hbar\omega_r a^\dagger a ] + [ \hbar g_0\hat n\otimes(a+a^\dagger) ]
```

The eigenstates of this Hamiltonian are linear combinations (superpositions) of the pure (bare) states $|m,n\rangle$, (m being the transmon energy level and n the resonator photon number).

This leads to the fact that the effective resonator frequency depends on the qubit state:
```math
\begin{aligned}
|0\rangle &: \quad \omega_r^{(0)}=\tilde{\omega}_r-\chi,\\
|1\rangle &: \quad \omega_r^{(1)}=\tilde{\omega}_r+\chi,
\end{aligned}
```

where

```math
\tilde{\omega}_r
=
\omega_r
-
\frac{g_{12}^2}{2 \left( \Delta_{qr} + \alpha \right)}.
```

Their separation is
```math
\omega_r^{(1)}-\omega_r^{(0)}=2\chi.
```

This is the dispersive shift. We model the total system to calculate the dispersive shift numerically and compare it with the analytical result, acquired via second-order perturbation theory:

```math
\chi
=
\frac{1}{2}
\left(
\frac{2 g_{01}^2}{\Delta_{qr}}
-
\frac{g_{12}^2}{\Delta_{qr} + \alpha}
\right)
```

**Results:**
- Numerical χ is −1.315 MHz and theory is −1.342 MHz, a 2.0% difference at g/2π = 50 MHz and Δ/2π ≈ −658 MHz.
- The shift is calculated through the actual matrix elements for $g$. Using the harmonic ratio $g_{12}$ = $\sqrt{2}g_{01}$ gives 8.3%.
- In the weak coupling limit, the disagreement floors at 0.4%. After applying the RWA to eliminate the counter-rotating terms, it falls from ~1.64% at 50 MHz to 0.008% at 1 MHz.
- Agreement to 3e-8% with the result using `scqubits`

<img width="687" height="537" alt="05_dispersive_shift" src="https://github.com/user-attachments/assets/baf3065d-2c3f-45f2-906f-dc0523815637" />

## Validation

- Spectrum agrees with the Duffing approximation for the lowest levels at large $E_J / E_C$
- Charge dispersion decays exponentially with $\sqrt{E_J / E_C}$, as predicted by Koch et al.
- Rabi frequency matches the analytic formula
- Gaussian pi pulse reaches F close to 1, with the remaining error (about 1e-4) coming from residual ground-state population rather than leakage
- 0-1 frequency cross-check against `scqubits`: agrees to 0.005%
- Dispersive shift agrees with theory to 2% (1.6% using RWA), the error attributed to higher order terms (agreement to 0.008% in the weak coupling limit with RWA)
- Dispersive shift cross-check against `scqubits`: agrees to 3e-8%

## Planned work

- [x] Coupling to a readout resonator and the dispersive shift
- [ ] Dephasing and relaxation with a Lindblad master equation (T1, T2, Ramsey, echo)
- [ ] DRAG pulse to reduce leakage to the second excited state


## References

1. J. Koch et al., "Charge-insensitive qubit design derived from the Cooper pair box," *Phys. Rev. A* **76**, 042319 (2007).
2. P. Krantz et al., "A quantum engineer's guide to superconducting qubits," *Appl. Phys. Rev.* **6**, 021318 (2019).
3. Ripoll, J. J. G., "Quantum Information and Quantum Optics with Superconducting Circuits," Cambridge University Press, (2022).
