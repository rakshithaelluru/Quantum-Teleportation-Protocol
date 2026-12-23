# Project 12: Quantum Teleportation Protocol with Mid-Circuit Feed-Forward

## Project level
Intermediate to advanced (dynamic circuits, noise modelling, fidelity benchmarking).

## Objective
Transfer an unknown single-qubit state from Alice (q0) to Bob (q2) using one shared Bell pair and two classical bits, without moving the physical qubit, and measure how noise reduces the fidelity.

## Requirements
Python 3.10+, Qiskit 2.x, Qiskit Aer, NumPy, Matplotlib, pylatexenc (for circuit drawings).

## Installation
```bash
python -m pip install "qiskit[visualization]>=2.0" qiskit-aer numpy matplotlib pylatexenc
```

## Run locally
```bash
python quantum_teleportation.py
```
The program prints all test results and saves six PNG figures in the current folder. It exits with an error if any ideal check fails.

## Run in Google Colab
Upload `quantum_teleportation.ipynb` and choose Runtime > Run all.

## Protocol
1. Prepare the payload on q0 with U(theta, phi, lambda).
2. Entangle q1 and q2 into |Phi+> with H(1), CX(1,2).
3. Alice applies CX(0,1), H(0) and measures q0 (crz) and q1 (crx).
4. Bob applies X if crx = 1, then Z if crz = 1, using `if_test`.
5. Apply U-dagger to q2 and measure. P(0) is the fidelity.

| crx crz | Bob's qubit before correction | Correction |
|---|---|---|
| 00 | psi | none |
| 01 | Z psi | Z |
| 10 | X psi | X |
| 11 | XZ psi (up to phase) | X then Z |

The table is written as `crx crz` (Qiskit's high bit first).

## Results (seed 42, 2,048 shots per circuit)
- Ideal: F = 1.0000 for |0>, |1>, |+>, |+i> and 20 random states.
- Alice's four outcomes each occur about 25% of the time.
- Without the Z correction: |0> and |1> stay at 1.0000, but |+> and |+i> drop to 0.5020.
- Entanglement swapping: q0 and q3 end in |Phi+> in 100% of shots.

| Noise p | Dynamic F | Deferred F |
|---|---|---|
| 0.01 | 0.9656 | 0.9699 |
| 0.03 | 0.8964 | 0.9122 |
| 0.05 | 0.8421 | 0.8617 |
| 0.10 | 0.7321 | 0.7541 |
| 0.15 | 0.6449 | 0.6754 |
| 0.20 | 0.5939 | 0.6179 |

Interpolating between tested points, fidelity falls below 2/3 near p = 0.14 (dynamic) and p = 0.16 (deferred).

## Noise model
Depolarizing error p on CX/CZ and p/10 on single-qubit gates; readout flip probability p. The readout error also affects the final verification bit, so F includes measurement error. At p = 0.03 the result (0.896) is below the handbook's indicative 0.92; the handbook does not fully specify its noise model.

## Notes and limitations
- `StatevectorSampler` cannot run mid-circuit measurement or `if_test`, so the dynamic circuit runs on `AerSimulator`; `StatevectorSampler` checks the deferred version.
- Deferred measurement scores slightly higher here, but it needs two-qubit gates between Alice and Bob, which is impossible when they are far apart.
- Simulation only: no real hardware, and no idle decoherence or feed-forward delay.
- Teleportation does not clone the state or send information faster than light.

## References
- Project 12, Quantum Computing Projects Handbook.
- IBM Quantum Learning, Basics of Quantum Information (Entanglement in Action).
- IBM Quantum documentation, dynamic circuits.
- Qiskit Aer documentation.

## Academic integrity
Understand and be able to explain each operation. If AI assistance was used, disclose it according to the internship's rules and verify the code yourself.
