# Structure-Guided Qubit Ordering and Error-Budgeted Truncation for Scalable QAOA Simulation Using Matrix Product States

Master's thesis, Priyesh Sivan, FAU Erlangen-Nürnberg, Lehrstuhl FAPS. Supervisor: Yufei Feng.

This repository continues the Project Thesis "Adaptive Tensor Truncation for Memory-Efficient Simulation of Restricted QAOA Circuits on Workstation-Class Hardware" (separate folder). It studies two decisions in QAOA simulation with matrix product states: the chain ordering of the qubits, and how a global truncation-error budget is spent across truncation opportunities. Both are driven by the crossing weight C_k of each MPS bond, computed from the QUBO before simulation.

## Layout

- `src/qaoa_mps/` shared code: instance generators, energy vector and error metric, QAOA-MPS circuit builder, crossing-weight profile
- `tests/` checks, including that the shared code reproduces Project Thesis results
- `experiments/` one script per stage of the method
- `results/` CSV outputs

## Environment

Python 3.11 (numba 0.57.1 does not build on 3.12 or later). Pinned versions are identical to the Project Thesis:

    py -3.11 -m venv .venv
    .venv\Scripts\activate
    pip install -r requirements.txt

## Conventions carried over from the Project Thesis

- Error metric: |E_ref − E_χ| / (E_uniform − E_ground), the optimization gap in the denominator
- Threshold 1e-5; χ grid [2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64]
- γ = 0.5, β = 0.3, base seed 900
- Censored cases are recorded and excluded from fits, never discarded
