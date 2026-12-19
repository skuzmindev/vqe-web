# Poster audit: "Noise Induced Errors in Variational Quantum Eigensolvers"

Kuzmin, Mineo, Serna (University of Scranton), presented May 6, 2026. This audit checks the poster against `vqe/vqe_1q_z_noise.py` and `vqe/vqe_2q_zz_noise.py`. Those scripts were imported and not modified. Every check is code in `run_audit.py` that prints PASS, FAIL or INFO. The raw numbers are in `results.json`, and every table below is generated into `tables.md`.

## Summary

| # | Check | Result | Evidence (one line) |
|---|---|---|---|
| 1 | Hamiltonian is H = Z, not −Z | **PASS** | `build_hamiltonian()` returns `SparsePauliOp("Z")` with coefficient +1. Ground state is \|1⟩ with E = −1. VQE from θ=1.0 converges to θ = 3.1416 with E = −1.000000. |
| 2a | "Depolarizing" model actually contains three errors | **PASS** | Both `build_noisy_simulator()`s compose depolarizing and thermal relaxation (T1=100 µs, T2=80 µs) on the gates and add a symmetric readout error. |
| 2c | Decomposition of the 1-qubit leakage | **INFO** | Gate errors add 0.55 pp in total (depolarizing 0.50, thermal 0.05). The readout setting explains 91% (5%) to 98% (20%) of the leakage. |
| 2b | 2-qubit docstring "Readout: 2%" | **FAIL** (doc only) | The function uses `readout_p` (default 0.20). The scripts were not changed. |
| 3a | The 2-qubit ground state is degenerate | **PASS** | H = Z⊗Z is diagonal with E(\|01⟩) = E(\|10⟩) = −1 and E(\|00⟩) = E(\|11⟩) = +1. |
| 3b | Which ground state VQE finds | **INFO: depends on the scipy version** | From the script's x0 (seed 42): scipy 1.15.3 → \|10⟩ (P=0.9999). scipy 1.16.2, which `environment.yml` pins → a 50/50 superposition of \|01⟩ and \|10⟩. |
| 4a | Fake builders ignore the readout setting (code) | **PASS** | `build_fake_simulator()` takes no arguments and returns `AerSimulator.from_backend(...)`. |
| 4b | Fake bars do not change across Figs 1–4 / 5–8 (numbers) | **PASS** | With the same seed, FakeManilaV2 P(\|0⟩) is 1.43% and FakeSherbrooke P(\|10⟩) is 0.982 at every readout rate, identical to the last bit. |
| 4c | FakeManilaV2 readout ≈ 1% | **PASS (approx.)** | The circuit runs on physical qubit 3, whose readout_error is **1.44%** (P(0\|1)=2.04%, P(1\|0)=0.84%). The device average is 3.73%. |
| 5 | Energies ⟨H⟩ | **DONE** | At 5→20% readout, the 1-qubit noisy energy goes −0.88 → −0.59 while FakeManilaV2 stays at −0.97. The 2-qubit noisy energy goes −0.76 → −0.34 while FakeSherbrooke stays at −0.97. |
| 6 | Reproduce the 8 poster percentages | **PASS 8/8** | All 8 are within one error-bar std, and all 8 are inside the 5–95% range over 100 seeds. |
| 7a | "\|10⟩ dominates in the noiseless cases" | **PASS with scipy 1.15.3 / FAIL with scipy 1.16.2** | Under 1.16.2, exact P(\|10⟩) = 0.500. |
| 7b | "Depolarizing model shows the largest deviation" | **PASS** | Total-variation distance from exact, noisy model vs FakeSherbrooke: 0.13–0.38 vs 0.02. |
| 7c/d | Conclusions (1-qubit flips rise, 2-qubit P(correct) falls with readout) | **PASS for the hand-built model only** | Both fake-backend curves are flat because those backends never see the setting. |

## Check 1: Hamiltonian sign

**What the poster says.** The 1-qubit section is titled "H = Z". The caption of Fig. 1 as presented said H = −Z and was later corrected to H = Z. The optimal angle is θ = π and the ground state is |1⟩.

**What the code shows.** `build_hamiltonian()` returns `SparsePauliOp("Z")` with coefficient +1.0. Its lowest eigenvalue is −1, with eigenvector |1⟩, and ⟨H⟩ at θ = π is exactly −1. COBYLA starting from θ = 1.0 converges to θ = 3.141616 with scipy 1.16.2 and to θ = 3.141702 with 1.15.3, in 24 evaluations with E = −1.000000. With H = −Z the ground state would be |0⟩ at θ = 0, which contradicts every 1-qubit figure. So the correction to H = Z is right.

**Why it matters.** The sign decides which outcome counts as "leakage". With H = Z, every count of |0⟩ at θ ≈ π is an error, which is how the poster reads Figs. 1–4.

## Check 2: what the "depolarizing noise model" is

**What the poster says.** The poster compares a "depolarizing noise model" with the fake backends.

**What the code shows.** Neither script builds a pure depolarizing model:

- **1 qubit** (`vqe_1q_z_noise.py`, lines 55–76): `depolarizing_error(0.01, 1)` composed with `thermal_relaxation_error(100 µs, 80 µs, 50 ns)` on `rx/ry/h/sdg`, plus a symmetric `ReadoutError(readout_p)`. After transpilation the circuit is still `rx` + `measure`, so the gate error does act on it.
- **2 qubits** (`build_noisy_simulator`): depolarizing 0.005 plus thermal relaxation (50 ns) on `ry/rz`, depolarizing 0.02 plus two-qubit thermal relaxation (300 ns) on `cx`, plus the same symmetric readout error. The docstring says "Readout: 2% symmetric error", but the function uses whatever `readout_p` it receives (default 0.20). The poster passed 5/10/15/20%. The audit reports this and leaves the script unchanged.

**Decomposition (1 qubit, θ at the VQE optimum).** Each part was switched on alone using the same seed. Exact values are in brackets. They come from a density-matrix simulation plus the identity leak = r + (1 − 2r)·g.

| Fig | readout r | readout only | gates only (dep+thermal) | depolarizing only | thermal only | all three (script) | share explained by readout |
|---|---|---|---|---|---|---|---|
| 1 | 5% | 5.16 ± 0.59 [5.000] | 0.58 ± 0.24 [0.550] | 0.49 ± 0.24 [0.500] | 0.07 ± 0.07 [0.050] | 5.67 ± 0.64 [5.495] | 91.0% |
| 2 | 10% | 10.72 ± 0.90 [10.000] | 0.58 ± 0.24 [0.550] | 0.49 ± 0.24 [0.500] | 0.07 ± 0.07 [0.050] | 11.16 ± 0.96 [10.440] | 95.8% |
| 3 | 15% | 15.57 ± 1.26 [15.000] | 0.58 ± 0.24 [0.550] | 0.49 ± 0.24 [0.500] | 0.07 ± 0.07 [0.050] | 15.96 ± 1.31 [15.385] | 97.5% |
| 4 | 20% | 20.33 ± 1.60 [20.000] | 0.58 ± 0.24 [0.550] | 0.49 ± 0.24 [0.500] | 0.07 ± 0.07 [0.050] | 20.65 ± 1.65 [20.330] | 98.4% |

The gate errors contribute a fixed 0.55 pp: 0.50 pp from depolarizing (p/2 for p = 0.01) and 0.05 pp from T1 decay during 50 ns. The rest is the readout rate itself, minus a small overlap term (−2r·g, at most −0.22 pp). For example, Fig. 1's 5.3% is roughly 5.0 from readout plus 0.5 from the gates.

In the 2-qubit case readout also dominates. With gates only, P(|01⟩)+P(|10⟩) = 0.974. With readout only it falls to 0.905 / 0.821 / 0.744 / 0.682 at 5/10/15/20%. See `tables.md`.

**Why it matters.** The trend on the poster is driven almost entirely by the readout setting, so it shows mostly measurement error rather than depolarizing gate noise. A more accurate label would be "custom noise model (depolarizing + T1/T2 + readout)". Because the readout rate is set directly in the code, the noisy leakage is close to that rate by construction.

## Check 3: degenerate 2-qubit ground state

**What the poster says.** "The ground state |10⟩ dominates in the noiseless cases."

**What the code shows.** H = Z⊗Z is diagonal with energies {00: +1, 01: −1, 10: −1, 11: +1}. Any a|01⟩ + b|10⟩ is a ground state with E = −1, and the script's own header says so. Which state COBYLA finds depends on the starting point and, most importantly, on the **scipy version**:

| scipy | From the script's x0 (seed 42) | 50 seeds, x0 ~ U(0.1, 0.5) (the script's distribution) | 50 seeds, x0 ~ U(0, 2π) |
|---|---|---|---|
| 1.15.3 | **\|10⟩**: P(10)=0.9999, E=−0.999999999, 139 evals | \|10⟩: 50 | superposition 27, \|10⟩ 13, \|01⟩ 10 |
| 1.16.2 (pinned in `environment.yml`) | **50/50 superposition**: P(01)=P(10)=0.500, E=−0.999999997, 164 evals | \|10⟩: 44, superposition: 6 | superposition 26, \|10⟩ 14, \|01⟩ 10 |

Both minima are true ground states. They only differ in which part of the ground subspace COBYLA reached.

P(|10⟩) alongside P(|01⟩)+P(|10⟩), as asked (mean ± std, 20 × 2000 shots, seed 2026):

| Fig | readout | method | scipy 1.15.3: P(\|10⟩) | scipy 1.15.3: P(\|01⟩)+P(\|10⟩) | scipy 1.16.2: P(\|10⟩) | scipy 1.16.2: P(\|01⟩)+P(\|10⟩) |
|---|---|---|---|---|---|---|
| 5–8 | any | exact | 1.000 | 1.000 | 0.500 | 1.000 |
| 5–8 | any | ideal sampling | 1.000 ± 0.000 | 1.000 ± 0.000 | 0.499 ± 0.010 | 1.000 ± 0.000 |
| 5 | 5% | depolarizing (script) | 0.871 ± 0.006 | 0.882 ± 0.007 | 0.441 ± 0.009 | 0.884 ± 0.008 |
| 6 | 10% | depolarizing (script) | 0.784 ± 0.007 | 0.803 ± 0.007 | 0.402 ± 0.008 | 0.805 ± 0.008 |
| 7 | 15% | depolarizing (script) | 0.699 ± 0.008 | 0.731 ± 0.007 | 0.366 ± 0.008 | 0.734 ± 0.009 |
| 8 | 20% | depolarizing (script) | 0.621 ± 0.011 | 0.671 ± 0.011 | 0.336 ± 0.010 | 0.674 ± 0.010 |
| 5–8 | any | FakeSherbrooke | 0.982 ± 0.003 | 0.984 ± 0.003 | 0.492 ± 0.010 | 0.983 ± 0.003 |

**Why it matters.** "Probability of the correct state" should be P(|01⟩)+P(|10⟩), the weight in the ground subspace. That quantity is the same under either scipy version (0.88 → 0.67 for the noisy model). P(|10⟩) alone depends on where the optimiser happened to stop. The poster should say "ground subspace {|01⟩, |10⟩}; VQE converged to |10⟩". The scipy dependence explains why someone using the pinned `environment.yml` will not get the poster's Figs. 5–8.

## Check 4: fake backends ignore the readout setting

**What the poster says.** Each figure shows FakeManilaV2 / FakeSherbrooke bars next to the readout-scaled model, which suggests they were run at that readout rate.

**What the code shows.**

- **Code.** `build_fake_simulator()` (lines 79–82 in the 1-qubit script, and the 2-qubit equivalent) takes no arguments and calls `AerSimulator.from_backend(FakeXxx())`. The readout rate never reaches it.
- **Numbers.** With the same seed at every rate, FakeManilaV2 P(|0⟩) is 1.43% and FakeSherbrooke P(|10⟩) is 0.9824 at 5, 10, 15 and 20%, identical to the last bit. With a different seed per rate, FakeManilaV2 gives 1.33 / 1.43 / 1.47 / 1.58%, which is shot noise only. The poster's 1.5 / 1.5 / 1.4 / 1.6% has the same pattern: one fixed value with sampling scatter around it.
- **Calibrated readout of the qubits actually used.** The transpiler places the circuits on specific physical qubits:

| Backend | Physical qubit | readout_error | P(0\|1) | P(1\|0) | What Aer applies |
|---|---|---|---|---|---|
| FakeManilaV2 | 3 | **1.44%** | 2.04% | 0.84% | symmetric 1.44% |
| FakeSherbrooke | 123 | 0.78% | 1.03% | 0.54% | symmetric 0.78% |
| FakeSherbrooke | 124 | 0.42% | 0.39% | 0.44% | symmetric 0.42% |

The other FakeManilaV2 qubits are q0 3.53%, q1 2.19%, q2 9.64% and q4 1.86%. The transpiler picks q3 because it is the best one, and it did so on every call tested. The "~1%" estimate is roughly right for the qubit used (1.44%) but not for the device as a whole (3.73% average). The FakeManilaV2 leakage of 1.49% (10⁶-shot estimate) is about this 1.44% readout error plus a small gate error.

**Why it matters.** The fake-backend bars are a fixed reference at about 1.5% readout, not a model at 5–20%. Comparing them with the 5–20% model mixes two different readout rates. The poster's statement that FakeManilaV2 "stays low" is about the device's calibration, not robustness to noise.

## Check 5: energies (not on the poster)

⟨H⟩ is shown as mean ± std over 20 repetitions. The 1-qubit runs use E = P0 − P1 per repetition (1000 shots). The 2-qubit runs use E = P00 − P01 − P10 + P11 (2000 shots).

**1 qubit, H = Z (ground energy −1):**

| Fig | readout | exact | ideal | depolarizing (script) | FakeManilaV2 |
|---|---|---|---|---|---|
| 1 | 5% | −1.000000 | −1.0000 ± 0.0000 | −0.8828 ± 0.0205 | −0.9714 ± 0.0064 |
| 2 | 10% | −1.000000 | −1.0000 ± 0.0000 | −0.7867 ± 0.0247 | −0.9714 ± 0.0064 |
| 3 | 15% | −1.000000 | −1.0000 ± 0.0000 | −0.6863 ± 0.0316 | −0.9714 ± 0.0064 |
| 4 | 20% | −1.000000 | −1.0000 ± 0.0000 | −0.5888 ± 0.0324 | −0.9714 ± 0.0064 |

**2 qubits, H = Z⊗Z (ground energy −1):**

| Fig | readout | exact | ideal | depol. (scipy 1.15.3) | FakeSherbrooke (1.15.3) | depol. (scipy 1.16.2) | FakeSherbrooke (1.16.2) |
|---|---|---|---|---|---|---|---|
| 5 | 5% | −1.000000 | −1.0000 ± 0.0000 | −0.7638 ± 0.0133 | −0.9676 ± 0.0066 | −0.7684 ± 0.0162 | −0.9667 ± 0.0059 |
| 6 | 10% | −1.000000 | −1.0000 ± 0.0000 | −0.6061 ± 0.0134 | −0.9676 ± 0.0066 | −0.6108 ± 0.0160 | −0.9667 ± 0.0059 |
| 7 | 15% | −1.000000 | −1.0000 ± 0.0000 | −0.4627 ± 0.0147 | −0.9676 ± 0.0066 | −0.4689 ± 0.0185 | −0.9667 ± 0.0059 |
| 8 | 20% | −1.000000 | −1.0000 ± 0.0000 | −0.3413 ± 0.0213 | −0.9676 ± 0.0066 | −0.3486 ± 0.0193 | −0.9667 ± 0.0059 |

**Why it matters.** The energy is the quantity VQE minimises, and unlike P(|10⟩) it does not care which ground state was reached. Both scipy versions give the same energies within error. For readout only, the expected energy is −(1−2r) in 1 qubit and −(1−2r)² in 2 qubits. So readout error shrinks the 2-qubit energy roughly twice as fast, which matches −0.34 vs −0.59 at 20%.

## Check 6: reproduction of every poster number

The original scripts call `build_histogram_data` without a seed, so the poster figures cannot be regenerated exactly to the last bit. The audit uses master seed 2026 through the scripts' own `build_histogram_data(seed=...)`, and verifies that its per-repetition sampler matches that function (check `0_replica_matches_script`: PASS). It then compares each poster value with three things: the audit's run, the exact or 10⁶-shot expected value, and the spread over 100 master seeds. The 1-qubit numbers do not depend on the scipy version: θ ≈ π under both.

| Fig | readout | method | poster | audit | diff (pp) | std (pp) | within 1 std | expected | seed range, 5–95% | poster's percentile in seed spread |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 5% | depolarizing (script) | 5.3 | 5.86 | +0.56 | 1.03 | yes | 5.49 | 5.28–5.75 | 8 |
| 2 | 10% | depolarizing (script) | 10.4 | 10.66 | +0.26 | 1.24 | yes | 10.44 | 10.04–10.82 | 37 |
| 3 | 15% | depolarizing (script) | 15.2 | 15.68 | +0.48 | 1.58 | yes | 15.38 | 14.99–15.81 | 21 |
| 4 | 20% | depolarizing (script) | 20.2 | 20.56 | +0.36 | 1.62 | yes | 20.33 | 19.88–20.80 | 31 |
| 1 | 5% | FakeManilaV2 | 1.5 | 1.43 | −0.07 | 0.32 | yes | 1.49 | 1.38–1.60 | 52 |
| 2 | 10% | FakeManilaV2 | 1.5 | 1.43 | −0.07 | 0.32 | yes | 1.49 | 1.38–1.60 | 52 |
| 3 | 15% | FakeManilaV2 | 1.4 | 1.43 | +0.03 | 0.32 | yes | 1.49 | 1.38–1.60 | 15 |
| 4 | 20% | FakeManilaV2 | 1.6 | 1.43 | −0.17 | 0.32 | yes | 1.49 | 1.38–1.60 | 93 |

All 8 numbers reproduce within one std, and all lie inside the 5–95% band of 20-repetition means over 100 seeds. Fig. 1's 5.3% is in the low tail (8th percentile) but still inside that band. All four poster noisy values sit slightly below the exact expectation, by 0.04 to 0.20 pp. That fits a single unlucky draw, or one seed reused across the four runs. Nothing here points to a code difference.

The poster gives no 2-qubit numbers, only qualitative statements, so those were reproduced as claims:

- "|10⟩ dominates in the noiseless cases": **PASS with scipy 1.15.3, FAIL with 1.16.2**. Under 1.16.2 the noiseless bars are 0.50 / 0.50 for |01⟩ / |10⟩. This is the one place where a version difference changes a poster statement. The poster was almost certainly made with scipy < 1.16. `environment.yml` pins 1.16.2, so that pin does not match the poster.
- "Depolarizing model shows the largest deviation": **PASS** under both versions. Its total-variation distance from exact is 0.13 / 0.22 / 0.30 / 0.38 (1.15.3), compared with 0.018 for FakeSherbrooke.
- Conclusions: the 1-qubit flip probability rises (5.86 → 20.56%) and the 2-qubit P(correct) falls (0.871 → 0.621). **PASS for the hand-built model only.** Both fake backends are flat by construction (Check 4).

Other observations:
- 2 qubits: on the noisy simulator, transpilation drops the final `rz(p2)`, `rz(p3)` before measurement (the transpiled circuit is `ry×4, rz×2, cx, measure×2`). The 1-qubit-gate error attached to those two `rz` gates never fires. The effect is small, but the model is slightly weaker than the code reads.
- The scripts' `main()` uses `readout_p=0.20` only. Figs. 1–3 and 5–7 must have come from the Streamlit app or from edited calls. The app routes through the same functions, so the numbers are equivalent.

## Environment and how to rerun

- Container: Linux x86_64, **Python 3.13.18**. `environment.yml` specifies Python 3.12.8, which was not tested here; the 1-qubit numbers match the script's own function under seed, so no Python-version effect is expected.
- Pinned stack (`requirements-pinned.txt`, as in `vqe/environment.yml`): qiskit 2.1.2, qiskit-aer 0.17.2, qiskit-ibm-runtime 0.41.1, numpy 2.3.3, **scipy 1.16.2**, matplotlib 3.10.6.
- Stack that matches the poster (`requirements-poster-match.txt`): identical except **scipy 1.15.3**.
- rustworkx 0.18.1 was pulled in by pip (`environment.yml` lists 0.17.1).
- Seeds: master 2026 for all figure runs; 0–99 for the seed spread; 42 for the 2-qubit x0 (as in the script); 0–49 for the multistart runs; 7 for the 10⁶-shot references.
- Runtime is about 16–17 minutes per environment, mostly the 100-seed spread.

```bash
# from the repo root
python3 -m venv .venv-pinned && .venv-pinned/bin/pip install -r audit/poster/requirements-pinned.txt
python3 -m venv .venv-poster && .venv-poster/bin/pip install -r audit/poster/requirements-poster-match.txt
.venv-pinned/bin/python audit/poster/run_audit.py   # -> audit/poster/runs/results_scipy1.16.2.json
.venv-poster/bin/python audit/poster/run_audit.py   # -> audit/poster/runs/results_scipy1.15.3.json
.venv-pinned/bin/python audit/poster/make_report_tables.py   # -> results.json, tables.md
```

Files: `run_audit.py` (all checks), `make_report_tables.py` (merges the runs), `results.json` (everything, both scipy versions, including per-repetition values), `tables.md` (generated tables), `runs/` (per-version JSON and console logs with every PASS/FAIL line).
