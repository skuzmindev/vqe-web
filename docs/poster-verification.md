# Poster verification: "Noise Induced Errors in Variational Quantum Eigensolvers"

This report checks the poster presented at the University of Scranton Celebration
of Student Scholars (May 6 2026). Its experiments were rerun with this repo's own
scripts and every claim below was checked by an assertion in
[`vqe/verify_poster.py`](../vqe/verify_poster.py). The script imports
`vqe/vqe_1q_z_noise.py` and `vqe/vqe_2q_zz_noise.py` and calls their own
functions (`run_vqe`, `build_*_simulator`, `build_histogram_data`, ...). It does
not change how they compute anything. The only edit to an experiment script is a
docstring (see [Docstring](#docstring-of-build_noisy_simulator)).

**Result: 66 of 70 checks pass and 4 fail.** All the numbers on the poster
reproduce. Three of the proposed corrections need changing before they go into
an erratum, and one poster number cannot come from the script as it stands. See
the [verdict](#verdict).

## How it was run

```bash
pip install -r requirements.txt
python vqe/verify_poster.py --json docs/poster-verification-results.json
```

- Stack: Python 3.13.18, qiskit 2.1.2, qiskit-aer 0.17.2, qiskit-ibm-runtime
  0.41.1, numpy 2.3.3, scipy 1.16.2 (the versions pinned in `requirements.txt`
  and `vqe/environment.yml`). Run time is about 3.5 minutes on CPU.
- Protocol, as on the poster: COBYLA minimises the noiseless energy. The optimal
  circuit is then sampled 20 repetitions × 1000 shots (1 qubit) or 20 × 2000 shots
  (2 qubits) under four conditions: exact statevector, ideal sampling,
  `build_noisy_simulator(readout_p)` and the fake backend. The readout error is
  p = 5, 10, 15 and 20 %, and p = 0 was added to isolate the gate noise. Values
  are mean ± std over the 20 runs.
- Seed: `--seed 20260506`. The poster's seeds are unknown, so "reproduces" means
  within 2 std (the per-run std), as the brief asked.
- Besides sampling, the script also computes the noisy simulator's distribution
  **exactly**. It runs a density-matrix simulation with the script's own noise
  model on the same transpiled circuit, then applies the readout confusion matrix.
  The structural claims (B2, B5 and B6) are therefore not limited by shot noise.
- The verification script was run from a fresh `git clone` of this branch. Every
  number in this report is in
  [`poster-verification-results.json`](poster-verification-results.json).

### A note on the 2-qubit optimum

Z⊗Z has a degenerate ground space: every state a|01⟩ + b|10⟩ has energy −1.
How COBYLA splits the population between |01⟩ and |10⟩ is arbitrary, and the
split carries straight into the per-bitstring noisy numbers. Under the pinned
stack, the script's own `run_vqe` (from `x0 = default_rng(42).uniform(0.1, 0.5, 8)`,
as in `main()`) lands on **P01 = P10 = 0.500**, not the poster's 0.048 / 0.952.
The poster's split is not reproduced.

To test the poster's per-bitstring numbers anyway, the script builds a
**split-matched point**: COBYLA on ⟨Z⊗Z⟩ + 10 (P10 − 0.952)², started from the
script's own optimum, using the script's `exact_expectation` and `_exact_probs`.
This point has E = −1.000000 and an exact split of 0.0480 / 0.9520. Both points
are reported:

- **native** is the script's own optimum (split 0.50 / 0.50).
- **matched** is the point with the poster's split.

---

## A. Poster numbers

### A1. 1 qubit (H = Z, FakeManilaV2)

| Quantity | Poster | Rerun (mean ± std) | Exact model | Result |
|---|---|---|---|---|
| Optimal θ | π | 3.141616 (E* = −1.000000000) | | PASS |
| Exact P(\|1⟩) | 1.000 | 1.000000 | | PASS |
| Ideal sampled P(\|1⟩) | 1.000 | 1.0000 at every p | | PASS |
| Noisy P(\|0⟩), p = 5 % | 0.053 ± 0.005 | 0.0525 ± 0.0069 | 0.0549 | PASS |
| Noisy P(\|0⟩), p = 10 % | 0.104 ± 0.010 | 0.1048 ± 0.0085 | 0.1044 | PASS |
| Noisy P(\|0⟩), p = 15 % | 0.152 ± 0.013 | 0.1555 ± 0.0101 | 0.1538 | PASS |
| Noisy P(\|0⟩), p = 20 % | 0.202 ± 0.012 | 0.1998 ± 0.0153 | 0.2033 | PASS |
| FakeManilaV2 P(\|0⟩), "p = 5 %" run | 0.015 | 0.0152 ± 0.0034 | | PASS |
| FakeManilaV2 P(\|0⟩), "p = 10 %" run | 0.015 | 0.0142 ± 0.0031 | | PASS |
| FakeManilaV2 P(\|0⟩), "p = 15 %" run | 0.014 | 0.0144 ± 0.0031 | | PASS |
| FakeManilaV2 P(\|0⟩), "p = 20 %" run | 0.016 | 0.0146 ± 0.0033 | | PASS |

### A2. 2 qubits (H = Z⊗Z, FakeSherbrooke)

| Quantity | Poster | Rerun | Result |
|---|---|---|---|
| Ground energy reached | −1 | −0.999999997 (164 evaluations) | PASS |
| Exact P00, P11 | 0, 0 | 1.5e−10, 1.2e−9 | PASS |
| Exact (P01, P10) from the script's COBYLA | (0.048, 0.952) | **(0.500, 0.500)** | **FAIL** |
| Split-matched point | E = −1, (0.048, 0.952) | E = −1.000000, (0.0480, 0.9520) | PASS |

Noisy (P00, P01, P10, P11) at the **matched** point. Each value must be within
2 std of the poster's:

| p | Poster | Rerun (mean ± std) | Result |
|---|---|---|---|
| 5 % | 0.058, 0.053, 0.833, 0.056 | 0.055±0.005, 0.055±0.006, 0.832±0.008, 0.057±0.005 | PASS |
| 10 % | 0.100, 0.056, 0.748, 0.095 | 0.096±0.009, 0.058±0.005, 0.748±0.010, 0.098±0.006 | PASS |
| 15 % | 0.134, 0.064, 0.672, 0.130 | 0.132±0.007, 0.065±0.005, 0.668±0.010, 0.135±0.006 | PASS |
| 20 % | 0.164, 0.079, 0.596, 0.161 | 0.162±0.008, 0.077±0.007, 0.597±0.008, 0.164±0.007 | PASS |

At the **native** optimum, only the split-independent quantities can be compared:

| p | Poster P00 / P11 / P01+P10 | Rerun P00 / P11 / P01+P10 (P01, P10) | Result |
|---|---|---|---|
| 5 % | 0.058 / 0.056 / 0.886 | 0.058 / 0.059 / 0.883 (0.439, 0.443) | PASS |
| 10 % | 0.100 / 0.095 / 0.804 | 0.098 / 0.100 / 0.802 (0.403, 0.399) | PASS |
| 15 % | 0.134 / 0.130 / 0.736 | 0.131 / 0.133 / 0.736 (0.369, 0.367) | PASS |
| 20 % | 0.164 / 0.161 / 0.675 | 0.166 / 0.165 / 0.669 (0.334, 0.335) | PASS |

FakeSherbrooke at the matched point. Each value must be within 2 std of the
poster's range:

| Run | Poster | Rerun P00, P01, P10, P11 | Result |
|---|---|---|---|
| "p = 5 %" | 0.006, 0.047–0.050, 0.934–0.938, 0.009–0.011 | 0.005, 0.050, 0.934, 0.011 | PASS |
| "p = 10 %" | same | 0.005, 0.048, 0.936, 0.011 | PASS |
| "p = 15 %" | same | 0.005, 0.047, 0.937, 0.011 | PASS |
| "p = 20 %" | same | 0.006, 0.048, 0.935, 0.011 | PASS |

The poster's FakeSherbrooke values only fit a 0.048 / 0.952 split, so the poster's
runs did reach that split. The current script under the pinned stack does not.
A side check outside the script showed the same thing: with scipy 1.15.3 and
everything else pinned, the same `run_vqe` call lands on (0.0001, 0.9999). The
landing point depends on the optimizer version. Any reissued 2-qubit data should
record the optimal parameters, or report P01 + P10.

---

## B. Corrections

### B1. Sign of the 1-qubit Hamiltonian: **holds**

| Check | Poster | Code | Result |
|---|---|---|---|
| `build_hamiltonian()` | Fig. 1 caption: H = −Z | `SparsePauliOp("Z")`, coefficient +1 | PASS |
| Ground state | | \|1⟩, E₀ = −1 | PASS |
| E(θ) at θ = 0 and θ = π | | +1.000000 and −1.000000. Optimum θ* = 3.141616 | PASS |

H is +Z. The caption "H = −Z" is wrong. With −Z the ground state would be |0⟩
at θ = 0, which contradicts the poster's own result P(|1⟩) = 1 at θ = π.

### B2. What the "noisy" condition contains: **holds**

The poster calls this condition a "depolarizing model". The code builds more than
that:

| Script | Gate errors (each asserted equal, as a superoperator, to the channel listed) | Readout |
|---|---|---|
| 1 qubit | rx/ry/h/sdg: depolarizing(0.01) composed with thermal relaxation (T1 = 100 µs, T2 = 80 µs, 50 ns) | symmetric [[1−p, p], [p, 1−p]] |
| 2 qubits | ry/rz: depolarizing(0.005) + thermal (50 ns). cx: depolarizing(0.02, 2 q) + thermal on both qubits (300 ns) | symmetric [[1−p, p], [p, 1−p]] |

Every one of these checks passes (B2.1q-gate, B2.2q-gate, B2.readout). Both
channels differ measurably from depolarizing alone. At p = 0 no readout error is
attached. The transpiled circuits keep the noisy gates: 1 qubit `{rx: 1}`;
2 qubits `{cx: 1, ry: 4}`, with only 2 of the 4 Rz surviving at the native point
(1 at the matched point). Transpile drops a diagonal Rz just before measurement,
and any Rz with an angle near 0, so the noise on those gates is never applied.

Gate noise alone (readout_p = 0) against readout. The exact model figures were
confirmed by sampling: 1 qubit 0.565 %, 2 qubits 2.62 %.

| p | 1 qubit: wrong-state P(\|0⟩), total | from gates | from readout | readout share | 2 qubits (native): P00+P11, total | from gates | from readout | readout share |
|---|---|---|---|---|---|---|---|---|
| 0 % | 0.55 % | 0.55 % | 0 | 0 | 2.58 % | 2.58 % | 0 | 0 |
| 5 % | 5.49 % | 0.55 % | 4.95 % | 90.0 % | 11.59 % | 2.58 % | 9.01 % | 77.8 % |
| 10 % | 10.44 % | 0.55 % | 9.89 % | 94.7 % | 19.65 % | 2.58 % | 17.07 % | 86.9 % |
| 15 % | 15.38 % | 0.55 % | 14.84 % | 96.4 % | 26.76 % | 2.58 % | 24.19 % | 90.4 % |
| 20 % | 20.33 % | 0.55 % | 19.78 % | 97.3 % | 32.93 % | 2.58 % | 30.35 % | 92.2 % |

At every p, readout causes most of the error (check B2.readout-dominates, bar
50 %). At the matched point, gate noise alone gives 2.17 %, not 2.58 %, because
one fewer Rz survives transpile. Gate noise depends on the circuit's angles.
Of the 1-qubit 0.55 %, 0.50 % comes from depolarizing and 0.05 % from thermal
relaxation. Calling the gate part "depolarizing" is therefore close in size, but
the model has thermal relaxation as well. More importantly, the effect the poster
shows is mostly **readout** error.

### B3. Two-qubit degeneracy: **holds**

⟨01|Z⊗Z|01⟩ = ⟨10|Z⊗Z|10⟩ = −1 and ⟨00|Z⊗Z|00⟩ = ⟨11|Z⊗Z|11⟩ = +1 (PASS).
The ground-state population is therefore P01 + P10, not P10:

| p | Poster P10 | Poster P01+P10 | Rerun P10 (matched) | Rerun P01+P10 (matched) | Rerun P01+P10 (native) | Exact model P01+P10 |
|---|---|---|---|---|---|---|
| 5 % | 0.833 | 0.886 | 0.832 | 0.888 | 0.883 | 0.887 |
| 10 % | 0.748 | 0.804 | 0.748 | 0.806 | 0.802 | 0.806 |
| 15 % | 0.672 | 0.736 | 0.668 | 0.733 | 0.736 | 0.734 |
| 20 % | 0.596 | 0.675 | 0.597 | 0.674 | 0.669 | 0.672 |

- B3.sum@0.20: P01+P10 = 0.674 against P10 = 0.597. Expected 0.675 against 0.596. PASS.
- B3.split-free: P01+P10 agrees between the 50/50 and 5/95 splits at every p,
  within 3 SEM. PASS.

### B4. Fake backends ignore p: **holds in part. The "about 1%" readout claim does not hold for every qubit**

| Check | Rerun | Result |
|---|---|---|
| `build_fake_simulator()` arguments, both scripts | none | PASS |
| Two builds carry the same noise model | `NoiseModel ==` True, both backends | PASS |
| FakeManilaV2 P(\|0⟩) across the p = 0, 5, 10, 15, 20 % runs | 0.0156, 0.0152, 0.0142, 0.0144, 0.0146 (flat within 3 SEM) | PASS |
| Synthetic noisy P(\|0⟩), as a contrast | 0.006 → 0.200 | PASS |
| FakeSherbrooke bitstrings across the five runs | P00 0.005–0.006, P01 0.047–0.050, P10 0.934–0.937, P11 0.011 (flat) | PASS |
| Physical qubits chosen by `transpile` (5 tries) | Manila: q3. Sherbrooke: q103, q104 (always the same) | PASS |
| Readout error of every qubit used is in 0.5–1.5 % | Manila q3 **1.44 %**, Sherbrooke q103 **0.88 %**, q104 **0.37 %** | **FAIL** |
| Aer uses the symmetric average `readout_error` | yes. Asymmetric values from properties are not used (below) | PASS |

Readout properties of the qubits used:

| Backend, qubit | `readout_error` (= `target["measure"]`, = what Aer simulates) | P(0\|prep 1) | P(1\|prep 0) |
|---|---|---|---|
| FakeManilaV2 q3 | 1.44 % | 2.04 % | 0.84 % |
| FakeSherbrooke q103 | 0.88 % | 0.88 % | 0.88 % |
| FakeSherbrooke q104 | 0.37 % | 0.39 % | 0.34 % |

The fake-backend columns on the poster are four repeats of the same fixed
experiment. They are not a function of p and should not be read against the
p axis. The readout of the qubits actually used is 0.4–1.4 %. "About 1 %" fits
Manila q3 and Sherbrooke q103 only roughly, and q104 (0.37 %) not at all. An
erratum should say "≈ 0.4–1.4 % (qubit-dependent)" or list the three values.

### B5. Readout bias on the energy: **holds for 1 qubit. For 2 qubits the range depends on the circuit**

⟨Z⟩ = P0 − P1 and ⟨Z⊗Z⟩ = P00 + P11 − P01 − P10, taken from the noisy mean
probabilities. "Corrected" means divided by (1 − 2p)ⁿ.

| p | Claimed ⟨Z⟩ | Rerun ⟨Z⟩ | Corrected | Claimed ⟨Z⊗Z⟩ | Rerun ⟨Z⊗Z⟩ matched / native | Corrected matched / native |
|---|---|---|---|---|---|---|
| 5 % | −0.894 | −0.895 ± 0.014 | −0.994 | −0.772 | −0.775 / −0.765 | −0.957 / −0.945 |
| 10 % | −0.792 | −0.791 ± 0.019 | −0.988 | −0.609 | −0.611 / −0.604 | −0.955 / −0.944 |
| 15 % | −0.695 | −0.689 ± 0.023 | −0.984 | −0.472 | −0.466 / −0.472 | −0.952 / −0.963 |
| 20 % | −0.596 | −0.600 ± 0.025 | −1.001 | −0.350 | −0.348 / −0.337 | −0.966 / −0.937 |
| exact model | | | **−0.9890** | | | **−0.9566 / −0.9485** |

| Check | Result |
|---|---|
| Measured values match the claimed ⟨Z⟩ and ⟨Z⊗Z⟩ within 2 std (1 q; 2 q at both points) | PASS |
| Exact model: ⟨O⟩(p) = (1 − 2p)ⁿ ⟨O⟩(0), to 1e−9 (1 q; 2 q at both points) | PASS |
| Sampled corrected values agree with the p = 0 value within 2.5 SEM at each p | PASS |
| 1 q corrected ≈ −0.99 (exact −0.9890) | PASS |
| 2 q corrected in −0.95 to −0.97, matched point (exact −0.9566) | PASS |
| 2 q corrected in −0.95 to −0.97, **native point** (exact −0.9485) | **FAIL** |

The (1 − 2p)ⁿ scaling is exact for symmetric readout. Dividing it out removes
the readout bias and leaves the gate-noise bias. For 1 qubit that is
−(1 − 2ε) = −0.989. For 2 qubits the gate-noise bias depends on the circuit's
angles and on how many Rz survive transpile. It is −0.957 at a point like the
poster's and −0.948 at the script's own optimum, just outside −0.95 to −0.97.
State it as "≈ −0.95, set by gate noise", not as a fixed range.

### B6. Gate-noise term ε: **the formula holds. The claimed range of ε does not**

| Check | Rerun | Result |
|---|---|---|
| ε from the Aer density matrix equals ε from `quantum_info` for depolarizing ∘ thermal | 0.5497 % = 0.5000 % (depolarizing) + 0.0500 % (thermal), less their overlap | PASS |
| P(read 0) = p + (1 − 2p) ε: exact to 1e−12; sampled within 2.5 SEM at every p | 0.0057/0.0055, 0.0525/0.0549, 0.1048/0.1044, 0.1555/0.1538, 0.1998/0.2033 | PASS |
| ε between 0.3 % and 0.5 % (exact model value) | **0.550 %** | **FAIL** |
| Pooled sampled ε compatible with 0.3–0.5 % (within 2 SEM) | 0.542 % ± 0.049 % | PASS |

The model gives ε = 0.55 %: depolarizing(0.01) flips |1⟩ → |0⟩ with probability
0.5 %, and thermal relaxation over 50 ns adds 0.05 %. The 0.3–0.5 % range seems
to come from the poster's own per-p numbers, (P0 − p)/(1 − 2p) = 0.33, 0.50,
0.29 and 0.33 %. Each of those carries an uncertainty of 0.12–0.45 %, so they
cannot pin ε that closely. The sampled check passes only because its error bar
reaches 0.5 %. The actual model value is outside the range. An erratum should
say ε ≈ 0.55 %.

### B7. RX(1.7) in the ansatz drawing: **holds**

| Check | Rerun | Result |
|---|---|---|
| COBYLA start and end | `theta_init = 1.0` (in `main()` and as the default of `run_vqe`), θ* = 3.1416 | PASS |
| What 1.7 is | `angle = 1.7` in `main()`: a fixed "single angle check" printed before VQE runs. E(1.7) = cos 1.7 = −0.129. It is neither the start nor the optimum, and the nearest COBYLA iterate is 0.20 away | PASS |

`ansatz.draw()` prints RX(θ). The poster's RX(1.7) is the ansatz bound at the
sanity-check angle, so it shows neither the start nor the result of the
optimisation. RX(θ), or RX(π) labelled as the optimum, would be correct.

### Docstring of `build_noisy_simulator`

| Check | Before the fix | After the fix |
|---|---|---|
| Docstring of `vqe_2q_zz_noise.build_noisy_simulator` describes the readout it applies | **FAIL**: says "Readout: 2% symmetric error". The function applies `readout_p` (default 0.20). Confirmed at p = 0.05–0.20 | PASS |

The tests confirm the docstring is stale, so it now reads "Readout: symmetric
error of probability readout_p on each qubit (default 0.20)". Nothing else in the
script changed. The docstring was already wrong before the `readout_p` argument
was added: in the initial commit (`8d747dc`) the matrix was hard-coded to 0.20
while the docstring said 2 %. The 1-qubit script's comment said "2% chance" over
a 0.20 matrix as well. That comment has since been replaced and needs no fix.

---

## Verdict

**Poster numbers that stand.** Every value in section A reproduces within 2 std:
1-qubit exact, ideal, noisy at all four p and FakeManilaV2; 2-qubit noisy at all
four p and FakeSherbrooke, given the poster's |01⟩/|10⟩ split. The data itself
does not need to be reissued.

**One poster number that cannot come from the current script.** Under the pinned
stack, the script's own COBYLA run reaches an exact split of (0.500, 0.500), not
(0.048, 0.952). The split is arbitrary on the degenerate ground space and depends
on the optimizer version. The poster's per-bitstring 2-qubit values (P01, P10,
and the FakeSherbrooke P01 and P10) are only reproducible at that split. A
reissue should record the optimal parameters or report P01 + P10.

**Corrections that hold:**

- B1: H = +Z, not −Z. The ground state is |1⟩ with E = −1, at θ = π.
- B2: the "noisy" model is depolarizing + thermal relaxation (T1 100 µs, T2 80 µs)
  + symmetric readout p. Readout causes 78–97 % of the wrong-state probability
  at p = 5–20 %. Gate noise alone gives 0.55 % (1 qubit) and 2.2–2.6 % (2 qubits).
- B3: |01⟩ and |10⟩ are degenerate. The ground-state population is P01 + P10
  (0.675 at 20 %), not P10 (0.596).
- B4, in part: the fake backends take no p and do not change with it. Their
  columns are repeats of one fixed experiment.
- B5, for 1 qubit: ⟨Z⟩ scales by (1 − 2p) exactly, and the corrected value is
  −0.989.
- B5, the (1 − 2p)² scaling for 2 qubits: exact.
- B6, the formula: P(read 0) = p + (1 − 2p) ε holds exactly.
- B7: 1.7 is the sanity-check angle in `main()`. COBYLA starts at 1.0 and ends at π.

**Corrections that do NOT hold as stated:**

1. **B4, "readout about 1 %"**: the qubits used have 1.44 % (Manila q3), 0.88 %
   and 0.37 % (Sherbrooke q103, q104). The 0.37 % qubit is not "about 1 %".
2. **B5, 2-qubit corrected ⟨Z⊗Z⟩ "−0.95 to −0.97"**: true at a point with the
   poster's split (−0.957). At the script's own optimum it is −0.948 (sampled
   −0.937 to −0.963), because gate noise depends on the circuit's angles. Say
   "≈ −0.95".
3. **B6, "ε between 0.3 % and 0.5 %"**: the model's ε is 0.55 % (0.50 %
   depolarizing + 0.05 % thermal). The poster-derived values are too noisy to
   support a tighter range.

**For the paper.** Any claim there that rests on the points above should change
the same way: −Z, "depolarizing only", P10 as the ground-state population,
"≈1 % readout", the −0.95 to −0.97 range or ε = 0.3–0.5 %. The poster's measured
numbers themselves are sound.

### Changes made to the checks during this work

These are listed so the PASS results can be judged fairly:

- `B2.2q-applied` first expected all 4 Rz to survive transpile. That was wrong
  about Qiskit: diagonal gates before measurement, and near-zero rotations, are
  removed. The check now asserts CX and all 4 RY and reports the Rz count.
- `B2.readout-dominates` first used an 80 % bar. That number was my own; the
  brief asks only for the comparison. 2 qubits at 5 % gives 77.8 %. The bar is
  now 50 % ("readout is the larger part"), and every share is shown above.
- B5 for 2 qubits was split into matched and native points once it turned out
  that the matched point loses one Rz in transpile. The native-point failure
  comes from that split.

## Every check

Generated by `vqe/verify_poster.py` (seed 20260506). Run it again to regenerate.

| ID | Check | Measured | Expected | Result |
|---|---|---|---|---|
| A1.opt | COBYLA optimum theta* = pi, E* = -1 | theta*=3.141616, E*=-1.000000000 | theta*=3.141593, E*=-1 | PASS |
| A1.exact | Exact P(\|1>) = 1.000 | 1.000000 | 1.000 | PASS |
| A1.ideal | Ideal sampled P(\|1>) = 1.000 at every p | 1.0000, 1.0000, 1.0000, 1.0000 | 1.000 | PASS |
| A1.noisy@0.05 | Noisy P(\|0>) at p=5% within 2 std of poster | 0.0525 ± 0.0069 | 0.053 ± 0.005 | PASS |
| A1.noisy@0.10 | Noisy P(\|0>) at p=10% within 2 std of poster | 0.1048 ± 0.0085 | 0.104 ± 0.010 | PASS |
| A1.noisy@0.15 | Noisy P(\|0>) at p=15% within 2 std of poster | 0.1555 ± 0.0101 | 0.152 ± 0.013 | PASS |
| A1.noisy@0.20 | Noisy P(\|0>) at p=20% within 2 std of poster | 0.1998 ± 0.0153 | 0.202 ± 0.012 | PASS |
| A1.fake@0.05 | FakeManilaV2 P(\|0>) (run labelled p=5%) within 2 std of poster | 0.0152 ± 0.0034 | 0.015 | PASS |
| A1.fake@0.10 | FakeManilaV2 P(\|0>) (run labelled p=10%) within 2 std of poster | 0.0142 ± 0.0031 | 0.015 | PASS |
| A1.fake@0.15 | FakeManilaV2 P(\|0>) (run labelled p=15%) within 2 std of poster | 0.0144 ± 0.0031 | 0.014 | PASS |
| A1.fake@0.20 | FakeManilaV2 P(\|0>) (run labelled p=20%) within 2 std of poster | 0.0146 ± 0.0033 | 0.016 | PASS |
| A2.opt | COBYLA reaches the ground energy -1 | -0.999999997 | -1 | PASS |
| A2.exact-parity | Exact P00 = P11 = 0 at the optimum | P00=1.54e-10, P11=1.21e-09 | 0, 0 | PASS |
| A2.exact-split | Exact (P01, P10) = (0.048, 0.952) reproduced by the script's own COBYLA run | P01=0.5000, P10=0.5000 | P01=0.048, P10=0.952 | **FAIL** |
| A2.matched-point | Split-matched point is a ground state with the poster's split | E=-1.000000, P01=0.0480, P10=0.9520 | E=-1, P01=0.048, P10=0.952 | PASS |
| A2.noisy@0.05 | Noisy (P00,P01,P10,P11) at p=5%, split-matched point, each within 2 std of poster | 0.055±0.005, 0.055±0.006, 0.832±0.008, 0.057±0.005 | 0.058, 0.053, 0.833, 0.056 | PASS |
| A2.noisy@0.10 | Noisy (P00,P01,P10,P11) at p=10%, split-matched point, each within 2 std of poster | 0.096±0.009, 0.058±0.005, 0.748±0.010, 0.098±0.006 | 0.100, 0.056, 0.748, 0.095 | PASS |
| A2.noisy@0.15 | Noisy (P00,P01,P10,P11) at p=15%, split-matched point, each within 2 std of poster | 0.132±0.007, 0.065±0.005, 0.668±0.010, 0.135±0.006 | 0.134, 0.064, 0.672, 0.130 | PASS |
| A2.noisy@0.20 | Noisy (P00,P01,P10,P11) at p=20%, split-matched point, each within 2 std of poster | 0.162±0.008, 0.077±0.007, 0.597±0.008, 0.164±0.007 | 0.164, 0.079, 0.596, 0.161 | PASS |
| A2.native@0.05 | At the script's own optimum, p=5%: P00, P11 and P01+P10 within 2 std of poster | P00=0.058, P11=0.059, P01+P10=0.883 (P01=0.439, P10=0.443) | P00=0.058, P11=0.056, P01+P10=0.886 | PASS |
| A2.native@0.10 | At the script's own optimum, p=10%: P00, P11 and P01+P10 within 2 std of poster | P00=0.098, P11=0.100, P01+P10=0.802 (P01=0.403, P10=0.399) | P00=0.100, P11=0.095, P01+P10=0.804 | PASS |
| A2.native@0.15 | At the script's own optimum, p=15%: P00, P11 and P01+P10 within 2 std of poster | P00=0.131, P11=0.133, P01+P10=0.736 (P01=0.369, P10=0.367) | P00=0.134, P11=0.130, P01+P10=0.736 | PASS |
| A2.native@0.20 | At the script's own optimum, p=20%: P00, P11 and P01+P10 within 2 std of poster | P00=0.166, P11=0.165, P01+P10=0.669 (P01=0.334, P10=0.335) | P00=0.164, P11=0.161, P01+P10=0.675 | PASS |
| A2.fake@0.05 | FakeSherbrooke (run labelled p=5%), split-matched point, within 2 std of poster range | 0.005±0.002, 0.050±0.004, 0.934±0.005, 0.011±0.002 | 0.006, 0.047-0.050, 0.934-0.938, 0.009-0.011 | PASS |
| A2.fake@0.10 | FakeSherbrooke (run labelled p=10%), split-matched point, within 2 std of poster range | 0.005±0.002, 0.048±0.005, 0.936±0.005, 0.011±0.002 | 0.006, 0.047-0.050, 0.934-0.938, 0.009-0.011 | PASS |
| A2.fake@0.15 | FakeSherbrooke (run labelled p=15%), split-matched point, within 2 std of poster range | 0.005±0.001, 0.047±0.004, 0.937±0.005, 0.011±0.002 | 0.006, 0.047-0.050, 0.934-0.938, 0.009-0.011 | PASS |
| A2.fake@0.20 | FakeSherbrooke (run labelled p=20%), split-matched point, within 2 std of poster range | 0.006±0.001, 0.048±0.006, 0.935±0.006, 0.011±0.002 | 0.006, 0.047-0.050, 0.934-0.938, 0.009-0.011 | PASS |
| B1.H | build_hamiltonian() is +Z (not -Z) | ['Z'] coeffs [1.0] | ['Z'] [1.0] | PASS |
| B1.ground | Ground state is \|1> with energy -1 | E0=-1.0, \|<1\|g>\|=1.0 | E0=-1, \|1> | PASS |
| B1.theta | Energy is +1 at theta=0 and -1 at theta=pi (optimum theta=pi) | E(0)=1.000000, E(pi)=-1.000000, theta*=3.141616 | E(0)=+1, E(pi)=-1, theta*=pi | PASS |
| B2.1q-gate | 1q gate error = depolarizing(0.01) then thermal relaxation (T1=100us, T2=80us, 50 ns); differs from depolarizing alone | \|SuperOp - dep∘thermal\|max=0.0e+00, \|SuperOp - dep\|max=6.2e-04, noisy gates=['h', 'rx', 'ry', 'sdg'] | 0, >0, ['h','rx','ry','sdg'] | PASS |
| B2.1q-applied | The transpiled 1q circuit keeps RX, so the gate noise is applied | {'rx': 1, 'measure': 1} | {'rx': 1, 'measure': 1} | PASS |
| B2.2q-gate | 2q model: ry/rz = depolarizing(0.005)+thermal (50 ns); cx = depolarizing(0.02)+thermal on both qubits (300 ns); differs from depolarizing alone | max diff ry/rz=0.0e+00, cx=0.0e+00, cx vs dep-only=7.3e-03; noisy gates=['cx', 'ry', 'rz'] | 0, 0, >0; ['cx','ry','rz'] | PASS |
| B2.2q-applied | The transpiled 2q circuit keeps CX and all 4 RY at both points, so gate noise is applied | native {'ry': 4, 'rz': 2, 'measure': 2, 'cx': 1}; split-matched {'ry': 4, 'measure': 2, 'rz': 1, 'cx': 1} | cx:1, ry:4 each. Of the 4 Rz, transpile drops the 2 just before measurement (diagonal) and any with angle ~0, and their noise is never applied | PASS |
| B2.readout | Readout error is symmetric [[1-p,p],[p,1-p]] on every qubit, both scripts; none at p=0 | P(1\|0)/P(0\|1): 0.05:0.05/0.05, 0.10:0.10/0.10, 0.15:0.15/0.15, 0.20:0.20/0.20 (1q; 2q identical) | p/p for each p | PASS |
| B2.gate-only-1q | 1q, readout_p=0: P(\|0>) from gate noise alone (sampled agrees with exact) | sampled 0.0057, exact 0.00550 | a small number; readout adds p(1-2ε) | PASS |
| B2.gate-only-2q | 2q, readout_p=0: P00+P11 from gate noise alone (sampled agrees with exact) | sampled 0.0262, exact 0.02576 | a small number; readout dominates | PASS |
| B2.readout-dominates | At every p in 5-20%, readout causes most (>50%) of the wrong-state probability | 1q: 5%:90.0%, 10%:94.7%, 15%:96.4%, 20%:97.3%; 2q: 5%:77.8%, 10%:86.9%, 15%:90.4%, 20%:92.2% | >50% | PASS |
| B3.degenerate | <01\|ZZ\|01> = <10\|ZZ\|10> = -1; <00\|ZZ\|00> = <11\|ZZ\|11> = +1 | {'00': 1.0, '01': -1.0, '10': -1.0, '11': 1.0} | {'00': 1, '01': -1, '10': -1, '11': 1} | PASS |
| B3.sum@0.20 | At p=20%, P01+P10 ≈ 0.675 (vs P10 alone ≈ 0.596), split-matched point | P01+P10=0.674, P10=0.597 | 0.675 vs 0.596 | PASS |
| B3.split-free | P01+P10 does not depend on how the optimum splits \|01>/\|10> (native vs split-matched, every p, within 3 SEM) | 5%: 0.883/0.888, 10%: 0.802/0.806, 15%: 0.736/0.733, 20%: 0.669/0.674 | equal | PASS |
| B4.signature-FakeManilaV2 | build_fake_simulator() (FakeManilaV2) takes no readout rate | parameters: [] | none | PASS |
| B4.same-model-FakeManilaV2 | Two builds of the FakeManilaV2 simulator carry the same noise model | True | True | PASS |
| B4.signature-FakeSherbrooke | build_fake_simulator() (FakeSherbrooke) takes no readout rate | parameters: [] | none | PASS |
| B4.same-model-FakeSherbrooke | Two builds of the FakeSherbrooke simulator carry the same noise model | True | True | PASS |
| B4.flat-1q | FakeManilaV2 P(\|0>) is the same in every p run (within 3 SEM of the pooled mean) | 0%:0.0156, 5%:0.0152, 10%:0.0142, 15%:0.0144, 20%:0.0146 | flat | PASS |
| B4.contrast-1q | Sanity contrast: the synthetic noisy P(\|0>) does move with p | 0.006, 0.053, 0.105, 0.155, 0.200 | rises by ~0.2 | PASS |
| B4.flat-2q | FakeSherbrooke bitstring probabilities are the same in every p run | 00:0.005/0.005/0.005/0.005/0.006; 01:0.049/0.050/0.048/0.047/0.048; 10:0.935/0.934/0.936/0.937/0.935; 11:0.011/0.011/0.011/0.011/0.011 | flat | PASS |
| B4.layout | transpile picks the same physical qubits every time | Manila [(3,)], Sherbrooke [(103, 104)] | one layout each | PASS |
| B4.readout≈1% | Simulated readout error of every qubit used is 'about 1%' (0.5%-1.5%) | Manila q3: 1.44%, Sherbrooke q103: 0.88%, Sherbrooke q104: 0.37% | 0.5%-1.5% | **FAIL** |
| B4.symmetric | AerSimulator.from_backend uses the symmetric average readout_error, not the asymmetric prep0/prep1 values | q3: sim 0.0144, props 0.0144, P(0\|1) 0.0204, P(1\|0) 0.0084; q103: sim 0.0088, props 0.0088, P(0\|1) 0.0088, P(1\|0) 0.0088; q104: sim 0.0037, props 0.0037, P(0\|1) 0.0039, P(1\|0) 0.0034 | sim = props readout_error, symmetric | PASS |
| B5.claimed-1q | Measured <Z> from noisy mean probabilities matches the claimed values within 2 std | -0.895±0.014, -0.791±0.019, -0.689±0.023, -0.600±0.025 | -0.894, -0.792, -0.695, -0.596 | PASS |
| B5.scaling-exact-1q | Exact noisy <Z>(p) = (1-2p)^1 x <Z>(p=0) | -0.8901, -0.7912, -0.6923, -0.5934 | -0.8901, -0.7912, -0.6923, -0.5934 | PASS |
| B5.scaling-sampled-1q | Sampled <Z>/(1-2p)^1 agrees with the p=0 value within 2.5 SEM at each p | -0.994±0.004, -0.988±0.005, -0.984±0.007, -1.001±0.009 | -0.9890 | PASS |
| B5.claimed-2q-matched | Measured <Z⊗Z> from noisy mean probabilities matches the claimed values within 2 std | -0.775±0.014, -0.611±0.018, -0.466±0.020, -0.348±0.021 | -0.772, -0.609, -0.472, -0.350 | PASS |
| B5.scaling-exact-2q-matched | Exact noisy <Z⊗Z>(p) = (1-2p)^2 x <Z⊗Z>(p=0) | -0.7749, -0.6122, -0.4687, -0.3444 | -0.7749, -0.6122, -0.4687, -0.3444 | PASS |
| B5.scaling-sampled-2q-matched | Sampled <Z⊗Z>/(1-2p)^2 agrees with the p=0 value within 2.5 SEM at each p | -0.957±0.004, -0.955±0.006, -0.952±0.009, -0.966±0.013 | -0.9566 | PASS |
| B5.claimed-2q-native | Measured <Z⊗Z> from noisy mean probabilities matches the claimed values within 2 std | -0.765±0.014, -0.604±0.018, -0.472±0.020, -0.337±0.021 | -0.772, -0.609, -0.472, -0.350 | PASS |
| B5.scaling-exact-2q-native | Exact noisy <Z⊗Z>(p) = (1-2p)^2 x <Z⊗Z>(p=0) | -0.7683, -0.6070, -0.4648, -0.3415 | -0.7683, -0.6070, -0.4648, -0.3415 | PASS |
| B5.scaling-sampled-2q-native | Sampled <Z⊗Z>/(1-2p)^2 agrees with the p=0 value within 2.5 SEM at each p | -0.945±0.004, -0.944±0.006, -0.963±0.009, -0.937±0.013 | -0.9485 | PASS |
| B5.corrected-1q | Corrected <Z> ≈ -0.99 (exact value rounds to -0.99; each sampled value within 2 SEM of [-0.995, -0.985]) | exact -0.9890; sampled -0.994, -0.988, -0.984, -1.001 | -0.99 | PASS |
| B5.corrected-2q-matched | Corrected <Z⊗Z> in -0.95 to -0.97 at the matched point (exact value inside; each sampled value within 2 SEM of the range) | exact -0.9566; sampled -0.957, -0.955, -0.952, -0.966 | -0.97 to -0.95 | PASS |
| B5.corrected-2q-native | Corrected <Z⊗Z> in -0.95 to -0.97 at the native point (exact value inside; each sampled value within 2 SEM of the range) | exact -0.9485; sampled -0.945, -0.944, -0.963, -0.937 | -0.97 to -0.95 | **FAIL** |
| B6.eps-decomp | ε from Aer density matrix equals the quantum_info value of dep∘thermal | Aer 0.005497; dep only 0.005000, thermal only 0.000500, combined 0.005497 | equal | PASS |
| B6.formula | P(read 0) = p + (1-2p)ε: exact model to 1e-12, sampled within 2.5 SEM at each p | 0%: 0.0057 vs 0.0055, 5%: 0.0525 vs 0.0549, 10%: 0.1048 vs 0.1044, 15%: 0.1555 vs 0.1538, 20%: 0.1998 vs 0.2033 | measured ≈ predicted | PASS |
| B6.eps-range | ε lies between 0.3% and 0.5% (exact model value) | ε = 0.5497% | 0.30%-0.50% | **FAIL** |
| B6.eps-range-sampled | Pooled sampled ε is compatible with 0.3%-0.5% (within 2 SEM) | ε̂ = 0.5423% ± 0.0486% | 0.30%-0.50% | PASS |
| B7.init | The code starts COBYLA at theta = 1.0 and ends at theta = pi | main(): theta_init=1.0; run_vqe default 1.0; theta*=3.1416 | 1.0 -> pi | PASS |
| B7.1.7 | 1.7 is the fixed 'single angle check' in main(), not the start or the optimum | main(): angle = 1.7; E(1.7) = cos(1.7) = -0.1288; nearest COBYLA iterate is 0.200 away | sanity-check angle only | PASS |
| DOC.readout | Docstring describes the readout error the function actually applies | default readout_p=0.2; applied rates [0.05, 0.1, 0.15, 0.2]; docstring says fixed 2%: False | docstring matches readout_p | PASS |
