## Check results by scipy version

| check | scipy 1.15.3 | scipy 1.16.2 |
|---|---|---|
| 1_hamiltonian_sign | PASS | PASS |
| 2a_noise_model_has_three_errors | PASS | PASS |
| 2b_docstring_matches_code_2q | FAIL | FAIL |
| 2c_decomposition_1q | INFO | INFO |
| 3a_ground_state_degenerate | PASS | PASS |
| 3b_which_ground_state | INFO | INFO |
| 4a_fake_builders_take_no_readout | PASS | PASS |
| 4c_manila_readout_about_1pct | PASS | PASS |
| 0_replica_matches_script | PASS | PASS |
| 4b_fake_bars_constant_across_readout | PASS | PASS |
| 5_energies | INFO | INFO |
| 6_reproduction_1q | PASS | PASS |
| 7a_10_dominates_noiseless | PASS | FAIL |
| 7b_depolarizing_largest_deviation | PASS | PASS |
| 7c_2q_correct_state_decreases_with_readout | PASS | PASS |
| 7d_1q_bitflip_increases_with_readout | PASS | PASS |

## Reproduction, 1 qubit (master seed 2026; identical under every scipy version)

Leakage = P(|0>) at the VQE-optimal angle, percent. *std* = the error bar (std over 20 repetitions of 1000 shots). *expected* = exact value for the hand-built model (density matrix + readout), 10^6-shot estimate for FakeManilaV2. *seed range* = 5th-95th percentile of the 20-repetition mean over 100 master seeds.

| Fig | readout | method | poster | audit | diff (pp) | std (pp) | within 1 std | expected | seed range (5-95%) | poster percentile in seed spread |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 5% | depolarizing (script noisy model) | 5.3 | 5.86 | +0.56 | 1.03 | yes | 5.49 | 5.28-5.75 | 8 |
| 2 | 10% | depolarizing (script noisy model) | 10.4 | 10.66 | +0.26 | 1.24 | yes | 10.44 | 10.04-10.82 | 37 |
| 3 | 15% | depolarizing (script noisy model) | 15.2 | 15.68 | +0.48 | 1.58 | yes | 15.38 | 14.99-15.81 | 21 |
| 4 | 20% | depolarizing (script noisy model) | 20.2 | 20.56 | +0.36 | 1.62 | yes | 20.33 | 19.88-20.80 | 31 |
| 1 | 5% | FakeManilaV2 | 1.5 | 1.43 | -0.07 | 0.32 | yes | 1.49 | 1.38-1.60 | 52 |
| 2 | 10% | FakeManilaV2 | 1.5 | 1.43 | -0.07 | 0.32 | yes | 1.49 | 1.38-1.60 | 52 |
| 3 | 15% | FakeManilaV2 | 1.4 | 1.43 | +0.03 | 0.32 | yes | 1.49 | 1.38-1.60 | 15 |
| 4 | 20% | FakeManilaV2 | 1.6 | 1.43 | -0.17 | 0.32 | yes | 1.49 | 1.38-1.60 | 93 |

## Check 2: decomposition of the 1-qubit leakage (percent into |0>)

Seeded sampling (mean ± std, 20×1000 shots) with the exact value in brackets.

| Fig | readout | readout_only | gates_only (dep+thermal) | depolarizing_only | thermal_only | all_three (script model) | readout share of exact leakage |
|---|---|---|---|---|---|---|---|
| 1 | 5% | 5.16 ± 0.59 [5.000] | 0.58 ± 0.24 [0.550] | 0.49 ± 0.24 [0.500] | 0.07 ± 0.07 [0.050] | 5.67 ± 0.64 [5.495] | 91.0% |
| 2 | 10% | 10.72 ± 0.90 [10.000] | 0.58 ± 0.24 [0.550] | 0.49 ± 0.24 [0.500] | 0.07 ± 0.07 [0.050] | 11.16 ± 0.96 [10.440] | 95.8% |
| 3 | 15% | 15.57 ± 1.26 [15.000] | 0.58 ± 0.24 [0.550] | 0.49 ± 0.24 [0.500] | 0.07 ± 0.07 [0.050] | 15.96 ± 1.31 [15.385] | 97.5% |
| 4 | 20% | 20.33 ± 1.60 [20.000] | 0.58 ± 0.24 [0.550] | 0.49 ± 0.24 [0.500] | 0.07 ± 0.07 [0.050] | 20.65 ± 1.65 [20.330] | 98.4% |

Exact identity: leak_all = r + (1 − 2r)·g, with g = gate-only leakage = 0.550%.

## Figures 5-8 (2 qubits), scipy 1.15.3: VQE lands on |10>

Exact at optimum: P(|01>)=0.0001, P(|10>)=0.9999; E=-0.999999999.

| Fig | readout | method | P(\|10>) | P(\|01>) | P(\|01>)+P(\|10>) | P(\|00>) | P(\|11>) |
|---|---|---|---|---|---|---|---|
| 5 | 5% | exact | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 |
| 5 | 5% | ideal sampling | 1.000 ± 0.000 | 0.000 ± 0.000 | 1.000 ± 0.000 | 0.000 | 0.000 |
| 5 | 5% | depolarizing (script model) | 0.871 ± 0.006 | 0.011 ± 0.002 | 0.882 ± 0.007 | 0.061 | 0.057 |
| 5 | 5% | FakeSherbrooke | 0.982 ± 0.003 | 0.001 ± 0.001 | 0.984 ± 0.003 | 0.006 | 0.010 |
| 6 | 10% | exact | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 |
| 6 | 10% | ideal sampling | 1.000 ± 0.000 | 0.000 ± 0.000 | 1.000 ± 0.000 | 0.000 | 0.000 |
| 6 | 10% | depolarizing (script model) | 0.784 ± 0.007 | 0.019 ± 0.003 | 0.803 ± 0.007 | 0.101 | 0.096 |
| 6 | 10% | FakeSherbrooke | 0.982 ± 0.003 | 0.001 ± 0.001 | 0.984 ± 0.003 | 0.006 | 0.010 |
| 7 | 15% | exact | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 |
| 7 | 15% | ideal sampling | 1.000 ± 0.000 | 0.000 ± 0.000 | 1.000 ± 0.000 | 0.000 | 0.000 |
| 7 | 15% | depolarizing (script model) | 0.699 ± 0.008 | 0.032 ± 0.003 | 0.731 ± 0.007 | 0.136 | 0.132 |
| 7 | 15% | FakeSherbrooke | 0.982 ± 0.003 | 0.001 ± 0.001 | 0.984 ± 0.003 | 0.006 | 0.010 |
| 8 | 20% | exact | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 |
| 8 | 20% | ideal sampling | 1.000 ± 0.000 | 0.000 ± 0.000 | 1.000 ± 0.000 | 0.000 | 0.000 |
| 8 | 20% | depolarizing (script model) | 0.621 ± 0.011 | 0.049 ± 0.005 | 0.671 ± 0.011 | 0.167 | 0.162 |
| 8 | 20% | FakeSherbrooke | 0.982 ± 0.003 | 0.001 ± 0.001 | 0.984 ± 0.003 | 0.006 | 0.010 |

2-qubit decomposition of the script model (mean of 20×2000 shots):

| Fig | readout | variant | P(\|10>) | P(\|01>)+P(\|10>) | ⟨H⟩ |
|---|---|---|---|---|---|
| 5 | 5% | readout_only | 0.903 | 0.905 | -0.8109 |
| 5 | 5% | gates_only | 0.966 | 0.974 | -0.9470 |
| 5 | 5% | all_three (script model) | 0.874 | 0.884 | -0.7674 |
| 6 | 10% | readout_only | 0.811 | 0.821 | -0.6423 |
| 6 | 10% | gates_only | 0.966 | 0.974 | -0.9470 |
| 6 | 10% | all_three (script model) | 0.786 | 0.804 | -0.6072 |
| 7 | 15% | readout_only | 0.723 | 0.744 | -0.4889 |
| 7 | 15% | gates_only | 0.966 | 0.974 | -0.9470 |
| 7 | 15% | all_three (script model) | 0.701 | 0.731 | -0.4620 |
| 8 | 20% | readout_only | 0.641 | 0.682 | -0.3641 |
| 8 | 20% | gates_only | 0.966 | 0.974 | -0.9470 |
| 8 | 20% | all_three (script model) | 0.624 | 0.672 | -0.3442 |

## Figures 5-8 (2 qubits), scipy 1.16.2: VQE lands on superposition

Exact at optimum: P(|01>)=0.5000, P(|10>)=0.5000; E=-0.999999997.

| Fig | readout | method | P(\|10>) | P(\|01>) | P(\|01>)+P(\|10>) | P(\|00>) | P(\|11>) |
|---|---|---|---|---|---|---|---|
| 5 | 5% | exact | 0.500 | 0.500 | 1.000 | 0.000 | 0.000 |
| 5 | 5% | ideal sampling | 0.499 ± 0.010 | 0.501 ± 0.010 | 1.000 ± 0.000 | 0.000 | 0.000 |
| 5 | 5% | depolarizing (script model) | 0.441 ± 0.009 | 0.444 ± 0.009 | 0.884 ± 0.008 | 0.059 | 0.057 |
| 5 | 5% | FakeSherbrooke | 0.492 ± 0.010 | 0.492 ± 0.011 | 0.983 ± 0.003 | 0.008 | 0.008 |
| 6 | 10% | exact | 0.500 | 0.500 | 1.000 | 0.000 | 0.000 |
| 6 | 10% | ideal sampling | 0.499 ± 0.010 | 0.501 ± 0.010 | 1.000 ± 0.000 | 0.000 | 0.000 |
| 6 | 10% | depolarizing (script model) | 0.402 ± 0.008 | 0.404 ± 0.009 | 0.805 ± 0.008 | 0.099 | 0.096 |
| 6 | 10% | FakeSherbrooke | 0.492 ± 0.010 | 0.492 ± 0.011 | 0.983 ± 0.003 | 0.008 | 0.008 |
| 7 | 15% | exact | 0.500 | 0.500 | 1.000 | 0.000 | 0.000 |
| 7 | 15% | ideal sampling | 0.499 ± 0.010 | 0.501 ± 0.010 | 1.000 ± 0.000 | 0.000 | 0.000 |
| 7 | 15% | depolarizing (script model) | 0.366 ± 0.008 | 0.369 ± 0.009 | 0.734 ± 0.009 | 0.133 | 0.132 |
| 7 | 15% | FakeSherbrooke | 0.492 ± 0.010 | 0.492 ± 0.011 | 0.983 ± 0.003 | 0.008 | 0.008 |
| 8 | 20% | exact | 0.500 | 0.500 | 1.000 | 0.000 | 0.000 |
| 8 | 20% | ideal sampling | 0.499 ± 0.010 | 0.501 ± 0.010 | 1.000 ± 0.000 | 0.000 | 0.000 |
| 8 | 20% | depolarizing (script model) | 0.336 ± 0.010 | 0.339 ± 0.009 | 0.674 ± 0.010 | 0.163 | 0.162 |
| 8 | 20% | FakeSherbrooke | 0.492 ± 0.010 | 0.492 ± 0.011 | 0.983 ± 0.003 | 0.008 | 0.008 |

2-qubit decomposition of the script model (mean of 20×2000 shots):

| Fig | readout | variant | P(\|10>) | P(\|01>)+P(\|10>) | ⟨H⟩ |
|---|---|---|---|---|---|
| 5 | 5% | readout_only | 0.452 | 0.906 | -0.8116 |
| 5 | 5% | gates_only | 0.486 | 0.974 | -0.9484 |
| 5 | 5% | all_three (script model) | 0.442 | 0.885 | -0.7695 |
| 6 | 10% | readout_only | 0.410 | 0.822 | -0.6431 |
| 6 | 10% | gates_only | 0.486 | 0.974 | -0.9484 |
| 6 | 10% | all_three (script model) | 0.402 | 0.805 | -0.6095 |
| 7 | 15% | readout_only | 0.372 | 0.745 | -0.4890 |
| 7 | 15% | gates_only | 0.486 | 0.974 | -0.9484 |
| 7 | 15% | all_three (script model) | 0.365 | 0.732 | -0.4633 |
| 8 | 20% | readout_only | 0.339 | 0.679 | -0.3571 |
| 8 | 20% | gates_only | 0.486 | 0.974 | -0.9484 |
| 8 | 20% | all_three (script model) | 0.334 | 0.668 | -0.3369 |

## Check 5: energies ⟨H⟩ (mean ± std over 20 repetitions)

### 1 qubit, H = Z (ground energy −1)

| Fig | readout | exact | ideal | depolarizing (script model) | FakeManilaV2 |
|---|---|---|---|---|---|
| 1 | 5% | -1.000000 | -1.0000 ± 0.0000 | -0.8828 ± 0.0205 | -0.9714 ± 0.0064 |
| 2 | 10% | -1.000000 | -1.0000 ± 0.0000 | -0.7867 ± 0.0247 | -0.9714 ± 0.0064 |
| 3 | 15% | -1.000000 | -1.0000 ± 0.0000 | -0.6863 ± 0.0316 | -0.9714 ± 0.0064 |
| 4 | 20% | -1.000000 | -1.0000 ± 0.0000 | -0.5888 ± 0.0324 | -0.9714 ± 0.0064 |

### 2 qubits, H = Z⊗Z (ground energy −1), scipy 1.15.3

| Fig | readout | exact | ideal | depolarizing (script model) | FakeSherbrooke |
|---|---|---|---|---|---|
| 5 | 5% | -1.000000 | -1.0000 ± 0.0000 | -0.7638 ± 0.0133 | -0.9676 ± 0.0066 |
| 6 | 10% | -1.000000 | -1.0000 ± 0.0000 | -0.6061 ± 0.0134 | -0.9676 ± 0.0066 |
| 7 | 15% | -1.000000 | -1.0000 ± 0.0000 | -0.4627 ± 0.0147 | -0.9676 ± 0.0066 |
| 8 | 20% | -1.000000 | -1.0000 ± 0.0000 | -0.3413 ± 0.0213 | -0.9676 ± 0.0066 |

### 2 qubits, H = Z⊗Z (ground energy −1), scipy 1.16.2

| Fig | readout | exact | ideal | depolarizing (script model) | FakeSherbrooke |
|---|---|---|---|---|---|
| 5 | 5% | -1.000000 | -1.0000 ± 0.0000 | -0.7684 ± 0.0162 | -0.9667 ± 0.0059 |
| 6 | 10% | -1.000000 | -1.0000 ± 0.0000 | -0.6108 ± 0.0160 | -0.9667 ± 0.0059 |
| 7 | 15% | -1.000000 | -1.0000 ± 0.0000 | -0.4689 ± 0.0185 | -0.9667 ± 0.0059 |
| 8 | 20% | -1.000000 | -1.0000 ± 0.0000 | -0.3486 ± 0.0193 | -0.9667 ± 0.0059 |

## Check 4: calibrated readout error of the qubits actually used

| backend | physical qubit | readout_error | P(1\|0) | P(0\|1) | matrix Aer uses |
|---|---|---|---|---|---|
| FakeManilaV2 | 3 | 1.44% | 0.84% | 2.04% | [[0.9856, 0.014399999999999968], [0.014399999999999968, 0.9856]] |
| FakeSherbrooke | 123 | 0.78% | 0.54% | 1.03% | [[0.9921875, 0.0078125], [0.0078125, 0.9921875]] |
| FakeSherbrooke | 124 | 0.42% | 0.44% | 0.39% | [[0.995849609375, 0.004150390625], [0.004150390625, 0.995849609375]] |

All FakeManilaV2 qubits: q0 3.53%, q1 2.19%, q2 9.64%, q3 1.44%, q4 1.86%
