#!/usr/bin/env python3
"""Rerun the poster experiments and check the claims made about them.

Poster: "Noise Induced Errors in Variational Quantum Eigensolvers"
(University of Scranton, Celebration of Student Scholars, 2026-05-06).

The poster's figures came from ``vqe/vqe_1q_z_noise.py`` (H = Z, FakeManilaV2)
and ``vqe/vqe_2q_zz_noise.py`` (H = Z⊗Z, FakeSherbrooke). This script imports
those modules and calls their own functions (``run_vqe``,
``build_*_simulator``, ``build_histogram_data``, ...). It does not change how
they compute anything. Every claim is checked by code, and the result of each
check is recorded as PASS or FAIL rather than raised, so one failing claim
does not hide the others.

Protocol (as on the poster): COBYLA minimises the noiseless energy; the
optimal circuit is then sampled 20 repetitions x 1000 shots (1 qubit) or
20 x 2000 shots (2 qubits) on four conditions (exact statevector, ideal
sampling, ``build_noisy_simulator(readout_p)``, fake backend) at readout
error p = 5, 10, 15, 20 %. p = 0 is added to isolate gate noise.

Besides the sampled runs, the noisy simulator's distribution is also computed
exactly (density matrix with the script's own noise model, then the readout
confusion matrix), so the structural claims are not limited by shot noise.

Run from the repo root:

    python vqe/verify_poster.py                  # prints every check
    python vqe/verify_poster.py --json out.json  # also dumps all numbers
    python vqe/verify_poster.py --strict         # exit 1 if any check fails
"""

from __future__ import annotations

import argparse
import inspect
import json
import math
import re
import sys
from pathlib import Path

import matplotlib

# The experiment scripts import pyplot at module scope; stay headless.
matplotlib.use("Agg")

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np  # noqa: E402
from qiskit import QuantumCircuit, transpile  # noqa: E402
from qiskit.quantum_info import (  # noqa: E402
    DensityMatrix,
    Operator,
    SparsePauliOp,
    Statevector,
    SuperOp,
)
from qiskit_aer import AerSimulator  # noqa: E402
from qiskit_aer.noise import (  # noqa: E402
    depolarizing_error,
    thermal_relaxation_error,
)
from qiskit_ibm_runtime.fake_provider import FakeManilaV2, FakeSherbrooke  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

from vqe import vqe_1q_z_noise as m1  # noqa: E402
from vqe import vqe_2q_zz_noise as m2  # noqa: E402

P_POSTER = [0.05, 0.10, 0.15, 0.20]
P_ALL = [0.0] + P_POSTER
N_REPS = 20
SHOTS_1Q = 1000  # fixed inside vqe_1q_z_noise.build_histogram_data
SHOTS_2Q = 2000  # default of vqe_2q_zz_noise.build_histogram_data
BITS = m2.BITSTRINGS  # ["00", "01", "10", "11"], Qiskit order: "q1 q0"

# --- Poster values (Section A of the verification brief) -------------------
POSTER_1Q_NOISY_P0 = {0.05: (0.053, 0.005), 0.10: (0.104, 0.010),
                      0.15: (0.152, 0.013), 0.20: (0.202, 0.012)}
POSTER_1Q_FAKE_P0 = {0.05: 0.015, 0.10: 0.015, 0.15: 0.014, 0.20: 0.016}
POSTER_2Q_NOISY = {
    0.05: {"00": 0.058, "01": 0.053, "10": 0.833, "11": 0.056},
    0.10: {"00": 0.100, "01": 0.056, "10": 0.748, "11": 0.095},
    0.15: {"00": 0.134, "01": 0.064, "10": 0.672, "11": 0.130},
    0.20: {"00": 0.164, "01": 0.079, "10": 0.596, "11": 0.161},
}
POSTER_2Q_EXACT = {"00": 0.0, "01": 0.048, "10": 0.952, "11": 0.0}
POSTER_2Q_FAKE_RANGE = {"00": (0.006, 0.006), "01": (0.047, 0.050),
                        "10": (0.934, 0.938), "11": (0.009, 0.011)}
CLAIM_Z_1Q = {0.05: -0.894, 0.10: -0.792, 0.15: -0.695, 0.20: -0.596}
CLAIM_ZZ_2Q = {0.05: -0.772, 0.10: -0.609, 0.15: -0.472, 0.20: -0.350}

CHECKS: list[dict] = []


def check(cid, item, desc, passed, measured, expected):
    passed = bool(passed)
    CHECKS.append(dict(id=cid, item=item, desc=desc, passed=passed,
                       measured=str(measured), expected=str(expected)))
    print(f"  [{'PASS' if passed else 'FAIL'}] {cid}: {desc}\n"
          f"         measured: {measured}\n         expected: {expected}")
    return passed


def within(value, target, tol):
    return abs(value - target) <= tol


def fmt(x, nd=4):
    return f"{x:.{nd}f}"


# =============================================================================
# Exact (shot-free) prediction for the scripts' noisy simulators
# =============================================================================


def exact_noisy_probs(compiled, gate_noise_model, readout_p, n_qubits):
    """Distribution the noisy simulator samples from, without shot noise.

    Gate noise: Aer density-matrix run of the *same transpiled circuit* with
    the script's noise model built at readout_p = 0. Readout: the symmetric
    confusion matrix [[1-p, p], [p, 1-p]] applied to each qubit, which is the
    matrix check B2 asserts the script attaches.
    """
    qc = compiled.remove_final_measurements(inplace=False)
    qc.save_probabilities()
    sim = AerSimulator(method="density_matrix", noise_model=gate_noise_model)
    probs = np.asarray(sim.run(qc).result().data()["probabilities"])
    m = np.array([[1 - readout_p, readout_p], [readout_p, 1 - readout_p]])
    conf = m
    for _ in range(n_qubits - 1):
        conf = np.kron(conf, m)  # symmetric per qubit, order is irrelevant
    out = conf @ probs  # conf[i, j] = P(read i | true j)
    return {format(i, f"0{n_qubits}b"): float(out[i]) for i in range(2**n_qubits)}


def circuit_1q(angle):
    """The circuit vqe_1q_z_noise.build_histogram_data samples."""
    qc = QuantumCircuit(1, 1)
    qc.rx(angle, 0)
    qc.measure(0, 0)
    return qc


def circuit_2q(x):
    """The circuit vqe_2q_zz_noise._sampled_probs samples."""
    t0, t1, t2, t3, p0, p1, p2, p3 = x
    qc = QuantumCircuit(2, 2)
    qc.ry(t0, 0)
    qc.rz(p0, 0)
    qc.ry(t1, 1)
    qc.rz(p1, 1)
    qc.cx(0, 1)
    qc.ry(t2, 0)
    qc.rz(p2, 0)
    qc.ry(t3, 1)
    qc.rz(p3, 1)
    qc.measure([0, 1], [0, 1])
    return qc


def default_error(noise_model, gate):
    # NoiseModel has no public getter for an all-qubit error.
    return noise_model._default_quantum_errors[gate]


def readout_matrix(noise_model):
    err = noise_model._default_readout_error
    return None if err is None else np.asarray(err.probabilities)


def physical_qubits(compiled):
    return list(compiled.layout.final_index_layout())


# =============================================================================
# 1 qubit: H = Z
# =============================================================================


def run_1q(seed):
    print("\n=== 1 qubit: vqe_1q_z_noise (H = Z, FakeManilaV2) ===")
    ansatz = m1.build_ansatz()
    ham = m1.build_hamiltonian()
    theta_init = inspect.signature(m1.run_vqe).parameters["theta_init"].default
    theta, energy, history = m1.run_vqe(ansatz, ham, theta_init=theta_init)
    print(f"  COBYLA: theta* = {theta:.6f}, E* = {energy:.9f}, "
          f"{len(history)} evaluations from theta_init = {theta_init}")

    ideal = m1.build_ideal_simulator()
    fake = m1.build_fake_simulator()
    data = {}
    for k, p in enumerate(P_ALL):
        noisy = m1.build_noisy_simulator(p)
        d = m1.build_histogram_data(theta, ideal, noisy, fake, ansatz, ham,
                                    seed=seed + k)
        assert d.n_shots == SHOTS_1Q and d.n_repetitions == N_REPS
        data[p] = d
        print(f"  p={p:.2f}: exact P1={d.p1_exact:.4f}  ideal P1={d.p1_ideal_mean:.4f}"
              f"  noisy P0={d.p0_noisy_mean:.4f}±{d.p0_noisy_std:.4f}"
              f"  fake P0={d.p0_fake_mean:.4f}±{d.p0_fake_std:.4f}")

    # Exact noisy predictions from the script's own noise model.
    gate_nm = m1.build_noisy_simulator(0.0).options.noise_model
    compiled_noisy = transpile(circuit_1q(theta), m1.build_noisy_simulator(0.0))
    exact = {p: exact_noisy_probs(compiled_noisy, gate_nm, p, 1) for p in P_ALL}
    return dict(theta=theta, energy=energy, history=history,
                theta_init=theta_init, data=data, exact=exact,
                compiled_noisy=compiled_noisy, ansatz=ansatz, ham=ham)


# =============================================================================
# 2 qubits: H = Z⊗Z
# =============================================================================


def split_matched_point(x_native, ansatz, plist, target_p10):
    """A point on the degenerate ground manifold with P(10) = target_p10.

    The poster's exact split (P01, P10) = (0.048, 0.952) cannot be reproduced
    from the script's own COBYLA run (see check A2.exact-split), and the noisy
    P01 and P10 depend on that split. To test the poster's per-bitstring noisy
    numbers anyway, this point is found by COBYLA on
    <Z⊗Z> + 10 (P10 - target)^2 starting from the script's own optimum, using
    the script's exact_expectation and _exact_probs. Gate noise depends on
    the angles and on which gates survive transpile, so this point is not a
    copy of the poster's circuit: check B2.2q-applied reports its gates and
    B5 reports both points.
    """

    def obj(x):
        e = m2.exact_expectation(x, ansatz, plist)
        p10 = m2._exact_probs(x, ansatz, plist)["10"]
        return e + 10.0 * (p10 - target_p10) ** 2

    res = minimize(obj, x_native, method="COBYLA",
                   options={"maxiter": 4000, "rhobeg": 0.1, "tol": 1e-10})
    return res.x


def run_2q(seed):
    print("\n=== 2 qubits: vqe_2q_zz_noise (H = Z⊗Z, FakeSherbrooke) ===")
    ansatz, plist = m2.build_ansatz()
    # Same initial point as vqe_2q_zz_noise.main().
    x0 = np.random.default_rng(42).uniform(0.1, 0.5, size=8)
    x_nat, e_nat, history = m2.run_vqe(ansatz, plist, x0)
    exact_nat = m2._exact_probs(x_nat, ansatz, plist)
    print(f"  COBYLA: E* = {e_nat:.9f} after {len(history)} evaluations; exact "
          + ", ".join(f"P{b}={float(exact_nat[b]):.4f}" for b in BITS))

    x_match = split_matched_point(x_nat, ansatz, plist, POSTER_2Q_EXACT["10"])
    e_match = m2.exact_expectation(x_match, ansatz, plist)
    exact_match = m2._exact_probs(x_match, ansatz, plist)
    print(f"  split-matched point: E = {e_match:.9f}; exact "
          + ", ".join(f"P{b}={float(exact_match[b]):.4f}" for b in BITS))

    ideal = m2.build_ideal_simulator()
    fake = m2.build_fake_simulator()
    gate_nm = m2.build_noisy_simulator(0.0).options.noise_model
    points = {}
    for label, x, off in (("native", x_nat, 100), ("matched", x_match, 200)):
        data, exact = {}, {}
        compiled_noisy = transpile(circuit_2q(x), m2.build_noisy_simulator(0.0))
        for k, p in enumerate(P_ALL):
            noisy = m2.build_noisy_simulator(p)
            d = m2.build_histogram_data(x, ideal, noisy, fake, ansatz, plist,
                                        seed=seed + off + k)
            assert d.n_shots == SHOTS_2Q and d.n_reps == N_REPS
            data[p] = d
            exact[p] = exact_noisy_probs(compiled_noisy, gate_nm, p, 2)
            print(f"  [{label}] p={p:.2f}: noisy "
                  + ", ".join(f"{b}={d.p_noisy_mean[b]:.3f}" for b in BITS)
                  + " | fake "
                  + ", ".join(f"{b}={d.p_fake_mean[b]:.3f}" for b in BITS))
        points[label] = dict(x=x, data=data, exact=exact,
                             compiled_noisy=compiled_noisy)
    return dict(x_native=x_nat, e_native=e_nat, exact_native=exact_nat,
                x_matched=x_match, e_matched=e_match, exact_matched=exact_match,
                history=history, points=points, ansatz=ansatz, plist=plist)


# =============================================================================
# Section A: poster numbers
# =============================================================================


def checks_A1(r):
    print("\n--- A1: 1-qubit poster numbers ---")
    check("A1.opt", "A1", "COBYLA optimum theta* = pi, E* = -1",
          within(r["theta"], math.pi, 1e-3) and within(r["energy"], -1, 1e-6),
          f"theta*={r['theta']:.6f}, E*={r['energy']:.9f}",
          f"theta*={math.pi:.6f}, E*=-1")
    d0 = r["data"][P_POSTER[0]]
    check("A1.exact", "A1", "Exact P(|1>) = 1.000",
          round(d0.p1_exact, 3) == 1.0, fmt(d0.p1_exact, 6), "1.000")
    ideal = [r["data"][p].p1_ideal_mean for p in P_POSTER]
    check("A1.ideal", "A1", "Ideal sampled P(|1>) = 1.000 at every p",
          all(round(v, 3) == 1.0 for v in ideal),
          ", ".join(fmt(v, 4) for v in ideal), "1.000")
    for p in P_POSTER:
        d = r["data"][p]
        pv, ps = POSTER_1Q_NOISY_P0[p]
        check(f"A1.noisy@{p:.2f}", "A1",
              f"Noisy P(|0>) at p={p:.0%} within 2 std of poster",
              within(d.p0_noisy_mean, pv, 2 * d.p0_noisy_std),
              f"{d.p0_noisy_mean:.4f} ± {d.p0_noisy_std:.4f}",
              f"{pv:.3f} ± {ps:.3f}")
    for p in P_POSTER:
        d = r["data"][p]
        pv = POSTER_1Q_FAKE_P0[p]
        check(f"A1.fake@{p:.2f}", "A1",
              f"FakeManilaV2 P(|0>) (run labelled p={p:.0%}) within 2 std of poster",
              within(d.p0_fake_mean, pv, 2 * d.p0_fake_std),
              f"{d.p0_fake_mean:.4f} ± {d.p0_fake_std:.4f}", f"{pv:.3f}")


def checks_A2(r):
    print("\n--- A2: 2-qubit poster numbers ---")
    en = r["exact_native"]
    check("A2.opt", "A2", "COBYLA reaches the ground energy -1",
          within(r["e_native"], -1, 1e-6), f"{r['e_native']:.9f}", "-1")
    check("A2.exact-parity", "A2", "Exact P00 = P11 = 0 at the optimum",
          en["00"] < 5e-4 and en["11"] < 5e-4,
          f"P00={float(en['00']):.2e}, P11={float(en['11']):.2e}", "0, 0")
    check("A2.exact-split", "A2",
          "Exact (P01, P10) = (0.048, 0.952) reproduced by the script's own COBYLA run",
          within(en["01"], 0.048, 5e-4) and within(en["10"], 0.952, 5e-4),
          f"P01={float(en['01']):.4f}, P10={float(en['10']):.4f}",
          "P01=0.048, P10=0.952")
    em = r["exact_matched"]
    check("A2.matched-point", "A2",
          "Split-matched point is a ground state with the poster's split",
          within(r["e_matched"], -1, 1e-4) and within(em["10"], 0.952, 2e-3),
          f"E={r['e_matched']:.6f}, P01={float(em['01']):.4f}, P10={float(em['10']):.4f}",
          "E=-1, P01=0.048, P10=0.952")

    # Per-bitstring noisy values: only meaningful at the poster's split.
    for p in P_POSTER:
        d = r["points"]["matched"]["data"][p]
        ok = all(within(d.p_noisy_mean[b], POSTER_2Q_NOISY[p][b],
                        2 * d.p_noisy_std[b]) for b in BITS)
        check(f"A2.noisy@{p:.2f}", "A2",
              f"Noisy (P00,P01,P10,P11) at p={p:.0%}, split-matched point, "
              "each within 2 std of poster",
              ok,
              ", ".join(f"{d.p_noisy_mean[b]:.3f}±{d.p_noisy_std[b]:.3f}" for b in BITS),
              ", ".join(f"{POSTER_2Q_NOISY[p][b]:.3f}" for b in BITS))
    # Split-independent values at the script's own optimum.
    for p in P_POSTER:
        d = r["points"]["native"]["data"][p]
        s = d.p_noisy_mean["01"] + d.p_noisy_mean["10"]
        s_std = math.sqrt(s * (1 - s) / SHOTS_2Q)
        ps = POSTER_2Q_NOISY[p]["01"] + POSTER_2Q_NOISY[p]["10"]
        ok = (within(d.p_noisy_mean["00"], POSTER_2Q_NOISY[p]["00"], 2 * d.p_noisy_std["00"])
              and within(d.p_noisy_mean["11"], POSTER_2Q_NOISY[p]["11"], 2 * d.p_noisy_std["11"])
              and within(s, ps, 2 * s_std))
        check(f"A2.native@{p:.2f}", "A2",
              f"At the script's own optimum, p={p:.0%}: P00, P11 and P01+P10 "
              "within 2 std of poster",
              ok,
              f"P00={d.p_noisy_mean['00']:.3f}, P11={d.p_noisy_mean['11']:.3f}, "
              f"P01+P10={s:.3f} (P01={d.p_noisy_mean['01']:.3f}, "
              f"P10={d.p_noisy_mean['10']:.3f})",
              f"P00={POSTER_2Q_NOISY[p]['00']:.3f}, P11={POSTER_2Q_NOISY[p]['11']:.3f}, "
              f"P01+P10={ps:.3f}")
    for p in P_POSTER:
        d = r["points"]["matched"]["data"][p]
        ok = all(POSTER_2Q_FAKE_RANGE[b][0] - 2 * d.p_fake_std[b]
                 <= d.p_fake_mean[b]
                 <= POSTER_2Q_FAKE_RANGE[b][1] + 2 * d.p_fake_std[b] for b in BITS)
        check(f"A2.fake@{p:.2f}", "A2",
              f"FakeSherbrooke (run labelled p={p:.0%}), split-matched point, "
              "within 2 std of poster range",
              ok,
              ", ".join(f"{d.p_fake_mean[b]:.3f}±{d.p_fake_std[b]:.3f}" for b in BITS),
              ", ".join(f"{lo:.3f}-{hi:.3f}" if lo != hi else f"{lo:.3f}"
                        for lo, hi in (POSTER_2Q_FAKE_RANGE[b] for b in BITS)))


# =============================================================================
# Section B: corrections
# =============================================================================


def checks_B1(r1):
    print("\n--- B1: sign of the 1-qubit Hamiltonian ---")
    ham = m1.build_hamiltonian()
    check("B1.H", "B1", "build_hamiltonian() is +Z (not -Z)",
          ham == SparsePauliOp("Z") and ham != SparsePauliOp("Z", coeffs=[-1]),
          f"{ham.paulis.to_labels()} coeffs {ham.coeffs.real.tolist()}", "['Z'] [1.0]")
    evals, evecs = np.linalg.eigh(ham.to_matrix())
    ground = evecs[:, int(np.argmin(evals))]
    check("B1.ground", "B1", "Ground state is |1> with energy -1",
          within(evals.min(), -1, 1e-12) and abs(abs(ground[1]) - 1) < 1e-12,
          f"E0={evals.min():.1f}, |<1|g>|={abs(ground[1]):.1f}", "E0=-1, |1>")
    e0 = m1.exact_expectation(0.0, r1["ansatz"], ham)
    epi = m1.exact_expectation(math.pi, r1["ansatz"], ham)
    check("B1.theta", "B1",
          "Energy is +1 at theta=0 and -1 at theta=pi (optimum theta=pi)",
          within(e0, 1, 1e-9) and within(epi, -1, 1e-9)
          and within(r1["theta"], math.pi, 1e-3),
          f"E(0)={e0:.6f}, E(pi)={epi:.6f}, theta*={r1['theta']:.6f}",
          "E(0)=+1, E(pi)=-1, theta*=pi")


def compare_channel(err, reference):
    return float(np.max(np.abs(SuperOp(err.to_quantumchannel()).data
                               - SuperOp(reference.to_quantumchannel()).data)))


def checks_B2(r1, r2):
    print("\n--- B2: what the 'noisy' simulator contains ---")
    t1, t2 = 100e-6, 80e-6
    # 1 qubit
    nm1 = m1.build_noisy_simulator(0.10).options.noise_model
    err = default_error(nm1, "rx")
    ref = depolarizing_error(0.01, 1).compose(thermal_relaxation_error(t1, t2, 50e-9))
    dep_only = depolarizing_error(0.01, 1)
    d_ref, d_dep = compare_channel(err, ref), compare_channel(err, dep_only)
    check("B2.1q-gate", "B2",
          "1q gate error = depolarizing(0.01) then thermal relaxation "
          "(T1=100us, T2=80us, 50 ns); differs from depolarizing alone",
          d_ref < 1e-12 and d_dep > 1e-5 and
          set(nm1._default_quantum_errors) == {"rx", "ry", "h", "sdg"},
          f"|SuperOp - dep∘thermal|max={d_ref:.1e}, |SuperOp - dep|max={d_dep:.1e}, "
          f"noisy gates={sorted(nm1._default_quantum_errors)}",
          "0, >0, ['h','rx','ry','sdg']")
    ops = dict(r1["compiled_noisy"].count_ops())
    check("B2.1q-applied", "B2",
          "The transpiled 1q circuit keeps RX, so the gate noise is applied",
          ops.get("rx", 0) == 1, str(ops), "{'rx': 1, 'measure': 1}")
    # 2 qubit
    nm2 = m2.build_noisy_simulator(0.10).options.noise_model
    ref1 = depolarizing_error(0.005, 1).compose(thermal_relaxation_error(t1, t2, 50e-9))
    th2 = thermal_relaxation_error(t1, t2, 300e-9)
    ref2 = depolarizing_error(0.02, 2).compose(th2.expand(th2))
    d1 = max(compare_channel(default_error(nm2, g), ref1) for g in ("ry", "rz"))
    d2 = compare_channel(default_error(nm2, "cx"), ref2)
    d2dep = compare_channel(default_error(nm2, "cx"), depolarizing_error(0.02, 2))
    check("B2.2q-gate", "B2",
          "2q model: ry/rz = depolarizing(0.005)+thermal (50 ns); "
          "cx = depolarizing(0.02)+thermal on both qubits (300 ns); differs from "
          "depolarizing alone",
          d1 < 1e-12 and d2 < 1e-12 and d2dep > 1e-5
          and set(nm2._default_quantum_errors) == {"ry", "rz", "cx"},
          f"max diff ry/rz={d1:.1e}, cx={d2:.1e}, cx vs dep-only={d2dep:.1e}; "
          f"noisy gates={sorted(nm2._default_quantum_errors)}",
          "0, 0, >0; ['cx','ry','rz']")
    # Which noisy gates survive transpile (the noise only acts on those).
    ops_n = dict(r2["points"]["native"]["compiled_noisy"].count_ops())
    ops_m = dict(r2["points"]["matched"]["compiled_noisy"].count_ops())
    check("B2.2q-applied", "B2",
          "The transpiled 2q circuit keeps CX and all 4 RY at both points, so gate "
          "noise is applied",
          all(o.get("cx") == 1 and o.get("ry") == 4 for o in (ops_n, ops_m)),
          f"native {ops_n}; split-matched {ops_m}",
          "cx:1, ry:4 each. Of the 4 Rz, transpile drops the 2 just before "
          "measurement (diagonal) and any with angle ~0, and their noise is never applied")
    # Readout matrices
    ok, seen = True, []
    for mod in (m1, m2):
        for p in P_POSTER:
            mat = readout_matrix(mod.build_noisy_simulator(p).options.noise_model)
            ok &= mat is not None and np.allclose(mat, [[1 - p, p], [p, 1 - p]])
            seen.append(f"{p:.2f}:{mat[0, 1]:.2f}/{mat[1, 0]:.2f}")
        ok &= readout_matrix(mod.build_noisy_simulator(0.0).options.noise_model) is None
    check("B2.readout", "B2",
          "Readout error is symmetric [[1-p,p],[p,1-p]] on every qubit, both scripts; "
          "none at p=0",
          ok, "P(1|0)/P(0|1): " + ", ".join(seen[:4]) + " (1q; 2q identical)",
          "p/p for each p")

    # Gate noise alone (p = 0) against readout
    print("  Wrong-state probability: gate noise alone (p=0) vs total")
    g1_meas = r1["data"][0.0].p0_noisy_mean
    g1_exact = r1["exact"][0.0]["0"]
    rows1 = []
    for p in P_POSTER:
        tot = r1["exact"][p]["0"]
        rows1.append((p, tot, g1_exact, tot - g1_exact, (tot - g1_exact) / tot))
    g2 = r2["points"]["native"]
    g2_meas = g2["data"][0.0].p_noisy_mean["00"] + g2["data"][0.0].p_noisy_mean["11"]
    g2_exact = g2["exact"][0.0]["00"] + g2["exact"][0.0]["11"]
    rows2 = []
    for p in P_POSTER:
        tot = g2["exact"][p]["00"] + g2["exact"][p]["11"]
        rows2.append((p, tot, g2_exact, tot - g2_exact, (tot - g2_exact) / tot))
    sem1 = r1["data"][0.0].p0_noisy_std / math.sqrt(N_REPS)
    check("B2.gate-only-1q", "B2",
          "1q, readout_p=0: P(|0>) from gate noise alone (sampled agrees with exact)",
          within(g1_meas, g1_exact, max(3 * sem1, 3 * math.sqrt(g1_exact / (SHOTS_1Q * N_REPS)))),
          f"sampled {g1_meas:.4f}, exact {g1_exact:.5f}",
          "a small number; readout adds p(1-2ε)")
    check("B2.gate-only-2q", "B2",
          "2q, readout_p=0: P00+P11 from gate noise alone (sampled agrees with exact)",
          within(g2_meas, g2_exact, 3 * math.sqrt(g2_exact / (SHOTS_2Q * N_REPS))),
          f"sampled {g2_meas:.4f}, exact {g2_exact:.5f}",
          "a small number; readout dominates")
    check("B2.readout-dominates", "B2",
          "At every p in 5-20%, readout causes most (>50%) of the wrong-state probability",
          all(row[4] > 0.5 for row in rows1 + rows2),
          "1q: " + ", ".join(f"{row[0]:.0%}:{row[4]:.1%}" for row in rows1)
          + "; 2q: " + ", ".join(f"{row[0]:.0%}:{row[4]:.1%}" for row in rows2),
          ">50%")
    return dict(rows1=rows1, rows2=rows2, g1=(g1_meas, g1_exact), g2=(g2_meas, g2_exact))


def checks_B3(r2):
    print("\n--- B3: two-qubit degeneracy ---")
    zz = m2.HAMILTONIAN
    vals = {b: float(Statevector.from_label(b).expectation_value(zz).real) for b in BITS}
    check("B3.degenerate", "B3", "<01|ZZ|01> = <10|ZZ|10> = -1; <00|ZZ|00> = <11|ZZ|11> = +1",
          vals == {"00": 1.0, "01": -1.0, "10": -1.0, "11": 1.0},
          str(vals), "{'00': 1, '01': -1, '10': -1, '11': 1}")
    rows = []
    for p in P_POSTER:
        dm = r2["points"]["matched"]["data"][p].p_noisy_mean
        dn = r2["points"]["native"]["data"][p].p_noisy_mean
        rows.append(dict(p=p,
                         poster_p10=POSTER_2Q_NOISY[p]["10"],
                         poster_sum=POSTER_2Q_NOISY[p]["01"] + POSTER_2Q_NOISY[p]["10"],
                         matched_p10=dm["10"], matched_sum=dm["01"] + dm["10"],
                         native_p10=dn["10"], native_sum=dn["01"] + dn["10"],
                         exact_sum=r2["points"]["matched"]["exact"][p]["01"]
                         + r2["points"]["matched"]["exact"][p]["10"]))
    last = rows[-1]
    s_std = math.sqrt(last["matched_sum"] * (1 - last["matched_sum"]) / SHOTS_2Q)
    check("B3.sum@0.20", "B3",
          "At p=20%, P01+P10 ≈ 0.675 (vs P10 alone ≈ 0.596), split-matched point",
          within(last["matched_sum"], 0.675, 2 * s_std)
          and within(last["matched_p10"], 0.596, 2 * s_std),
          f"P01+P10={last['matched_sum']:.3f}, P10={last['matched_p10']:.3f}",
          "0.675 vs 0.596")
    check("B3.split-free", "B3",
          "P01+P10 does not depend on how the optimum splits |01>/|10> "
          "(native vs split-matched, every p, within 3 SEM)",
          all(within(r["native_sum"], r["matched_sum"],
                     3 * math.sqrt(2 * r["matched_sum"] * (1 - r["matched_sum"])
                                   / (SHOTS_2Q * N_REPS))) for r in rows),
          ", ".join(f"{r['p']:.0%}: {r['native_sum']:.3f}/{r['matched_sum']:.3f}" for r in rows),
          "equal")
    return rows


def readout_info(backend, sim, qubits):
    props = backend.properties()
    nm = sim.options.noise_model
    out = []
    for q in qubits:
        out.append(dict(
            qubit=q,
            target_measure_error=float(backend.target["measure"][(q,)].error),
            props_readout_error=float(props.readout_error(q)),
            prob_meas0_prep1=float(props.qubit_property(q)["prob_meas0_prep1"][0]),
            prob_meas1_prep0=float(props.qubit_property(q)["prob_meas1_prep0"][0]),
            aer_readout_matrix=np.asarray(nm._local_readout_errors[(q,)].probabilities).tolist(),
        ))
    return out


def checks_B4(r1, r2):
    print("\n--- B4: fake backends ignore p ---")
    for mod, name in ((m1, "FakeManilaV2"), (m2, "FakeSherbrooke")):
        params = inspect.signature(mod.build_fake_simulator).parameters
        check(f"B4.signature-{name}", "B4",
              f"build_fake_simulator() ({name}) takes no readout rate",
              len(params) == 0, f"parameters: {list(params)}", "none")
        a = mod.build_fake_simulator().options.noise_model
        b = mod.build_fake_simulator().options.noise_model
        check(f"B4.same-model-{name}", "B4",
              f"Two builds of the {name} simulator carry the same noise model",
              a == b, str(a == b), "True")

    def consistent(means, stds):
        sem = [s / math.sqrt(N_REPS) for s in stds]
        g = float(np.mean(means))
        return all(abs(mu - g) <= 3 * max(se, 1e-3) for mu, se in zip(means, sem))

    f1 = [r1["data"][p].p0_fake_mean for p in P_ALL]
    s1 = [r1["data"][p].p0_fake_std for p in P_ALL]
    check("B4.flat-1q", "B4",
          "FakeManilaV2 P(|0>) is the same in every p run (within 3 SEM of the pooled mean)",
          consistent(f1, s1), ", ".join(f"{p:.0%}:{v:.4f}" for p, v in zip(P_ALL, f1)),
          "flat")
    n1 = [r1["data"][p].p0_noisy_mean for p in P_ALL]
    check("B4.contrast-1q", "B4",
          "Sanity contrast: the synthetic noisy P(|0>) does move with p",
          n1[-1] - n1[0] > 0.15, ", ".join(f"{v:.3f}" for v in n1), "rises by ~0.2")
    ok2, txt2 = True, []
    for b in BITS:
        means = [r2["points"]["matched"]["data"][p].p_fake_mean[b] for p in P_ALL]
        stds = [r2["points"]["matched"]["data"][p].p_fake_std[b] for p in P_ALL]
        ok2 &= consistent(means, stds)
        txt2.append(f"{b}:" + "/".join(f"{v:.3f}" for v in means))
    check("B4.flat-2q", "B4",
          "FakeSherbrooke bitstring probabilities are the same in every p run",
          ok2, "; ".join(txt2), "flat")

    # Which physical qubits does transpile pick, and their readout error.
    man = FakeManilaV2()
    sher = FakeSherbrooke()
    fs1 = m1.build_fake_simulator()
    fs2 = m2.build_fake_simulator()
    lay1 = {tuple(physical_qubits(transpile(circuit_1q(r1["theta"]), fs1))) for _ in range(5)}
    lay2 = {tuple(physical_qubits(transpile(circuit_2q(r2["x_matched"]), fs2)))
            for _ in range(5)}
    check("B4.layout", "B4", "transpile picks the same physical qubits every time",
          len(lay1) == 1 and len(lay2) == 1,
          f"Manila {sorted(lay1)}, Sherbrooke {sorted(lay2)}", "one layout each")
    q1 = list(next(iter(lay1)))
    q2 = sorted({q for lay in lay2 for q in lay})
    info1 = readout_info(man, fs1, q1)
    info2 = readout_info(sher, fs2, q2)
    rates = [(f"Manila q{i['qubit']}", i["aer_readout_matrix"][0][1]) for i in info1] + \
            [(f"Sherbrooke q{i['qubit']}", i["aer_readout_matrix"][0][1]) for i in info2]
    check("B4.readout≈1%", "B4",
          "Simulated readout error of every qubit used is 'about 1%' (0.5%-1.5%)",
          all(0.005 <= v <= 0.015 for _, v in rates),
          ", ".join(f"{n}: {v:.2%}" for n, v in rates), "0.5%-1.5%")
    sym = all(abs(np.asarray(i["aer_readout_matrix"])[0, 1]
                  - np.asarray(i["aer_readout_matrix"])[1, 0]) < 1e-12 for i in info1 + info2)
    check("B4.symmetric", "B4",
          "AerSimulator.from_backend uses the symmetric average readout_error, "
          "not the asymmetric prep0/prep1 values",
          sym and all(within(i["aer_readout_matrix"][0][1], i["props_readout_error"], 1e-9)
                      for i in info1 + info2),
          "; ".join(f"q{i['qubit']}: sim {i['aer_readout_matrix'][0][1]:.4f}, "
                    f"props {i['props_readout_error']:.4f}, "
                    f"P(0|1) {i['prob_meas0_prep1']:.4f}, P(1|0) {i['prob_meas1_prep0']:.4f}"
                    for i in info1 + info2),
          "sim = props readout_error, symmetric")
    return dict(info1=info1, info2=info2, layout1=q1, layout2=list(next(iter(lay2))))


def z_from(d, p, n):
    if n == 1:
        q = d.p0_noisy_mean
        z = q - d.p1_noisy_mean
        var_run = 4 * q * (1 - q) / SHOTS_1Q
    else:
        s = d.p_noisy_mean["01"] + d.p_noisy_mean["10"]
        z = (d.p_noisy_mean["00"] + d.p_noisy_mean["11"]) - s
        var_run = 4 * s * (1 - s) / SHOTS_2Q
    std_run = math.sqrt(var_run)
    sem = std_run / math.sqrt(N_REPS)
    scale = (1 - 2 * p) ** n
    return z, std_run, z / scale, sem / scale


def checks_B5(r1, r2):
    print("\n--- B5: readout bias on the energy ---")
    rows = {"1q": [], "2q": []}
    for p in P_POSTER:
        z, std, zc, semc = z_from(r1["data"][p], p, 1)
        ex = r1["exact"][p]
        zex = ex["0"] - ex["1"]
        rows["1q"].append(dict(p=p, z=z, std=std, zc=zc, semc=semc, zex=zex,
                               zcex=zex / (1 - 2 * p), claim=CLAIM_Z_1Q[p]))
        for lbl in ("matched", "native"):
            d = r2["points"][lbl]["data"][p]
            z2, std2, zc2, semc2 = z_from(d, p, 2)
            ex2 = r2["points"][lbl]["exact"][p]
            zex2 = ex2["00"] + ex2["11"] - ex2["01"] - ex2["10"]
            rows.setdefault(f"2q-{lbl}", []).append(
                dict(p=p, z=z2, std=std2, zc=zc2, semc=semc2, zex=zex2,
                     zcex=zex2 / (1 - 2 * p) ** 2, claim=CLAIM_ZZ_2Q[p]))
    z0_1 = r1["exact"][0.0]["0"] - r1["exact"][0.0]["1"]
    z0s = {}
    for lbl in ("matched", "native"):
        e0 = r2["points"][lbl]["exact"][0.0]
        z0s[lbl] = e0["00"] + e0["11"] - e0["01"] - e0["10"]
    for key, n, z0 in (("1q", 1, z0_1), ("2q-matched", 2, z0s["matched"]),
                       ("2q-native", 2, z0s["native"])):
        label = "<Z>" if n == 1 else "<Z⊗Z>"
        rs = rows[key]
        check(f"B5.claimed-{key}", "B5",
              f"Measured {label} from noisy mean probabilities matches the claimed "
              "values within 2 std",
              all(within(r["z"], r["claim"], 2 * r["std"]) for r in rs),
              ", ".join(f"{r['z']:.3f}±{r['std']:.3f}" for r in rs),
              ", ".join(f"{r['claim']:.3f}" for r in rs))
        check(f"B5.scaling-exact-{key}", "B5",
              f"Exact noisy {label}(p) = (1-2p)^{n} x {label}(p=0)",
              all(within(r["zex"], (1 - 2 * r["p"]) ** n * z0, 1e-9) for r in rs),
              ", ".join(f"{r['zex']:.4f}" for r in rs),
              ", ".join(f"{(1 - 2 * r['p']) ** n * z0:.4f}" for r in rs))
        check(f"B5.scaling-sampled-{key}", "B5",
              f"Sampled {label}/(1-2p)^{n} agrees with the p=0 value within 2.5 SEM at each p",
              all(within(r["zc"], z0, 2.5 * r["semc"]) for r in rs),
              ", ".join(f"{r['zc']:.3f}±{r['semc']:.3f}" for r in rs),
              f"{z0:.4f}")
    lo1, hi1 = -0.995, -0.985
    check("B5.corrected-1q", "B5",
          "Corrected <Z> ≈ -0.99 (exact value rounds to -0.99; each sampled value "
          "within 2 SEM of [-0.995, -0.985])",
          lo1 <= z0_1 <= hi1 and all(lo1 - 2 * r["semc"] <= r["zc"] <= hi1 + 2 * r["semc"]
                                     for r in rows["1q"]),
          f"exact {z0_1:.4f}; sampled " + ", ".join(f"{r['zc']:.3f}" for r in rows["1q"]),
          "-0.99")
    lo2, hi2 = -0.97, -0.95
    for lbl in ("matched", "native"):
        z0, rs = z0s[lbl], rows[f"2q-{lbl}"]
        check(f"B5.corrected-2q-{lbl}", "B5",
              f"Corrected <Z⊗Z> in -0.95 to -0.97 at the {lbl} point (exact value "
              "inside; each sampled value within 2 SEM of the range)",
              lo2 <= z0 <= hi2 and all(lo2 - 2 * r["semc"] <= r["zc"] <= hi2 + 2 * r["semc"]
                                       for r in rs),
              f"exact {z0:.4f}; sampled " + ", ".join(f"{r['zc']:.3f}" for r in rs),
              "-0.97 to -0.95")
    return dict(rows=rows, z0_1=z0_1, z0_2=z0s)


def checks_B6(r1):
    print("\n--- B6: gate-noise term ε (1 qubit) ---")
    eps = r1["exact"][0.0]["0"]
    # Decompose ε with quantum_info, independently of Aer.
    # State after the noiseless RX(theta*): |1> up to ~1e-9.
    rx = DensityMatrix.from_label("0").evolve(
        Operator(circuit_1q(r1["theta"]).remove_final_measurements(inplace=False)))
    assert rx.probabilities()[1] > 1 - 1e-8
    t1, t2 = 100e-6, 80e-6
    dep = depolarizing_error(0.01, 1)
    th = thermal_relaxation_error(t1, t2, 50e-9)
    parts = {name: float(rx.evolve(e.to_quantumchannel()).probabilities()[0])
             for name, e in (("depolarizing", dep), ("thermal", th),
                             ("combined", dep.compose(th)))}
    check("B6.eps-decomp", "B6",
          "ε from Aer density matrix equals the quantum_info value of dep∘thermal",
          within(eps, parts["combined"], 1e-9),
          f"Aer {eps:.6f}; dep only {parts['depolarizing']:.6f}, "
          f"thermal only {parts['thermal']:.6f}, combined {parts['combined']:.6f}",
          "equal")
    rows, w, wsum = [], 0.0, 0.0
    for p in P_ALL:
        d = r1["data"][p]
        pred = p + (1 - 2 * p) * eps
        sem = math.sqrt(pred * (1 - pred) / (SHOTS_1Q * N_REPS))
        eh = (d.p0_noisy_mean - p) / (1 - 2 * p)
        eh_sem = sem / (1 - 2 * p)
        rows.append(dict(p=p, measured=d.p0_noisy_mean, predicted=pred, sem=sem,
                         exact=r1["exact"][p]["0"], eps_hat=eh, eps_sem=eh_sem))
        w += eh / eh_sem**2
        wsum += 1 / eh_sem**2
    eps_pool, eps_pool_sem = w / wsum, math.sqrt(1 / wsum)
    check("B6.formula", "B6",
          "P(read 0) = p + (1-2p)ε: exact model to 1e-12, sampled within 2.5 SEM at each p",
          all(within(r["exact"], r["predicted"], 1e-12) for r in rows)
          and all(within(r["measured"], r["predicted"], 2.5 * r["sem"]) for r in rows),
          ", ".join(f"{r['p']:.0%}: {r['measured']:.4f} vs {r['predicted']:.4f}" for r in rows),
          "measured ≈ predicted")
    check("B6.eps-range", "B6",
          "ε lies between 0.3% and 0.5% (exact model value)",
          0.003 <= eps <= 0.005, f"ε = {eps:.4%}", "0.30%-0.50%")
    check("B6.eps-range-sampled", "B6",
          "Pooled sampled ε is compatible with 0.3%-0.5% (within 2 SEM)",
          0.003 - 2 * eps_pool_sem <= eps_pool <= 0.005 + 2 * eps_pool_sem,
          f"ε̂ = {eps_pool:.4%} ± {eps_pool_sem:.4%}", "0.30%-0.50%")
    poster_eps = {p: (POSTER_1Q_NOISY_P0[p][0] - p) / (1 - 2 * p) for p in P_POSTER}
    return dict(eps=eps, parts=parts, rows=rows, eps_pool=eps_pool,
                eps_pool_sem=eps_pool_sem, poster_eps=poster_eps)


def checks_B7(r1):
    print("\n--- B7: the RX(1.7) in the poster's ansatz drawing ---")
    src = inspect.getsource(m1.main)
    m_angle = re.search(r"^\s*angle = ([0-9.]+)\s*$", src, re.M)
    m_init = re.search(r"^\s*theta_init = ([0-9.]+)\s*$", src, re.M)
    sanity = float(m_angle.group(1)) if m_angle else None
    init = float(m_init.group(1)) if m_init else None
    nearest = min(abs(h[0] - 1.7) for h in r1["history"])
    check("B7.init", "B7", "The code starts COBYLA at theta = 1.0 and ends at theta = pi",
          init == 1.0 and r1["theta_init"] == 1.0 and within(r1["theta"], math.pi, 1e-3),
          f"main(): theta_init={init}; run_vqe default {r1['theta_init']}; "
          f"theta*={r1['theta']:.4f}", "1.0 -> pi")
    check("B7.1.7", "B7",
          "1.7 is the fixed 'single angle check' in main(), not the start or the optimum",
          sanity == 1.7 and init != 1.7 and abs(r1["theta"] - 1.7) > 1,
          f"main(): angle = {sanity}; E(1.7) = cos(1.7) = "
          f"{m1.exact_expectation(1.7, r1['ansatz'], r1['ham']):.4f}; "
          f"nearest COBYLA iterate is {nearest:.3f} away",
          "sanity-check angle only")


def checks_doc():
    print("\n--- Docstring of vqe_2q_zz_noise.build_noisy_simulator ---")
    doc = m2.build_noisy_simulator.__doc__ or ""
    default = inspect.signature(m2.build_noisy_simulator).parameters["readout_p"].default
    mats = {p: readout_matrix(m2.build_noisy_simulator(p).options.noise_model)[0, 1]
            for p in P_POSTER}
    uses_arg = all(within(v, p, 1e-12) for p, v in mats.items())
    claims_2pct = bool(re.search(r"Readout:\s*2%", doc))
    check("DOC.readout", "DOC",
          "Docstring describes the readout error the function actually applies",
          uses_arg and not claims_2pct,
          f"default readout_p={default}; applied rates {[float(v) for v in mats.values()]}; "
          f"docstring says fixed 2%: {claims_2pct}",
          "docstring matches readout_p")


# =============================================================================


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--seed", type=int, default=20260506)
    ap.add_argument("--json", type=Path)
    ap.add_argument("--strict", action="store_true",
                    help="exit with status 1 if any check fails")
    args = ap.parse_args()

    r1 = run_1q(args.seed)
    r2 = run_2q(args.seed)

    checks_A1(r1)
    checks_A2(r2)
    checks_B1(r1)
    b2 = checks_B2(r1, r2)
    b3 = checks_B3(r2)
    b4 = checks_B4(r1, r2)
    b5 = checks_B5(r1, r2)
    b6 = checks_B6(r1)
    checks_B7(r1)
    checks_doc()

    n_fail = sum(not c["passed"] for c in CHECKS)
    print(f"\n{len(CHECKS) - n_fail} passed, {n_fail} failed, {len(CHECKS)} checks")
    print("\n| ID | Check | Measured | Expected | Result |\n|---|---|---|---|---|")
    def cell(text):
        return str(text).replace("|", "\\|")

    for c in CHECKS:
        print(f"| {c['id']} | {cell(c['desc'])} | {cell(c['measured'])} | "
              f"{cell(c['expected'])} | {'PASS' if c['passed'] else '**FAIL**'} |")

    if args.json:
        def hd(d):
            return {k: (v if not isinstance(v, (np.floating,)) else float(v))
                    for k, v in vars(d).items()}
        out = dict(
            seed=args.seed,
            versions=_versions(),
            checks=CHECKS,
            one_qubit=dict(theta=r1["theta"], energy=float(r1["energy"]),
                           data={str(p): hd(d) for p, d in r1["data"].items()},
                           exact={str(p): v for p, v in r1["exact"].items()}),
            two_qubit=dict(
                x_native=r2["x_native"].tolist(), x_matched=r2["x_matched"].tolist(),
                exact_native={k: float(v) for k, v in r2["exact_native"].items()},
                exact_matched={k: float(v) for k, v in r2["exact_matched"].items()},
                points={lbl: dict(data={str(p): vars(d) for p, d in pt["data"].items()},
                                  exact={str(p): v for p, v in pt["exact"].items()})
                        for lbl, pt in r2["points"].items()}),
            B2=b2, B3=b3, B4=b4, B5=b5,
            B6={k: v for k, v in b6.items()},
        )
        args.json.write_text(json.dumps(out, indent=1, default=_jsonable))
        print(f"\nwrote {args.json}")
    if args.strict and n_fail:
        sys.exit(1)


def _jsonable(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return str(o)


def _versions():
    import qiskit
    import qiskit_aer
    import qiskit_ibm_runtime
    import scipy
    return dict(python=sys.version.split()[0], qiskit=qiskit.__version__,
                qiskit_aer=qiskit_aer.__version__,
                qiskit_ibm_runtime=qiskit_ibm_runtime.__version__,
                numpy=np.__version__, scipy=scipy.__version__)


if __name__ == "__main__":
    main()
