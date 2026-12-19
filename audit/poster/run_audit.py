#!/usr/bin/env python3
"""Poster audit: "Noise Induced Errors in Variational Quantum Eigensolvers".

Checks the review's corrections against the code in vqe/ and reproduces every
number on the poster. Imports the original scripts unchanged.

Usage (from the repo root):
    python audit/poster/run_audit.py            # writes audit/poster/runs/results_scipy<ver>.json
    python audit/poster/make_report_tables.py   # merges runs -> results.json + tables.md

Every check prints PASS/FAIL. All randomness is seeded (see SEEDS below).
"""

from __future__ import annotations

import inspect
import json
import platform
import sys
import time
from importlib import metadata
from pathlib import Path

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "vqe"))

import vqe_1q_z_noise as m1  # noqa: E402
import vqe_2q_zz_noise as m2  # noqa: E402
from qiskit import QuantumCircuit, transpile  # noqa: E402
from qiskit.quantum_info import DensityMatrix, Operator, SparsePauliOp  # noqa: E402
from qiskit_aer import AerSimulator  # noqa: E402
from qiskit_aer.noise import (  # noqa: E402
    NoiseModel,
    ReadoutError,
    depolarizing_error,
    thermal_relaxation_error,
)

OUT_DIR = Path(__file__).resolve().parent / "runs"

READOUT_RATES = [0.05, 0.10, 0.15, 0.20]
FIG_1Q = {0.05: 1, 0.10: 2, 0.15: 3, 0.20: 4}
FIG_2Q = {0.05: 5, 0.10: 6, 0.15: 7, 0.20: 8}

# Poster values (percent): leakage into |0> at the VQE-optimal angle.
POSTER_1Q = {
    "noisy": {0.05: 5.3, 0.10: 10.4, 0.15: 15.2, 0.20: 20.2},
    "fake": {0.05: 1.5, 0.10: 1.5, 0.15: 1.4, 0.20: 1.6},
}

# Seeds. MASTER_SEED feeds the scripts' own build_histogram_data(seed=...),
# which draws one simulator seed per repetition from default_rng(seed).
MASTER_SEED = 2026
SPREAD_SEEDS = list(range(100))  # master seeds for the seed-spread study (1q)
X0_SEED_2Q = 42  # the 2q script's own initial point
MULTISTART_SEEDS = list(range(50))
REFERENCE_SHOTS = 1_000_000
REFERENCE_SEED = 7

RESULTS: dict = {"checks": {}}


def verdict(name: str, ok: bool, evidence: str, **extra):
    tag = "PASS" if ok else "FAIL"
    print(f"[{tag}] {name}: {evidence}")
    RESULTS["checks"][name] = {"status": tag, "evidence": evidence, **extra}
    return ok


def info(name: str, evidence: str, **extra):
    print(f"[INFO] {name}: {evidence}")
    RESULTS["checks"][name] = {"status": "INFO", "evidence": evidence, **extra}


# =============================================================================
# Circuits / sampling helpers (mirror the scripts exactly)
# =============================================================================


def circuit_1q(theta: float) -> QuantumCircuit:
    qc = QuantumCircuit(1, 1)
    qc.rx(theta, 0)
    qc.measure(0, 0)
    return qc


def circuit_2q(params) -> QuantumCircuit:
    t0, t1, t2, t3, p0, p1, p2, p3 = params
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


_COMPILED: dict = {}  # transpile once per (simulator, circuit); keeps simulators alive below
_KEEP: list = []


def sample_reps(qc, simulator, keys, n_shots, n_reps, rng):
    """Same as the scripts' repeated sampling, but keeps every repetition."""
    key = (id(simulator), str(qc), tuple(float(x) for i in qc.data for x in i.operation.params))
    if key not in _COMPILED:
        _KEEP.append(simulator)  # id() stays unique while the object lives
        _COMPILED[key] = transpile(qc, simulator)
    compiled = _COMPILED[key]
    reps = []
    for rep_seed in rng.integers(2**31, size=n_reps):
        counts = (
            simulator.run(compiled, shots=n_shots, seed_simulator=int(rep_seed))
            .result()
            .get_counts()
        )
        total = sum(counts.values())
        reps.append({k: counts.get(k, 0) / total for k in keys})
    return reps


def summarise(reps, keys, energy_fn):
    arr = {k: np.array([r[k] for r in reps]) for k in keys}
    energies = np.array([energy_fn(r) for r in reps])
    return {
        "mean": {k: float(arr[k].mean()) for k in keys},
        "std": {k: float(arr[k].std()) for k in keys},  # ddof=0, as in the scripts
        "energy_mean": float(energies.mean()),
        "energy_std": float(energies.std()),
        "per_rep": reps,
    }


def e_1q(r):
    return r["0"] - r["1"]


def e_2q(r):
    return r["00"] - r["01"] - r["10"] + r["11"]


def histogram_1q(theta, sims, seed):
    """Replica of m1.build_histogram_data keeping per-rep data (same rng order)."""
    rng = np.random.default_rng(seed)
    qc = circuit_1q(theta)
    out = {}
    for name in ("ideal", "noisy", "fake"):
        out[name] = summarise(sample_reps(qc, sims[name], ["0", "1"], 1000, 20, rng), ["0", "1"], e_1q)
    return out


def histogram_2q(params, sims, seed, names=("ideal", "noisy", "fake")):
    rng = np.random.default_rng(seed)
    qc = circuit_2q(params)
    keys = m2.BITSTRINGS
    out = {}
    for name in names:
        out[name] = summarise(sample_reps(qc, sims[name], keys, 2000, 20, rng), keys, e_2q)
    return out


def high_shot_reference(qc, simulator, keys):
    counts = (
        simulator.run(transpile(qc, simulator), shots=REFERENCE_SHOTS, seed_simulator=REFERENCE_SEED)
        .result()
        .get_counts()
    )
    return {k: counts.get(k, 0) / REFERENCE_SHOTS for k in keys}


# =============================================================================
# Noise-model variants for the decomposition (Check 2)
# =============================================================================


def noise_1q(readout_p, dep=True, thermal=True, readout=True):
    """Rebuilds m1.build_noisy_simulator with parts switched off. With all three
    on it must equal the script's model (asserted below)."""
    nm = NoiseModel()
    t1, t2, gate_time = 100e-6, 80e-6, 50e-9
    err = None
    if dep:
        err = depolarizing_error(0.01, 1)
    if thermal:
        th = thermal_relaxation_error(t1, t2, gate_time)
        err = th if err is None else err.compose(th)
    if err is not None:
        nm.add_all_qubit_quantum_error(err, ["rx", "ry", "h", "sdg"])
    if readout:
        nm.add_all_qubit_readout_error(
            ReadoutError([[1 - readout_p, readout_p], [readout_p, 1 - readout_p]])
        )
    return nm


def noise_2q(readout_p, gates=True, readout=True):
    nm = NoiseModel()
    t1, t2 = 100e-6, 80e-6
    if gates:
        e1 = depolarizing_error(0.005, 1).compose(thermal_relaxation_error(t1, t2, 50e-9))
        nm.add_all_qubit_quantum_error(e1, ["ry", "rz"])
        th = thermal_relaxation_error(t1, t2, 300e-9)
        e2 = depolarizing_error(0.02, 2).compose(th.expand(th))
        nm.add_all_qubit_quantum_error(e2, ["cx"])
    if readout:
        nm.add_all_qubit_readout_error(
            ReadoutError([[1 - readout_p, readout_p], [readout_p, 1 - readout_p]])
        )
    return nm


def gate_only_probs(qc_no_measure, noise_model, n_qubits):
    """Exact Z-basis probabilities after the noisy gates (no readout), via density matrix."""
    sim = AerSimulator(method="density_matrix", noise_model=noise_model)
    qc = transpile(qc_no_measure, sim)
    qc.save_density_matrix()
    rho = sim.run(qc).result().data()["density_matrix"]
    probs = DensityMatrix(rho).probabilities_dict()
    keys = ["0", "1"] if n_qubits == 1 else m2.BITSTRINGS
    return {k: float(probs.get(k, 0.0)) for k in keys}


# =============================================================================
# Checks
# =============================================================================


def check1_hamiltonian():
    print("\n=== Check 1: Hamiltonian sign (1 qubit) ===")
    H = m1.build_hamiltonian()
    is_plus_z = H == SparsePauliOp("Z")
    is_minus_z = H == SparsePauliOp("Z", coeffs=[-1.0])
    mat = Operator(H).data.real
    evals, evecs = np.linalg.eigh(mat)
    ground = evecs[:, 0]
    ground_is_1 = abs(abs(ground[1]) - 1) < 1e-12
    ansatz = m1.build_ansatz()
    e_pi = float(m1.exact_expectation(np.pi, ansatz, H))
    theta, e_opt, hist = m1.run_vqe(ansatz, H, theta_init=1.0)
    RESULTS["vqe_1q"] = {"theta": float(theta), "energy": float(e_opt), "iterations": len(hist)}
    ok = is_plus_z and not is_minus_z and ground_is_1 and abs(evals[0] + 1) < 1e-12 and abs(e_pi + 1) < 1e-12
    verdict(
        "1_hamiltonian_sign",
        ok,
        f"build_hamiltonian() = {H.paulis.to_labels()} coeffs {H.coeffs.real.tolist()} (H=+Z). "
        f"Lowest eigenvalue {evals[0]:+.0f} with eigenvector |1>; <H>(theta=pi) = {e_pi:+.6f}. "
        f"VQE from theta=1.0 -> theta={theta:.6f} (pi={np.pi:.6f}), E={e_opt:.9f}, {len(hist)} evals.",
        theta_opt=float(theta),
    )
    return float(theta)


def check2_noise_model(theta):
    print("\n=== Check 2: what the 'depolarizing' model actually is ===")
    # --- code inspection, 1q
    nm_script = m1.build_noisy_simulator(0.05).options.noise_model
    nm_rebuilt = noise_1q(0.05)
    same = nm_script == nm_rebuilt
    src1 = inspect.getsource(m1.build_noisy_simulator)
    has_three_1q = all(s in src1 for s in ("depolarizing_error", "thermal_relaxation_error", "ReadoutError"))
    compiled = transpile(circuit_1q(theta), m1.build_noisy_simulator(0.05))
    ops1 = dict(compiled.count_ops())
    gate_noise_applies = "rx" in ops1 and "rx" in nm_script.noise_instructions
    # --- code inspection, 2q
    nm2 = m2.build_noisy_simulator(0.05).options.noise_model
    same2 = nm2 == noise_2q(0.05)
    src2 = inspect.getsource(m2.build_noisy_simulator)
    has_three_2q = all(s in src2 for s in ("depolarizing_error", "thermal_relaxation_error", "ReadoutError"))
    verdict(
        "2a_noise_model_has_three_errors",
        has_three_1q and has_three_2q and same and same2 and gate_noise_applies,
        "Both build_noisy_simulator()s compose depolarizing + thermal relaxation (T1=100us, T2=80us) on gates "
        "and add a symmetric readout error. 1q: dep p=0.01 + thermal(50ns) on rx/ry/h/sdg; transpiled circuit "
        f"is {ops1} so the gate error does hit the rx. 2q: dep 0.005 + thermal(50ns) on ry/rz, dep 0.02 + "
        "thermal(300ns) on cx. It is not a pure depolarizing model.",
        noise_instructions_1q=sorted(nm_script.noise_instructions),
        noise_instructions_2q=sorted(nm2.noise_instructions),
        transpiled_ops_1q=ops1,
    )

    # docstring note (2q)
    doc = m2.build_noisy_simulator.__doc__ or ""
    default = inspect.signature(m2.build_noisy_simulator).parameters["readout_p"].default
    doc_says_2 = "2%" in doc
    verdict(
        "2b_docstring_matches_code_2q",
        not doc_says_2,
        f"Docstring says 'Readout: 2% symmetric error' but the function uses readout_p (default {default}); "
        "rates 5/10/15/20% were passed in for Figs 5-8. Not changed (report only).",
    )

    # --- decomposition, 1q, at the VQE-optimal theta
    qc_nm = QuantumCircuit(1)
    qc_nm.rx(theta, 0)
    variants = {
        "readout_only": dict(dep=False, thermal=False, readout=True),
        "gates_only (dep+thermal)": dict(dep=True, thermal=True, readout=False),
        "depolarizing_only": dict(dep=True, thermal=False, readout=False),
        "thermal_only": dict(dep=False, thermal=True, readout=False),
        "all_three (script model)": dict(dep=True, thermal=True, readout=True),
    }
    gate_exact = gate_only_probs(qc_nm, noise_1q(0, readout=False), 1)["0"]
    decomp = {}
    for r in READOUT_RATES:
        row = {}
        for vname, kw in variants.items():
            sim = AerSimulator(noise_model=noise_1q(r, **kw))
            rng = np.random.default_rng(MASTER_SEED)
            s = summarise(sample_reps(circuit_1q(theta), sim, ["0", "1"], 1000, 20, rng), ["0", "1"], e_1q)
            g = gate_only_probs(qc_nm, noise_1q(r, **{**kw, "readout": False}), 1)["0"] if (kw["dep"] or kw["thermal"]) else 0.0
            ro = r if kw["readout"] else 0.0
            exact = ro + (1 - 2 * ro) * g
            row[vname] = {
                "leak_mean_pct": 100 * s["mean"]["0"],
                "leak_std_pct": 100 * s["std"]["0"],
                "leak_exact_pct": 100 * exact,
            }
        full = row["all_three (script model)"]["leak_exact_pct"]
        row["share_of_exact_leakage"] = {
            "readout_pct_points": 100 * r,
            "gates_pct_points": 100 * gate_exact,
            "interaction_pct_points": -100 * 2 * r * gate_exact,
            "readout_fraction": 100 * (100 * r) / full,
            "gates_fraction": 100 * (100 * gate_exact) / full,
        }
        decomp[r] = row
        print(
            f"  Fig {FIG_1Q[r]} (r={r:.2f}): all={full:.3f}%  readout={100*r:.1f}pp  "
            f"gates={100*gate_exact:.3f}pp  interaction={-200*r*gate_exact:.3f}pp  "
            f"-> readout explains {100*(100*r)/full:.1f}% of it"
        )
    RESULTS["decomposition_1q"] = {str(k): v for k, v in decomp.items()}
    worst = min(d["share_of_exact_leakage"]["readout_fraction"] for d in decomp.values())
    info(
        "2c_decomposition_1q",
        f"Gate errors (dep+thermal) alone leak {100*gate_exact:.3f}% into |0> at theta_opt; the rest is the readout "
        f"rate itself. Readout explains >= {worst:.1f}% of the leakage at every readout rate.",
        gate_only_leak_pct=100 * gate_exact,
    )
    return gate_exact


def fake_readout_from_noise_model(noise_model, qubit):
    for err in noise_model.to_dict()["errors"]:
        if err["type"] == "roerror" and [tuple(q) for q in err.get("gate_qubits", [])] == [(qubit,)]:
            return np.array(err["probabilities"]).tolist()
    return None


def check4_fake(theta, params_2q):
    print("\n=== Check 4: fake backends ignore the readout setting ===")
    no_params_1q = len(inspect.signature(m1.build_fake_simulator).parameters) == 0
    no_params_2q = len(inspect.signature(m2.build_fake_simulator).parameters) == 0
    fake1 = m1.build_fake_simulator()
    t = transpile(circuit_1q(theta), fake1)
    layouts = {tuple(transpile(circuit_1q(theta), fake1).layout.final_index_layout()) for _ in range(5)}
    q1 = t.layout.final_index_layout()[0]
    from qiskit_ibm_runtime.fake_provider import FakeManilaV2, FakeSherbrooke

    man = FakeManilaV2()
    props = man.properties()
    man_ro = {
        q: {
            "readout_error": props.readout_error(q),
            "P(1|0)": props.qubit_property(q)["prob_meas1_prep0"][0],
            "P(0|1)": props.qubit_property(q)["prob_meas0_prep1"][0],
        }
        for q in range(man.num_qubits)
    }
    nm_matrix = fake_readout_from_noise_model(fake1.options.noise_model, q1)
    RESULTS["fake_1q"] = {
        "physical_qubit": q1,
        "transpiled_ops": dict(t.count_ops()),
        "layouts_seen": [list(x) for x in layouts],
        "manila_readout_all_qubits": man_ro,
        "aer_readout_matrix_used": nm_matrix,
    }
    q_ro = man_ro[q1]["readout_error"]
    print(f"  FakeManilaV2: circuit mapped to physical qubit {q1}, ops {dict(t.count_ops())}")
    print(f"  properties: readout_error={q_ro:.4f}, P(1|0)={man_ro[q1]['P(1|0)']:.4f}, P(0|1)={man_ro[q1]['P(0|1)']:.4f}")
    print(f"  Aer noise model readout matrix on q{q1}: {nm_matrix}")

    sher = FakeSherbrooke()
    fake2 = m2.build_fake_simulator()
    t2 = transpile(circuit_2q(params_2q), fake2)
    q2 = list(t2.layout.final_index_layout()[:2])
    sp = sher.properties()
    sher_ro = {
        q: {
            "readout_error": sp.readout_error(q),
            "P(1|0)": sp.qubit_property(q)["prob_meas1_prep0"][0],
            "P(0|1)": sp.qubit_property(q)["prob_meas0_prep1"][0],
            "aer_matrix": fake_readout_from_noise_model(fake2.options.noise_model, q),
        }
        for q in q2
    }
    RESULTS["fake_2q"] = {"physical_qubits": q2, "transpiled_ops": dict(t2.count_ops()), "readout": sher_ro}
    print(f"  FakeSherbrooke: mapped to physical qubits {q2}: " + ", ".join(f"q{q} readout={v['readout_error']:.4f}" for q, v in sher_ro.items()))

    verdict(
        "4a_fake_builders_take_no_readout",
        no_params_1q and no_params_2q,
        "build_fake_simulator() takes no arguments in both scripts and returns AerSimulator.from_backend(backend); "
        "the readout rate never reaches it.",
    )
    verdict(
        "4c_manila_readout_about_1pct",
        abs(q_ro - 0.01) <= 0.005,
        f"Transpiler places the 1q circuit on FakeManilaV2 physical qubit {q1}; its calibrated readout_error is "
        f"{100*q_ro:.2f}% (P(1|0)={100*man_ro[q1]['P(1|0)']:.2f}%, P(0|1)={100*man_ro[q1]['P(0|1)']:.2f}%). Aer uses the "
        f"symmetric {100*q_ro:.2f}% value. Device average over 5 qubits is "
        f"{100*np.mean([v['readout_error'] for v in man_ro.values()]):.2f}%. Criterion: within 0.5 pp of 1%.",
        qubit=q1,
        readout_error=q_ro,
    )
    return fake1, fake2


def vqe_2q_multistart():
    print("\n=== Check 3: degenerate 2-qubit ground state ===")
    H = Operator(m2.HAMILTONIAN).data.real
    diag = np.diag(H)
    # Qiskit basis index i -> bitstring format(i, '02b') with q0 rightmost
    energies = {format(i, "02b"): float(diag[i]) for i in range(4)}
    degenerate = energies["01"] == -1 and energies["10"] == -1 and energies["00"] == 1 and energies["11"] == 1
    verdict(
        "3a_ground_state_degenerate",
        degenerate and np.allclose(H, np.diag(diag)),
        f"H = Z(x)Z is diagonal with energies {energies}: |01> and |10> are both -1, so any "
        "a|01> + b|10> is a ground state.",
        energies=energies,
    )
    ansatz, plist = m2.build_ansatz()
    x0 = np.random.default_rng(X0_SEED_2Q).uniform(0.1, 0.5, size=8)
    p, e, h = m2.run_vqe(ansatz, plist, x0)
    probs = m2._exact_probs(p, ansatz, plist)
    RESULTS["vqe_2q"] = {
        "x0": x0.tolist(),
        "params": np.asarray(p).tolist(),
        "energy": float(e),
        "iterations": len(h),
        "exact_probs": {k: float(v) for k, v in probs.items()},
    }
    print(f"  script x0 (seed 42): E={e:.9f} after {len(h)} evals, P={ {k: round(float(v), 4) for k, v in probs.items()} }")

    def classify(pr):
        if pr["10"] > 0.9:
            return "|10>"
        if pr["01"] > 0.9:
            return "|01>"
        if pr["01"] + pr["10"] > 0.9:
            return "superposition"
        return "not converged"

    ms = {}
    for family, lo, hi in (("uniform(0.1,0.5)", 0.1, 0.5), ("uniform(0,2pi)", 0.0, 2 * np.pi)):
        tally = {}
        rows = []
        for s in MULTISTART_SEEDS:
            xs = np.random.default_rng(s).uniform(lo, hi, size=8)
            ps, es, _ = m2.run_vqe(ansatz, plist, xs)
            pr = {k: float(v) for k, v in m2._exact_probs(ps, ansatz, plist).items()}
            c = classify(pr)
            tally[c] = tally.get(c, 0) + 1
            rows.append({"seed": s, "energy": float(es), "P01": pr["01"], "P10": pr["10"], "class": c})
        ms[family] = {"tally": tally, "runs": rows}
        print(f"  multistart {family}, seeds 0-{MULTISTART_SEEDS[-1]}: {tally}")
    RESULTS["vqe_2q_multistart"] = ms
    lands = classify({k: float(v) for k, v in probs.items()})
    info(
        "3b_which_ground_state",
        f"scipy {scipy.__version__}: from the script's x0 (seed 42) COBYLA reaches E={e:.6f} with "
        f"P(|01>)={probs['01']:.4f}, P(|10>)={probs['10']:.4f} -> {lands}. Over 50 seeds, "
        f"x0~U(0.1,0.5): {ms['uniform(0.1,0.5)']['tally']}; x0~U(0,2pi): {ms['uniform(0,2pi)']['tally']}.",
        lands_on=lands,
    )
    return np.asarray(p), lands


def run_figures(theta, params_2q, fake1, fake2, gate_exact_1q):
    print("\n=== Figures 1-4 (1 qubit) and 5-8 (2 qubits), energies, reproduction ===")
    ansatz1, H1 = m1.build_ansatz(), m1.build_hamiltonian()
    ideal1 = m1.build_ideal_simulator()
    ansatz2, plist = m2.build_ansatz()
    ideal2 = m2.build_ideal_simulator()

    figs1, figs2 = {}, {}
    replica_matches = True
    for r in READOUT_RATES:
        noisy1 = m1.build_noisy_simulator(r)
        sims = {"ideal": ideal1, "noisy": noisy1, "fake": fake1}
        h = histogram_1q(theta, sims, MASTER_SEED)
        # sanity: the replica reproduces the script's own function bit for bit
        d = m1.build_histogram_data(theta, ideal1, noisy1, fake1, ansatz1, H1, seed=MASTER_SEED)
        replica_matches &= np.isclose(d.p0_noisy_mean, h["noisy"]["mean"]["0"]) and np.isclose(
            d.p0_fake_std, h["fake"]["std"]["0"]
        )
        exact_e = float(m1.exact_expectation(theta, ansatz1, H1))
        ref_noisy = high_shot_reference(circuit_1q(theta), noisy1, ["0", "1"])
        ref_fake = high_shot_reference(circuit_1q(theta), fake1, ["0", "1"])
        figs1[r] = {
            "figure": FIG_1Q[r],
            "exact": {"P0": (1 - exact_e) / 2, "P1": (1 + exact_e) / 2, "energy": exact_e},
            **{k: {kk: vv for kk, vv in v.items() if kk != "per_rep"} | {"per_rep_P0": [x["0"] for x in v["per_rep"]]} for k, v in h.items()},
            "noisy_expected_P0_exact": r + (1 - 2 * r) * gate_exact_1q,
            "reference_1e6_shots": {"noisy_P0": ref_noisy["0"], "fake_P0": ref_fake["0"]},
        }
        print(
            f"  Fig {FIG_1Q[r]}: noisy P0={100*h['noisy']['mean']['0']:.2f}±{100*h['noisy']['std']['0']:.2f}%  "
            f"fake P0={100*h['fake']['mean']['0']:.2f}±{100*h['fake']['std']['0']:.2f}%  "
            f"E noisy={h['noisy']['energy_mean']:.4f}±{h['noisy']['energy_std']:.4f}"
        )

        noisy2 = m2.build_noisy_simulator(r)
        sims2 = {"ideal": ideal2, "noisy": noisy2, "fake": fake2}
        h2 = histogram_2q(params_2q, sims2, MASTER_SEED)
        if r == READOUT_RATES[0]:
            d2 = m2.build_histogram_data(params_2q, ideal2, noisy2, fake2, ansatz2, plist, seed=MASTER_SEED)
            replica_matches &= all(np.isclose(d2.p_fake_mean[k], h2["fake"]["mean"][k]) for k in m2.BITSTRINGS)
        exact_p = {k: float(v) for k, v in m2._exact_probs(params_2q, ansatz2, plist).items()}
        exact_e2 = float(m2.exact_expectation(params_2q, ansatz2, plist))
        # 2q decomposition (readout only / gates only / all)
        qc_nm = circuit_2q(params_2q).remove_final_measurements(inplace=False)
        g2 = gate_only_probs(qc_nm, noise_2q(r, readout=False), 2)
        dec2 = {}
        for vname, kw in {"readout_only": dict(gates=False), "gates_only": dict(readout=False), "all_three (script model)": {}}.items():
            sim = AerSimulator(noise_model=noise_2q(r, **kw))
            s = summarise(sample_reps(circuit_2q(params_2q), sim, m2.BITSTRINGS, 2000, 20, np.random.default_rng(MASTER_SEED)), m2.BITSTRINGS, e_2q)
            dec2[vname] = {"P10": s["mean"]["10"], "P01+P10": s["mean"]["01"] + s["mean"]["10"], "energy_mean": s["energy_mean"]}
        figs2[r] = {
            "figure": FIG_2Q[r],
            "exact": {"probs": exact_p, "energy": exact_e2},
            **{k: {kk: vv for kk, vv in v.items() if kk != "per_rep"} | {
                "P01_plus_P10_mean": float(np.mean([x["01"] + x["10"] for x in v["per_rep"]])),
                "P01_plus_P10_std": float(np.std([x["01"] + x["10"] for x in v["per_rep"]])),
            } for k, v in h2.items()},
            "noisy_gate_only_exact_probs": g2,
            "decomposition": dec2,
        }
        n, f = figs2[r]["noisy"], figs2[r]["fake"]
        print(
            f"  Fig {FIG_2Q[r]}: P10 noisy={n['mean']['10']:.3f} fake={f['mean']['10']:.3f} | "
            f"P01+P10 noisy={n['P01_plus_P10_mean']:.3f} fake={f['P01_plus_P10_mean']:.3f} | "
            f"E noisy={n['energy_mean']:.4f}±{n['energy_std']:.4f} fake={f['energy_mean']:.4f}±{f['energy_std']:.4f}"
        )
    RESULTS["figures_1q"] = {str(k): v for k, v in figs1.items()}
    RESULTS["figures_2q"] = {str(k): v for k, v in figs2.items()}
    verdict("0_replica_matches_script", bool(replica_matches),
            "The audit's per-repetition sampler gives the same numbers as the scripts' build_histogram_data for the same seed.")

    # ---- Check 4 numerically: identical seeds -> identical fake bars
    f1 = [figs1[r]["fake"]["mean"]["0"] for r in READOUT_RATES]
    f2 = [figs2[r]["fake"]["mean"]["10"] for r in READOUT_RATES]
    n1 = [figs1[r]["noisy"]["mean"]["0"] for r in READOUT_RATES]
    identical = len(set(f1)) == 1 and len(set(f2)) == 1
    # independent seeds per rate: fake varies only by shot noise
    indep = []
    for i, r in enumerate(READOUT_RATES):
        rng = np.random.default_rng(MASTER_SEED + 1000 + i)
        s = summarise(sample_reps(circuit_1q(theta), fake1, ["0", "1"], 1000, 20, rng), ["0", "1"], e_1q)
        indep.append(s["mean"]["0"])
    RESULTS["fake_1q_independent_seeds_P0"] = indep
    verdict(
        "4b_fake_bars_constant_across_readout",
        identical and (max(indep) - min(indep)) < 0.005,
        f"Same seed at every readout rate: FakeManilaV2 P(|0>) = {[round(100*x, 2) for x in f1]}% and FakeSherbrooke "
        f"P(|10>) = {[round(x, 4) for x in f2]} are bit-identical across 5/10/15/20%, while the noisy model moves "
        f"{[round(100*x, 2) for x in n1]}%. With a different seed per rate the FakeManilaV2 values are "
        f"{[round(100*x, 2) for x in indep]}% (shot noise only).",
    )

    # ---- Check 5: energies
    info("5_energies", "Mean +/- std of <H> over 20 repetitions recorded for every method/rate (see tables).")

    # ---- Check 6: reproduction (1q)
    repro = []
    for method in ("noisy", "fake"):
        for r in READOUT_RATES:
            fig = figs1[r]
            mine = 100 * fig[method]["mean"]["0"]
            std = 100 * fig[method]["std"]["0"]
            sem = std / np.sqrt(20)
            poster = POSTER_1Q[method][r]
            expected = 100 * (fig["noisy_expected_P0_exact"] if method == "noisy" else fig["reference_1e6_shots"]["fake_P0"])
            repro.append({
                "figure": FIG_1Q[r], "readout": r, "method": "depolarizing (script noisy model)" if method == "noisy" else "FakeManilaV2",
                "poster_pct": poster, "audit_pct": mine, "diff_pp": mine - poster, "std_pp": std,
                "within_1std": abs(mine - poster) <= std, "expected_pct": expected,
                "poster_minus_expected_pp": poster - expected,
                "poster_z_vs_sem": (poster - expected) / sem,
            })
    RESULTS["reproduction_1q"] = repro
    all_ok = all(x["within_1std"] for x in repro)
    verdict(
        "6_reproduction_1q",
        all_ok,
        f"{sum(x['within_1std'] for x in repro)}/8 poster percentages within one std of the audit's seeded rerun.",
    )
    return figs1, figs2


def seed_spread_1q(theta, fake1):
    """Where do the poster values sit among 100 different master seeds?"""
    print("\n=== Seed spread (1 qubit, 100 master seeds per rate) ===")
    ideal = m1.build_ideal_simulator()
    spread = {}
    for r in READOUT_RATES:
        noisy = m1.build_noisy_simulator(r)
        n_means, f_means = [], []
        for s in SPREAD_SEEDS:
            h = histogram_1q(theta, {"ideal": ideal, "noisy": noisy, "fake": fake1}, s)
            n_means.append(100 * h["noisy"]["mean"]["0"])
            f_means.append(100 * h["fake"]["mean"]["0"])
        def stats(vals, poster):
            v = np.array(vals)
            return {"min": float(v.min()), "p5": float(np.percentile(v, 5)), "median": float(np.median(v)),
                    "p95": float(np.percentile(v, 95)), "max": float(v.max()),
                    "frac_rounding_to_poster": float(np.mean(np.round(v, 1) == poster)),
                    "poster_percentile": float(np.mean(v <= poster) * 100)}
        spread[r] = {"noisy": stats(n_means, POSTER_1Q["noisy"][r]), "fake": stats(f_means, POSTER_1Q["fake"][r])}
        print(f"  r={r:.2f}: noisy mean-of-20 range {spread[r]['noisy']['p5']:.2f}-{spread[r]['noisy']['p95']:.2f}% (5-95%), "
              f"fake {spread[r]['fake']['p5']:.2f}-{spread[r]['fake']['p95']:.2f}%")
    RESULTS["seed_spread_1q"] = {str(k): v for k, v in spread.items()}


def qualitative_2q(figs2, lands):
    print("\n=== Poster's qualitative claims ===")
    rates = READOUT_RATES
    ex = figs2[rates[0]]["exact"]["probs"]
    ideal_dom = all(max(figs2[r]["ideal"]["mean"], key=figs2[r]["ideal"]["mean"].get) == "10" for r in rates)
    verdict(
        "7a_10_dominates_noiseless",
        ex["10"] > 0.9 and ideal_dom,
        f"Exact P(|10>)={ex['10']:.4f}, P(|01>)={ex['01']:.4f} at the VQE optimum (scipy {scipy.__version__}; lands on {lands}).",
    )

    def tvd(p, q):
        return 0.5 * sum(abs(p[k] - q[k]) for k in m2.BITSTRINGS)

    largest = all(tvd(figs2[r]["noisy"]["mean"], figs2[r]["exact"]["probs"]) > tvd(figs2[r]["fake"]["mean"], figs2[r]["exact"]["probs"]) for r in rates)
    verdict(
        "7b_depolarizing_largest_deviation",
        largest,
        "Total-variation distance from exact, noisy vs FakeSherbrooke: "
        + ", ".join(f"Fig {FIG_2Q[r]} {tvd(figs2[r]['noisy']['mean'], figs2[r]['exact']['probs']):.3f} vs {tvd(figs2[r]['fake']['mean'], figs2[r]['exact']['probs']):.3f}" for r in rates),
    )
    # conclusions
    from_noisy = [figs2[r]["noisy"]["mean"]["10"] for r in rates]
    from_fake = [figs2[r]["fake"]["mean"]["10"] for r in rates]
    verdict(
        "7c_2q_correct_state_decreases_with_readout",
        all(np.diff(from_noisy) < 0),
        f"Noisy model P(|10>) = {[round(x, 3) for x in from_noisy]} (decreasing). FakeSherbrooke {[round(x, 3) for x in from_fake]} is "
        "flat: the conclusion holds for the hand-built model only.",
    )
    f1 = RESULTS["figures_1q"]
    n1 = [f1[str(r)]["noisy"]["mean"]["0"] for r in rates]
    verdict(
        "7d_1q_bitflip_increases_with_readout",
        all(np.diff(n1) > 0),
        f"Noisy model P(|0>) = {[round(100*x, 2) for x in n1]}% (increasing). FakeManilaV2 does not change with the setting (Check 4).",
    )


def environment():
    pk = ["qiskit", "qiskit-aer", "qiskit-ibm-runtime", "numpy", "scipy", "matplotlib"]
    return {"python": platform.python_version(), "platform": platform.platform(),
            "packages": {p: metadata.version(p) for p in pk}}


def main():
    t0 = time.time()
    RESULTS["environment"] = environment()
    RESULTS["seeds"] = {"master": MASTER_SEED, "spread": [SPREAD_SEEDS[0], SPREAD_SEEDS[-1]], "x0_2q": X0_SEED_2Q,
                        "multistart": [MULTISTART_SEEDS[0], MULTISTART_SEEDS[-1]], "reference": REFERENCE_SEED,
                        "reference_shots": REFERENCE_SHOTS}
    print("Environment:", RESULTS["environment"])
    theta = check1_hamiltonian()
    gate_exact = check2_noise_model(theta)
    params_2q, lands = vqe_2q_multistart()
    fake1, fake2 = check4_fake(theta, params_2q)
    figs1, figs2 = run_figures(theta, params_2q, fake1, fake2, gate_exact)
    seed_spread_1q(theta, fake1)
    qualitative_2q(figs2, lands)
    RESULTS["runtime_s"] = time.time() - t0
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / f"results_scipy{scipy.__version__}.json"
    out.write_text(json.dumps(RESULTS, indent=1, default=float))
    print(f"\nWrote {out.relative_to(ROOT)} in {RESULTS['runtime_s']:.0f}s")


if __name__ == "__main__":
    main()
