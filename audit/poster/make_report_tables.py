#!/usr/bin/env python3
"""Merge audit/poster/runs/results_scipy*.json into results.json and tables.md.

The poster-matching run is the one whose 2q VQE lands on |10> (scipy 1.15.3);
the run with scipy pinned by vqe/environment.yml (1.16.2) is reported alongside.
"""

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RATES = ["0.05", "0.1", "0.15", "0.2"]

runs = {p.stem.replace("results_scipy", ""): json.loads(p.read_text()) for p in sorted((HERE / "runs").glob("results_scipy*.json"))}
(HERE / "results.json").write_text(json.dumps({"runs_by_scipy_version": runs}, indent=1))

PRIMARY = "1.15.3" if "1.15.3" in runs else sorted(runs)[0]
P = runs[PRIMARY]
out = []
w = out.append


def pct(x, d=2):
    return f"{x:.{d}f}"


# ---------------------------------------------------------------- checks
w("## Check results by scipy version\n")
names = list(P["checks"])
w("| check | " + " | ".join(f"scipy {v}" for v in runs) + " |")
w("|---|" + "---|" * len(runs))
for n in names:
    w(f"| {n} | " + " | ".join(runs[v]["checks"].get(n, {}).get("status", "-") for v in runs) + " |")
w("")

# ---------------------------------------------------------------- reproduction
w(f"## Reproduction, 1 qubit (master seed {P['seeds']['master']}; identical under every scipy version)\n")
w("Leakage = P(|0>) at the VQE-optimal angle, percent. *std* = the error bar (std over 20 repetitions of 1000 shots). "
  "*expected* = exact value for the hand-built model (density matrix + readout), 10^6-shot estimate for FakeManilaV2. "
  "*seed range* = 5th-95th percentile of the 20-repetition mean over 100 master seeds.\n")
w("| Fig | readout | method | poster | audit | diff (pp) | std (pp) | within 1 std | expected | seed range (5-95%) | poster percentile in seed spread |")
w("|---|---|---|---|---|---|---|---|---|---|---|")
for row in P["reproduction_1q"]:
    r = str(row["readout"])
    key = "noisy" if row["method"].startswith("depol") else "fake"
    sp = P["seed_spread_1q"][r][key]
    w(f"| {row['figure']} | {int(row['readout']*100)}% | {row['method']} | {row['poster_pct']:.1f} | {pct(row['audit_pct'])} | "
      f"{row['diff_pp']:+.2f} | {pct(row['std_pp'])} | {'yes' if row['within_1std'] else 'NO'} | {pct(row['expected_pct'])} | "
      f"{pct(sp['p5'])}-{pct(sp['p95'])} | {sp['poster_percentile']:.0f} |")
w("")

# ---------------------------------------------------------------- decomposition
w("## Check 2: decomposition of the 1-qubit leakage (percent into |0>)\n")
w("Seeded sampling (mean ± std, 20×1000 shots) with the exact value in brackets.\n")
variants = ["readout_only", "gates_only (dep+thermal)", "depolarizing_only", "thermal_only", "all_three (script model)"]
w("| Fig | readout | " + " | ".join(variants) + " | readout share of exact leakage |")
w("|---|---|" + "---|" * (len(variants) + 1))
for r in RATES:
    d = P["decomposition_1q"][r]
    cells = [f"{d[v]['leak_mean_pct']:.2f} ± {d[v]['leak_std_pct']:.2f} [{d[v]['leak_exact_pct']:.3f}]" for v in variants]
    s = d["share_of_exact_leakage"]
    w(f"| {P['figures_1q'][r]['figure']} | {float(r)*100:.0f}% | " + " | ".join(cells) + f" | {s['readout_fraction']:.1f}% |")
w("\nExact identity: leak_all = r + (1 − 2r)·g, with g = gate-only leakage = "
  f"{P['checks']['2c_decomposition_1q']['gate_only_leak_pct']:.3f}%.\n")

# ---------------------------------------------------------------- 2 qubit
for ver, R in runs.items():
    w(f"## Figures 5-8 (2 qubits), scipy {ver}: VQE lands on {R['checks']['3b_which_ground_state']['lands_on']}\n")
    ex = R["vqe_2q"]["exact_probs"]
    w(f"Exact at optimum: P(|01>)={ex['01']:.4f}, P(|10>)={ex['10']:.4f}; E={R['vqe_2q']['energy']:.9f}.\n")
    w("| Fig | readout | method | P(\\|10>) | P(\\|01>) | P(\\|01>)+P(\\|10>) | P(\\|00>) | P(\\|11>) |")
    w("|---|---|---|---|---|---|---|---|")
    for r in RATES:
        f = R["figures_2q"][r]
        e = f["exact"]["probs"]
        w(f"| {f['figure']} | {float(r)*100:.0f}% | exact | {e['10']:.3f} | {e['01']:.3f} | {e['01']+e['10']:.3f} | {e['00']:.3f} | {e['11']:.3f} |")
        for m, lab in (("ideal", "ideal sampling"), ("noisy", "depolarizing (script model)"), ("fake", "FakeSherbrooke")):
            x = f[m]
            w(f"| {f['figure']} | {float(r)*100:.0f}% | {lab} | {x['mean']['10']:.3f} ± {x['std']['10']:.3f} | {x['mean']['01']:.3f} ± {x['std']['01']:.3f} | "
              f"{x['P01_plus_P10_mean']:.3f} ± {x['P01_plus_P10_std']:.3f} | {x['mean']['00']:.3f} | {x['mean']['11']:.3f} |")
    w("")
    w("2-qubit decomposition of the script model (mean of 20×2000 shots):\n")
    w("| Fig | readout | variant | P(\\|10>) | P(\\|01>)+P(\\|10>) | ⟨H⟩ |")
    w("|---|---|---|---|---|---|")
    for r in RATES:
        f = R["figures_2q"][r]
        for v, x in f["decomposition"].items():
            w(f"| {f['figure']} | {float(r)*100:.0f}% | {v} | {x['P10']:.3f} | {x['P01+P10']:.3f} | {x['energy_mean']:+.4f} |")
    w("")

# ---------------------------------------------------------------- energies
w("## Check 5: energies ⟨H⟩ (mean ± std over 20 repetitions)\n")
w("### 1 qubit, H = Z (ground energy −1)\n")
w("| Fig | readout | exact | ideal | depolarizing (script model) | FakeManilaV2 |")
w("|---|---|---|---|---|---|")
for r in RATES:
    f = P["figures_1q"][r]
    w(f"| {f['figure']} | {float(r)*100:.0f}% | {f['exact']['energy']:+.6f} | " + " | ".join(
        f"{f[m]['energy_mean']:+.4f} ± {f[m]['energy_std']:.4f}" for m in ("ideal", "noisy", "fake")) + " |")
w("")
for ver, R in runs.items():
    w(f"### 2 qubits, H = Z⊗Z (ground energy −1), scipy {ver}\n")
    w("| Fig | readout | exact | ideal | depolarizing (script model) | FakeSherbrooke |")
    w("|---|---|---|---|---|---|")
    for r in RATES:
        f = R["figures_2q"][r]
        w(f"| {f['figure']} | {float(r)*100:.0f}% | {f['exact']['energy']:+.6f} | " + " | ".join(
            f"{f[m]['energy_mean']:+.4f} ± {f[m]['energy_std']:.4f}" for m in ("ideal", "noisy", "fake")) + " |")
    w("")

# ---------------------------------------------------------------- fake readout
w("## Check 4: calibrated readout error of the qubits actually used\n")
w("| backend | physical qubit | readout_error | P(1\\|0) | P(0\\|1) | matrix Aer uses |")
w("|---|---|---|---|---|---|")
f1 = P["fake_1q"]
q = str(f1["physical_qubit"])
m = f1["manila_readout_all_qubits"][q]
w(f"| FakeManilaV2 | {q} | {m['readout_error']*100:.2f}% | {m['P(1|0)']*100:.2f}% | {m['P(0|1)']*100:.2f}% | {f1['aer_readout_matrix_used']} |")
for q, m in P["fake_2q"]["readout"].items():
    w(f"| FakeSherbrooke | {q} | {m['readout_error']*100:.2f}% | {m['P(1|0)']*100:.2f}% | {m['P(0|1)']*100:.2f}% | {m['aer_matrix']} |")
w("\nAll FakeManilaV2 qubits: " + ", ".join(f"q{k} {v['readout_error']*100:.2f}%" for k, v in f1["manila_readout_all_qubits"].items()) + "\n")

(HERE / "tables.md").write_text("\n".join(out))
print("\n".join(out))
