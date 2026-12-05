"""Streamlit version of the VQE dashboard: calls backend/app/scenarios.py in-process.

Run from the repo root:  streamlit run streamlit_app.py
"""

from __future__ import annotations

import plotly.graph_objects as go
import streamlit as st

from backend.app import scenarios as sc

COLORS = {
    "exact": "#4c8dd8",
    "ideal": "#3fa16b",
    "noisy": "#e0603f",
    "fake": "#9b7fd4",
    "target": "#e05252",
}
READOUT_STEPS = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25]

st.set_page_config(page_title="VQE Explorer", layout="wide")
state = st.session_state
state.setdefault("results", {})
state.setdefault("seed", None)

def pct(value: float) -> str:
    return f"{round(value * 100)}%"


def clear_results() -> None:
    state.results = {}


def param_key(scenario: sc.Scenario, spec) -> str:
    # Per-scenario keys, so each scenario's sliders start at its own defaults.
    return f"{scenario.id}:{spec.name}"


def load_params(scenario: sc.Scenario, values: list[float]) -> None:
    for spec, value in zip(scenario.params, values):
        # COBYLA is unbounded; angles are 2π-periodic, so wrap into the slider range.
        state[param_key(scenario, spec)] = spec.min + (value - spec.min) % (spec.max - spec.min)


def pin_seed(seed: int) -> None:
    state.seed = seed


def with_target(fig: go.Figure, energy: float, title: str, x_title: str) -> go.Figure:
    fig.add_hline(y=energy, line={"color": COLORS["target"], "width": 1.5, "dash": "dash"})
    fig.update_layout(
        title=title,
        xaxis_title=x_title,
        yaxis_title="⟨H⟩",
        legend={"orientation": "h", "y": -0.22},
    )
    return fig


# --- Sidebar: controls ---------------------------------------------------------
with st.sidebar:
    scenario_id = st.selectbox(
        "Scenario",
        list(sc.SCENARIOS),
        format_func=lambda sid: sc.SCENARIOS[sid].label,
        on_change=clear_results,
    )
    scenario = sc.SCENARIOS[scenario_id]

    coefficient = None
    if scenario.coefficient:
        c = scenario.coefficient
        state.setdefault(f"{scenario.id}:{c.name}", c.default)
        coefficient = st.slider(c.label, c.min, c.max, key=f"{scenario.id}:{c.name}", format="%.3f")

    st.subheader("Ansatz parameters")
    # Defaults go through session state, not value=, because load_params writes these keys too.
    for p in scenario.params:
        state.setdefault(param_key(scenario, p), p.default)
    params = [
        st.slider(p.label, p.min, p.max, key=param_key(scenario, p), format="%.3f")
        for p in scenario.params
    ]

    st.subheader("Noise")
    readout_error = st.select_slider("Readout error", READOUT_STEPS, value=0.05, format_func=pct)
    seed_input = st.number_input("Seed", min_value=0, step=1, placeholder="auto", key="seed")

    st.subheader("Sweep")
    sweep_index = st.selectbox(
        "Parameter", range(len(scenario.params)), format_func=lambda i: scenario.params[i].label
    )
    n_points = st.slider("Points", 4, 120, 24, step=4)

    cols = st.columns(2)
    actions = {
        "evaluate": cols[0].button("Evaluate energy", width="stretch"),
        "vqe": cols[1].button("Run VQE", width="stretch"),
        "landscape": cols[0].button("Sweep landscape", width="stretch"),
        "histogram": cols[1].button("Show histogram", width="stretch"),
    }

# --- Actions -------------------------------------------------------------------
# An empty seed is drawn here and shown, so any run can be repeated.
seed = sc.resolve_seed(None if seed_input is None else int(seed_input))
sampling = {"readout_error": readout_error, "seed": seed}
results = state.results


if actions["evaluate"]:
    with st.spinner("Evaluating…"):
        results["energies"] = sc.all_energies(scenario, params, coefficient, readout_error, seed)
if actions["vqe"]:
    with st.spinner("Optimizing…"):
        results["vqe"] = sc.run_vqe(scenario, params, coefficient)
if actions["landscape"]:
    with st.spinner("Sweeping…"):
        results["landscape"] = {
            **sc.landscape(scenario, sweep_index, params, coefficient, n_points, readout_error, seed),
            **sampling,
            "sweep_label": scenario.params[sweep_index].label,
            "ground": scenario.ground_energy(coefficient),
        }
if actions["histogram"]:
    with st.spinner("Sampling…"):
        results["histogram"] = {
            **sc.histogram(scenario, params, coefficient, readout_error, seed),
            **sampling,
        }

# --- Results -------------------------------------------------------------------
ground = scenario.ground_energy(coefficient)
st.title("Variational Quantum Eigensolver")
st.caption(
    f"{scenario.hamiltonian} · {scenario.n_qubits} qubit{'s' if scenario.n_qubits > 1 else ''}"
    f" · true ground state {ground:.4f}"
)

if not results:
    st.info("Pick a scenario, set the parameters, then run one of the actions.")

if energies := results.get("energies"):
    for col, (label, key) in zip(
        st.columns(4),
        [("Exact", "exact"), ("Ideal", "ideal_sampled"), ("Noisy", "noisy_sampled"), ("Fake backend", "fake_sampled")],
    ):
        col.metric(label, f"{energies[key]:.6f}")

if vqe := results.get("vqe"):
    fig = go.Figure(
        go.Scatter(
            y=[point["energy"] for point in vqe["history"]],
            name="⟨H⟩",
            mode="lines+markers",
            line={"color": COLORS["exact"], "width": 1.5},
            marker={"size": 4},
        )
    )
    with_target(
        fig,
        vqe["true_ground_energy"],
        f"Convergence — {vqe['iterations']} iterations, final ⟨H⟩ = {vqe['optimal_energy']:.6f}",
        "Optimizer iteration",
    )
    fig.add_annotation(
        xref="paper", x=1, y=vqe["true_ground_energy"], xanchor="right", yanchor="bottom",
        text=f"true ground state {vqe['true_ground_energy']:.4f}", showarrow=False,
        font={"color": COLORS["target"], "size": 11},
    )
    st.plotly_chart(fig)
    left, right = st.columns([4, 1])
    left.caption("optimal: " + ", ".join(f"{v:.4f}" for v in vqe["optimal_params"]))
    right.button("Load into sliders", on_click=load_params, args=(scenario, vqe["optimal_params"]))

if land := results.get("landscape"):
    fig = go.Figure()
    for key, name, color, dash in [
        ("exact", "Exact (statevector)", COLORS["exact"], True),
        ("ideal_sampled", "Sampled — ideal", COLORS["ideal"], False),
        ("noisy_sampled", f"Sampled — noisy (readout {pct(land['readout_error'])})", COLORS["noisy"], False),
        ("fake_sampled", "Sampled — fake backend", COLORS["fake"], False),
    ]:
        fig.add_scatter(
            x=land["x"], y=land[key], name=name,
            mode="lines" if dash else "lines+markers",
            line={"color": color, "width": 2.5 if dash else 1.5},
            marker={"size": 5},
        )
    st.plotly_chart(
        with_target(fig, land["ground"], f"Energy landscape — {scenario.hamiltonian}", f"{land['sweep_label']} [rad]")
    )

if hist := results.get("histogram"):
    labels = [f"|{bits}⟩" for bits in hist["bitstrings"]]
    fig = go.Figure()
    fig.add_bar(x=labels, y=hist["exact"], name="Exact (statevector)", marker_color=COLORS["exact"])
    for key, name in [
        ("ideal", "Ideal"),
        ("noisy", f"Noisy — readout {pct(hist['readout_error'])}"),
        ("fake", "Fake backend"),
    ]:
        fig.add_bar(
            x=labels, y=hist[key]["mean"], name=name, marker_color=COLORS[key],
            error_y={"type": "data", "array": hist[key]["std"], "visible": True, "color": "#8b949e", "thickness": 1.5},
        )
    fig.update_layout(
        title=f"Measurement outcomes — mean ± std over {hist['n_reps']} × {hist['n_shots']} shots",
        barmode="group",
        yaxis={"title": "Probability", "range": [0, 1.05]},
        legend={"orientation": "h", "y": -0.22},
    )
    st.plotly_chart(fig)
    left, right = st.columns([4, 1])
    left.caption(
        f"leakage into |{hist['bitstrings'][0]}⟩ — noisy {hist['noisy']['mean'][0] * 100:.1f}%"
        f" · fake {hist['fake']['mean'][0] * 100:.1f}% · readout {pct(hist['readout_error'])}"
        f" · seed {hist['seed']}"
    )
    right.button("Pin seed", on_click=pin_seed, args=(hist["seed"],))
