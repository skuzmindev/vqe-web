# VQE Explorer

Interactive Streamlit dashboard for the VQE experiment scripts in [`vqe/`](vqe/).

- **`vqe/`** — the experiment scripts. They remain runnable standalone
  (`python vqe/vqe_1q_z_noise.py` still writes its PNGs) and stay the single
  source of truth for their own noise parameters.
- **`backend/app/scenarios.py`** — adapts those scripts to one interface.
- **`streamlit_app.py`** — the dashboard, calling `scenarios.py` in-process.

## Run it

From the repo root, in a venv:

```bash
.venv/bin/python -m pip install -r requirements.txt
```

```bash
.venv/bin/python -m streamlit run streamlit_app.py
```

That serves <http://localhost:8501>.

The readout error (`0`–`25%`) is the symmetric measurement bit-flip probability.
An empty seed is drawn per run and shown under the histogram, so any figure can
be regenerated exactly with **Pin seed**. VQE ignores both: it optimizes the
exact expectation and never draws shots.

Adding a scenario means adding one entry to `SCENARIOS` in
[`backend/app/scenarios.py`](backend/app/scenarios.py); the dashboard renders its
sliders from the parameter specs with no UI changes.

## Docker

```bash
docker build -f backend/Dockerfile -t vqe .
```

```bash
docker run -p 8000:8000 vqe
```

It has no auth and no limit on concurrent simulations, so keep it local.

## Checks

The simulation layer: one scenario per calling convention, the readout error
and seed controls, and the simulator-sharing invariant below.

```bash
cd backend && ../.venv/bin/python test_scenarios.py
```

The dashboard, driven headlessly through every button in all 9 scenarios:

```bash
.venv/bin/python test_streamlit_app.py
```

## Performance notes

Measured on 1–2 qubit scenarios (simulation only, before the move to Streamlit):

| | |
|---|---|
| Memory, idle | ~307 MB |
| Memory, all 9 scenarios exercised | ~334 MB (stable) |
| VQE run | < 1s (optimises against the exact statevector) |
| Histogram, heaviest scenario | ~5s |
| Landscape, 24 points | ~7s |
| Landscape, 120 points | ~35s |

Two things follow from this, and both are load-bearing:

- **Fake-backend simulators are shared across scenarios.** One
  `AerSimulator.from_backend(FakeSherbrooke)` costs ~58 MB, and Aer does not
  return that memory when released — so building one per scenario would add a
  few hundred MB that nothing can reclaim. `test_scenarios.py` asserts only two ever
  get built.
- **The noisy simulator is not cached.** It depends on the request's readout
  error, and rebuilding it costs 0.4 ms (1q) / 3.0 ms (2q) against ~300 ms per
  simulated point — so a cache keyed on the readout error would save ~1% and
  grow without bound.
