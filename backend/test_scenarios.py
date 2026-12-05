#!/usr/bin/env python3
"""Self-check for app/scenarios.py: one scenario per calling convention.

Run from backend/:  python test_scenarios.py
"""

from app import scenarios as sc

# One per family: scalar / pair / pair+coefficient / 2-qubit.
CASES = ["1q_z", "1q_x_plus_z", "1q_b_dot_z", "2q_zz"]


def test_scenarios():
    assert len(sc.SCENARIOS) == 9, f"expected 9 scenarios, got {len(sc.SCENARIOS)}"
    assert sc.SCENARIOS["1q_z"].coefficient is None
    assert sc.SCENARIOS["1q_b_dot_z"].coefficient.name == "B"
    assert len(sc.SCENARIOS["2q_zz"].params) == 8


def test_fake_simulators_are_shared():
    """Each fake device must be built once, not once per scenario.

    A FakeSherbrooke-backed AerSimulator costs ~58 MB and Aer does not release
    it, so building one per scenario would add a few hundred MB that nothing
    can reclaim for the rest of the process's life.
    """
    for scenario in sc.SCENARIOS.values():
        sc.simulators(scenario.id)

    distinct = {id(sc.simulators(s.id).fake) for s in sc.SCENARIOS.values()}
    assert len(distinct) == 2, (
        f"expected 2 shared fake simulators (Manila + Sherbrooke), got {len(distinct)}"
    )
    assert len(sc._FAKE_SIMULATORS) == 2, sc._FAKE_SIMULATORS.keys()


def test_readout_error_and_seed():
    """The readout knob must move the noisy series, and only the noisy series.

    The seed guard matters most: handing one seed to all 20 repetitions would
    make them identical and silently collapse every error bar to zero.
    """
    scenario = sc.SCENARIOS["1q_z"]

    def hist(readout_p, seed):
        return sc.histogram(scenario, [3.14159265], None, readout_p, seed)

    quiet, loud = hist(0.0, 3), hist(0.25, 3)
    assert loud["noisy"]["mean"][0] > quiet["noisy"]["mean"][0] + 0.2, (
        f"readout error did not move the noisy series: "
        f"{quiet['noisy']['mean'][0]} -> {loud['noisy']['mean'][0]}"
    )
    assert quiet["fake"]["mean"] == loud["fake"]["mean"], (
        "readout error leaked into the fake backend, which must stay a device snapshot"
    )

    seeded = hist(0.15, 7)
    assert seeded == hist(0.15, 7), "same seed gave a different result"

    # Not "ideal": at theta = pi the noiseless state is exactly |1>, so every
    # shot agrees and its std is legitimately 0, seeded or not.
    for series in ("noisy", "fake"):
        assert all(std > 0 for std in seeded[series]["std"]), (
            f"{series} error bars collapsed: seeding must not make the "
            f"repetitions identical ({seeded[series]['std']})"
        )

    # An omitted seed is still drawn, so the run can be repeated afterwards.
    drawn = sc.resolve_seed(None)
    assert isinstance(drawn, int) and drawn >= 0, drawn
    # The default readout error is the script's own constant.
    assert sc.readout_default(scenario) == 0.20, sc.readout_default(scenario)


def check(scenario_id):
    scenario = sc.SCENARIOS[scenario_id]
    defaults = [p.default for p in scenario.params]
    coefficient = scenario.coefficient.default if scenario.coefficient else None

    energies = sc.all_energies(scenario, defaults, coefficient)
    for key in ("exact", "ideal_sampled", "noisy_sampled", "fake_sampled"):
        assert isinstance(energies[key], float), (scenario_id, key, energies)

    land = sc.landscape(scenario, 0, defaults, coefficient, n_points=6)
    assert len(land["x"]) == 6 and len(land["exact"]) == 6, land

    result = sc.run_vqe(scenario, defaults, coefficient)
    target = result["true_ground_energy"]
    assert abs(result["optimal_energy"] - target) < 1e-3, (
        f"{scenario_id}: VQE reached {result['optimal_energy']:.6f}, expected {target}"
    )
    assert len(result["optimal_params"]) == len(defaults)
    assert result["iterations"] == len(result["history"]) > 0

    hist = sc.histogram(scenario, defaults, coefficient)
    n = 2**scenario.n_qubits
    assert len(hist["bitstrings"]) == n, hist["bitstrings"]
    for series in ("exact", "ideal", "noisy", "fake"):
        probs = hist[series] if series == "exact" else hist[series]["mean"]
        assert len(probs) == n
        assert abs(sum(probs) - 1.0) < 1e-6, f"{scenario_id}/{series} sums to {sum(probs)}"

    print(
        f"  {scenario_id:<16} VQE {result['optimal_energy']:+.6f} "
        f"(target {target:+.4f}, {result['iterations']} iters)"
    )


if __name__ == "__main__":
    test_scenarios()
    test_fake_simulators_are_shared()
    test_readout_error_and_seed()
    print("metadata + simulator sharing + readout/seed OK\n")
    for scenario_id in CASES:
        check(scenario_id)
    print("\nAll checks passed.")
