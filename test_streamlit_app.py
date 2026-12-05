"""Drives streamlit_app.py headlessly through every action in every scenario.

Run from the repo root:  .venv/bin/python test_streamlit_app.py
"""

from streamlit.testing.v1 import AppTest

at = AppTest.from_file("streamlit_app.py", default_timeout=120).run()
assert not at.exception, at.exception


def click(label: str) -> None:
    next(b for b in at.button if b.label == label).click().run()
    assert not at.exception, at.exception


next(s for s in at.slider if s.label == "Points").set_value(4).run()

for scenario_id in at.selectbox[0].options:
    # Switching scenario clears the previous scenario's results.
    at.selectbox[0].set_value(scenario_id).run()
    assert not at.exception and not at.metric, scenario_id

    click("Evaluate energy")
    assert [m.label for m in at.metric] == ["Exact", "Ideal", "Noisy", "Fake backend"]

    click("Run VQE")
    click("Load into sliders")
    assert all(s.min <= s.value <= s.max for s in at.slider), scenario_id

    click("Sweep landscape")
    click("Show histogram")
    at.number_input(key="seed").set_value(None).run()
    click("Pin seed")
    assert at.number_input(key="seed").value is not None

    # Evaluate, VQE, landscape and histogram each draw one chart or metric row.
    assert len(at.get("plotly_chart")) == 3, scenario_id
    print(f"  {scenario_id} ok")

print("ok")
