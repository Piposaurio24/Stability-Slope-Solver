"""The demo notebook runs as it is (step 15): its code cells, in order, without Jupyter."""

import json
import sys
import types
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
NOTEBOOK = ROOT / "examples" / "demo.ipynb"


def test_demo_notebook_runs(monkeypatch):
    try:
        import IPython.display  # noqa: F401
    except ImportError:  # the last cell shows a table with IPython's Markdown; a plain string will do here
        display = types.ModuleType("IPython.display")
        display.Markdown = str
        monkeypatch.setitem(sys.modules, "IPython", types.ModuleType("IPython"))
        monkeypatch.setitem(sys.modules, "IPython.display", display)
    monkeypatch.chdir(ROOT)

    cells = json.loads(NOTEBOOK.read_text(encoding="utf-8"))["cells"]
    sources = ["".join(c["source"]) for c in cells if c["cell_type"] == "code"]
    assert sources and not any(line.lstrip().startswith(("%", "!")) for s in sources for line in s.splitlines())
    namespace: dict = {}
    try:
        for source in sources:
            exec(compile(source, str(NOTEBOOK), "exec"), namespace)
    finally:
        plt.close("all")

    assert abs(namespace["bishop"].fs - 1.403) < 0.002
    assert abs(namespace["fs"]["bishop"][5] - 1.759) < 0.002  # ru = 0.25
