"""The command line, slope run (step 14)."""

import json
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from slope import __version__
from slope.cli import main

ROOT = Path(__file__).resolve().parent.parent
EXAMPLES = ROOT / "examples"
FK = str(EXAMPLES / "fredlund_krahn_1977.yaml")
FK_CIRCLE = ["--circle", "120", "90", "80"]


def run_json(capsys, *args) -> tuple[int, dict]:
    code = main(["run", *args, "--json"])
    return code, json.loads(capsys.readouterr().out)


def test_version(capsys):
    with pytest.raises(SystemExit) as e:
        main(["--version"])
    assert e.value.code == 0
    assert capsys.readouterr().out.strip() == f"slope {__version__}"


def test_given_circle_table(capsys):
    """Fredlund & Krahn on their circle: the step 12 values, one row per method."""
    assert main(["run", FK, *FK_CIRCLE, "--no-figures"]) == 0
    out = capsys.readouterr().out
    assert "given circle · 30 slices" in out
    for name, fs in (("Ordinary", "1.927"), ("Bishop", "2.076"), ("Spencer", "2.072")):
        line = next(ln for ln in out.splitlines() if ln.startswith(name))
        assert fs in line and "120.00" in line
    assert "interslice force angle" in out


def test_json_and_method_choice(capsys):
    code, data = run_json(capsys, FK, *FK_CIRCLE, "-m", "spencer,bishop", "--no-figures")
    assert code == 0
    assert list(data["methods"]) == ["bishop", "spencer"]  # the usual order, whatever the order asked
    assert data["methods"]["bishop"]["fs"] == pytest.approx(2.076, abs=5e-4)
    assert data["methods"]["spencer"]["circle"] == {"xc": 120.0, "yc": 90.0, "radius": 80.0}
    assert data["slip_surface"] == "given circle" and data["figures"] == []


def test_si_file_lengths_in_metres(capsys):
    """An SI file takes and reports lengths in m: Slide's Bishop circle for ACADS 1(a) gives Slide's F."""
    code, data = run_json(
        capsys,
        str(EXAMPLES / "acads_1a.yaml"),
        "--circle",
        "29.104",
        "55.527",
        "30.527",
        "-m",
        "bishop",
        "--no-figures",
    )
    assert code == 0 and data["length_unit"] == "m"
    bishop = data["methods"]["bishop"]
    assert bishop["fs"] == pytest.approx(0.987, rel=3e-3)
    assert bishop["circle"]["radius"] == pytest.approx(30.527)


def test_ru_example_is_the_fk_slope_with_ru():
    """examples/fredlund_krahn_1977_ru.yaml differs from the base file only in its water block."""
    base = yaml.safe_load(Path(FK).read_text(encoding="utf-8"))
    ru = yaml.safe_load((EXAMPLES / "fredlund_krahn_1977_ru.yaml").read_text(encoding="utf-8"))
    assert ru.pop("water") == {"ru": 0.25}
    ru.pop("name"), base.pop("name")
    assert ru == base


def test_search_and_figures(capsys, tmp_path):
    """A search saves the cross-section and the F map, as PNG and SVG."""
    case = str(EXAMPLES / "homogeneous_dry.yaml")
    code, data = run_json(capsys, case, "-m", "bishop", "-o", str(tmp_path))
    assert code == 0 and data["slip_surface"] == "search"
    bishop = data["methods"]["bishop"]
    assert 1.0 < bishop["fs"] < 3.0 and bishop["circles_tried"] > 100
    names = sorted(Path(p).name for p in data["figures"])
    assert names == [f"homogeneous_dry_{k}.{s}" for k in ("cross_section", "fs_map") for s in ("png", "svg")]
    assert all(Path(p).stat().st_size > 1000 for p in data["figures"])


def test_given_circle_saves_the_cross_section_only(capsys, tmp_path):
    code, data = run_json(capsys, FK, *FK_CIRCLE, "-m", "bishop", "-o", str(tmp_path))
    assert code == 0
    assert sorted(Path(p).name for p in data["figures"]) == [
        "fredlund_krahn_1977_cross_section.png",
        "fredlund_krahn_1977_cross_section.svg",
    ]


def test_circle_that_misses_the_slope(capsys):
    """No answer on the circle: the row says why and the exit status is 1."""
    assert main(["run", FK, "--circle", "500", "500", "10", "--no-figures"]) == 1
    out = capsys.readouterr().out
    assert out.count("no answer") == 3


def test_bad_input_file(capsys, tmp_path):
    bad = tmp_path / "bad.yaml"
    bad.write_text("surface: [[0, 0], [10, 0]]\nsoils: {}\nlayers: []\n", encoding="utf-8")
    assert main(["run", str(bad)]) == 2
    err = capsys.readouterr().err
    assert err.startswith(f"slope: {bad}:") and "soils" in err


def test_missing_file(capsys):
    assert main(["run", "no_such_case.yaml"]) == 2
    assert "no_such_case.yaml" in capsys.readouterr().err


@pytest.mark.parametrize(
    "args",
    [
        ["-m", "janbu"],
        ["--slices", "1"],
        ["--circle", "120", "90", "-5"],
        ["--grid", "10", "0", "0", "10"],
        ["--grid", "0", "10", "0", "10", *FK_CIRCLE],
    ],
)
def test_bad_options(args, capsys):
    with pytest.raises(SystemExit) as e:
        main(["run", FK, *args, "--no-figures"])
    assert e.value.code == 2
    assert "error:" in capsys.readouterr().err


def test_no_command(capsys):
    assert main([]) == 2
    assert "run" in capsys.readouterr().out


def test_python_dash_m():
    """python -m slope is the same command."""
    done = subprocess.run([sys.executable, "-m", "slope", "--version"], capture_output=True, text=True, check=True)
    assert done.stdout.strip() == f"slope {__version__}"
