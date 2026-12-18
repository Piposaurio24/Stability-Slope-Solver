import copy
from pathlib import Path

import pytest

from slope import ModelError, load_model, model_from_dict

EXAMPLES = Path(__file__).resolve().parent.parent / "examples"

BASE = {
    "name": "test",
    "surface": [[0, 10], [20, 10], [60, 30], [100, 30]],
    "soils": {
        "clay": {"unit_weight": 115, "cohesion": 250, "friction_angle": 12},
        "sand": {"unit_weight": 125, "cohesion": 0, "friction_angle": 34},
    },
    "layers": [
        {"soil": "clay", "bottom": [[0, 5], [100, 5]]},
        {"soil": "sand"},
    ],
}


def base():
    """A valid two-layer model as a dict; tests break one thing at a time."""
    return copy.deepcopy(BASE)


# --- package and loading ---------------------------------------------------


def test_package_imports():
    # Placeholder modules for later steps must at least import.
    import slope
    import slope.methods.bishop
    import slope.methods.oms
    import slope.methods.spencer
    import slope.plot
    import slope.search
    import slope.slices  # noqa: F401

    assert slope.__version__


def test_examples_load():
    yaml_model = load_model(EXAMPLES / "homogeneous_dry.yaml")
    assert len(yaml_model.layers) == 1
    assert yaml_model.layers[0].soil.unit_weight == 120
    assert yaml_model.layers[0].soil.name == "Silty clay"

    json_model = load_model(EXAMPLES / "two_layer.json")
    assert [lyr.soil.name for lyr in json_model.layers] == ["Soft clay", "Dense sand"]

    wet = load_model(EXAMPLES / "water_and_surcharge.yaml")
    assert wet.water.kind == "piezometric_line"
    assert len(wet.loads) == 1


def test_name_defaults_to_file_stem(tmp_path):
    d = base()
    del d["name"]
    p = tmp_path / "my_slope.json"
    import json

    p.write_text(json.dumps(d))
    assert load_model(p).name == "my_slope"


def test_unsupported_extension(tmp_path):
    p = tmp_path / "slope.txt"
    p.write_text("{}")
    with pytest.raises(ModelError, match="unsupported file type"):
        load_model(p)


def test_one_soil_in_two_layers():
    d = base()
    d["layers"] = [
        {"soil": "clay", "bottom": [[0, 5], [100, 5]]},
        {"soil": "sand", "bottom": [[0, 0], [100, 0]]},
        {"soil": "clay"},
    ]
    m = model_from_dict(d)
    assert m.layers[0].soil is m.layers[2].soil


# --- geometry queries --------------------------------------------------------


def test_ground_elevation_interpolates():
    m = model_from_dict(base())
    assert m.ground_elevation(40) == pytest.approx(20)
    assert m.ground_elevation(0) == pytest.approx(10)
    with pytest.raises(ValueError):
        m.ground_elevation(101)


def test_soil_at():
    m = model_from_dict(base())
    assert m.soil_at(50, 20).name == "clay"
    assert m.soil_at(50, 0).name == "sand"
    assert m.soil_at(50, -1000).name == "sand"
    # A point on a boundary belongs to the layer below.
    assert m.soil_at(50, 5).name == "sand"
    # On the ground surface is fine; above it is not.
    assert m.soil_at(40, 20).name == "clay"
    with pytest.raises(ValueError, match="above the ground"):
        m.soil_at(40, 21)


def test_pinched_out_layer_is_skipped():
    d = base()
    d["layers"][0]["bottom"] = [[0, 10], [20, 10], [60, 30], [100, 30]]  # = surface
    m = model_from_dict(d)
    assert m.soil_at(50, 25).name == "sand"


def test_tan_phi():
    m = model_from_dict(base())
    assert m.layers[1].soil.tan_phi == pytest.approx(0.6745, abs=1e-4)


# --- validation --------------------------------------------------------------


@pytest.mark.parametrize(
    "mutate, message",
    [
        (lambda d: d.update(units="metric"), r"units: Input should be 'US' or 'SI'"),
        (lambda d: d.update(colour="red"), r"colour: unknown key"),
        (lambda d: d.pop("surface"), r"surface: missing"),
        (lambda d: d.update(surface=[[0, 0]]), r"surface: List should have at least 2 items"),
        (lambda d: d.update(surface=[[0, 0], [0, 5]]), r"surface: x values must be strictly increasing"),
        (lambda d: d.update(surface=[[0, 0, 1], [5, 5]]), r"surface\.0"),
        (lambda d: d.update(layers=[]), r"layers: List should have at least 1 item"),
        (lambda d: d.update(soils={}), r"soils: Dictionary should have at least 1 item"),
        (lambda d: d["soils"]["clay"].update(unit_weight=0), r"soils\.clay\.unit_weight: .*greater than 0"),
        (lambda d: d["soils"]["clay"].update(cohesion=-1), r"soils\.clay\.cohesion: .*greater than or equal to 0"),
        (lambda d: d["soils"]["clay"].update(friction_angle=90), r"soils\.clay\.friction_angle: .*less than 90"),
        (lambda d: d["soils"]["clay"].update(cohesion=0, friction_angle=0), r"no strength"),
        (lambda d: d["soils"]["clay"].update(cohesion="300"), r"soils\.clay\.cohesion: .*valid number"),
        (lambda d: d["soils"]["clay"].update(cohesion=True), r"soils\.clay\.cohesion: .*valid number"),
        (lambda d: d["soils"]["clay"].update(cohesion=float("nan")), r"soils\.clay\.cohesion: .*finite"),
        (lambda d: d["soils"]["clay"].update(cohesion_psf=1), r"soils\.clay\.cohesion_psf: unknown key"),
        (lambda d: d["layers"][1].update(soil="gravel"), r"soil 'gravel' is not defined under 'soils'"),
        (lambda d: d["layers"][0].pop("bottom"), r"needs a 'bottom'"),
        (lambda d: d["layers"][1].update(bottom=[[0, 0], [100, 0]]), r"last layer must not"),
        (lambda d: d["layers"][0].update(bottom=[[10, 5], [100, 5]]), r"span the whole"),
        (lambda d: d["layers"][0].update(bottom=[[0, 15], [100, 15]]), r"rises above the ground"),
        (lambda d: d.update(base=10), r"base: y = 10 ft must be below the lowest point of the surface, y = 10 ft"),
        (lambda d: d.update(base="0"), r"base: .*valid number"),
        (lambda d: d.update(base=6), r"layers\.0 \(clay\): bottom goes below the base \(y = 6 ft\) at x = 0 ft"),
    ],
)
def test_invalid_models_are_rejected(mutate, message):
    d = base()
    mutate(d)
    with pytest.raises(ModelError, match=message):
        model_from_dict(d)


def test_not_a_mapping():
    with pytest.raises(ModelError, match="must be a mapping"):
        model_from_dict([1, 2, 3])


def test_every_problem_is_reported_at_once():
    d = base()
    d["soils"]["clay"]["unit_weight"] = -1
    d["soils"]["sand"]["friction_angle"] = 95
    d["typo"] = 1
    with pytest.raises(ModelError) as exc:
        model_from_dict(d)
    msg = str(exc.value)
    assert msg.startswith("the input has 3 problems")
    for where in ("soils.clay.unit_weight", "soils.sand.friction_angle", "typo"):
        assert where in msg


def test_model_base():
    d = base()
    assert model_from_dict(d).base is None
    d["base"] = 5  # may coincide with a layer bottom
    assert model_from_dict(d).base == 5
    d["units"] = "SI"
    assert model_from_dict(d).base == pytest.approx(5 / 0.3048)


def test_boundary_crossing_between_layers():
    d = base()
    d["soils"]["silt"] = {"unit_weight": 110, "cohesion": 100, "friction_angle": 25}
    d["layers"] = [
        {"soil": "clay", "bottom": [[0, 5], [100, 5]]},
        {"soil": "silt", "bottom": [[0, 0], [100, 8]]},  # rises above the clay's bottom near x=100
        {"soil": "sand"},
    ]
    with pytest.raises(ModelError, match=r"rises above the bottom of layers\.0 \(clay\)"):
        model_from_dict(d)


# --- units -------------------------------------------------------------------


def test_si_input_is_converted_to_us():
    d = base()
    d["units"] = "SI"
    d["surface"] = [[0, 0], [10, 0], [30, 10], [50, 10]]  # m
    d["layers"][0]["bottom"] = [[0, -3.048], [50, -3.048]]
    d["soils"]["clay"].update(unit_weight=20.0, cohesion=10.0)  # kN/m3, kPa
    m = model_from_dict(d)
    assert m.surface[2] == pytest.approx([30 / 0.3048, 10 / 0.3048])
    assert m.layers[0].bottom[0, 1] == pytest.approx(-10.0)
    clay = m.layers[0].soil
    assert clay.unit_weight == pytest.approx(127.32, abs=0.01)  # 20 kN/m3 in pcf
    assert clay.cohesion == pytest.approx(208.85, abs=0.01)  # 10 kPa in psf
    assert clay.friction_angle == 12  # angles are not converted
    assert m.layers[1].soil.cohesion == 0


def test_si_error_messages_use_metres():
    d = base()
    d["units"] = "SI"
    d["layers"][0]["bottom"] = [[10, 5], [100, 5]]
    with pytest.raises(ModelError, match=r"x = 0 to 100 m$"):
        model_from_dict(d)


# --- benchmark cases -----------------------------------------------------------

VALIDATION = Path(__file__).resolve().parent.parent / "validation"


@pytest.mark.parametrize("path", sorted([*EXAMPLES.glob("*.yaml"), *EXAMPLES.glob("*.json")]), ids=lambda p: p.name)
def test_every_example_loads(path):
    """Every example, the benchmark inputs among them, is a valid input file."""
    m = load_model(path)
    assert m.layers


def test_benchmark_table_points_at_real_cases():
    import yaml

    table = yaml.safe_load((VALIDATION / "benchmarks.yaml").read_text(encoding="utf-8"))
    ids = [case["id"] for case in table["cases"]]
    assert len(ids) == len(set(ids))
    for case in table["cases"]:
        assert (VALIDATION / case["model"]).is_file(), case["id"]


def test_benchmark_water_fits_the_input_format():
    import yaml

    table = yaml.safe_load((VALIDATION / "benchmarks.yaml").read_text(encoding="utf-8"))
    for case in table["cases"]:
        water = case["water"]
        if water is None or water.get("piezometric_line", "") is None:  # dry, or a line not yet digitized
            continue
        data = yaml.safe_load((VALIDATION / case["model"]).read_text(encoding="utf-8"))
        model = model_from_dict({**data, "water": water})
        assert model.water.kind != "dry", case["id"]
