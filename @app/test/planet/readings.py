"""Independent numerical comparisons with S08 and with a separate CPU invocation."""

import json
import math
import subprocess

from boundaries import query

# docs/seeded-display.md, 800 volumes. Retain the published measurement precision.
FIRST = [-2_496_000, 1_872_000, 2_340_000]
SECOND = [-value for value in FIRST]
PUBLISHED = {
    "42": [(403, 29.983510, 4170.406, 84.048588), (451, 30.056174, 4171.733, 83.884952)],
    "43": [(403, 30.000526, 4170.814, 84.011424), (451, 29.992567, 4170.623, 84.028804)],
}


def check_height(reading):
    radius = reading["referenceRadiusMeters"]
    distance = math.dist(reading["positionMeters"], reading["centerOfMassMeters"])
    height = distance - radius
    assert abs(height - reading["signedHeightMeters"]) <= 4 * math.ulp(max(distance, radius)), reading


def site(game, state, position=FIRST):
    reading = query(game, state, positionMeters=position)
    assert reading["positionMeters"] == position and reading["occupied"], reading
    assert 0 <= int(reading["point"]) < int(state["pointCount"]), reading
    assert 0 <= reading["liquidMassPercent"] <= 100 and reading["components"], reading
    assert 0 < reading["ironMassPercent"] < 100 and reading["gravityMetersPerSecondSquared"] > 0, reading
    check_height(reading)
    return reading


def probes(game, state):
    results = []
    for position, expected in zip((FIRST, SECOND), PUBLISHED[state["seed"]]):
        reading = site(game, state, position)
        point, iron, temperature, pressure = expected
        assert int(reading["point"]) == point, reading
        # One half of the last published digit plus binary conversion roundoff.
        for key, value, tolerance in (
            ("ironMassPercent", iron, 0.0000005),
            ("temperatureKelvin", temperature, 0.0005),
            ("pressurePascals", pressure * 1e9, 500),
            ("densityKilogramsPerCubicMeter", 5486.8254, 0.00005),
            ("depthMeters", 2_295_575.473, 0.0005),
        ):
            assert abs(reading[key] - value) <= tolerance + 2 * math.ulp(value), (key, reading[key], value, tolerance)
        results.append(reading)
    return results


def vacuum(game, state, buried):
    # A lies under a face inside the equal-volume sphere. Choose the middle of the measured gap.
    radius = buried["referenceRadiusMeters"]
    center = buried["centerOfMassMeters"]
    distance = math.dist(buried["positionMeters"], center)
    surface = distance + buried["depthMeters"]
    assert surface < radius, buried
    middle = (surface + radius) / 2
    position = [
        origin + (coordinate - origin) * middle / distance
        for origin, coordinate in zip(center, buried["positionMeters"])
    ]
    empty = query(game, state, positionMeters=position)
    check_height(empty)
    assert not empty["occupied"] and empty["signedHeightMeters"] < 0 and empty["depthMeters"] is None, empty
    assert empty.get("temperatureKelvin") is None and empty.get("point") is None, empty
    assert empty["gravityMetersPerSecondSquared"] > 0, empty
    return empty


def compare_engine(executable, directory, identity, reading):
    command = [executable, "--planet-query", "42", "1", "8", "0", *map(str, FIRST)]
    result = subprocess.run(command, check=True, stdout=subprocess.PIPE, timeout=240)
    (directory / "engine.json").write_bytes(result.stdout)
    reference = json.loads(result.stdout)
    observed = {**identity, **reading}
    # Independent ratios may multiply by 100 before dividing. Preserve the same binary64 precision.
    for key in ("ironMassPercent", "liquidMassPercent"):
        expected = reference.pop(key)
        assert abs(observed[key] - expected) <= 4 * math.ulp(expected), (key, observed[key], expected)
    for key, expected in reference.items():
        assert observed[key] == expected, (key, observed[key], expected)
