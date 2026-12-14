"""Independent numerical comparisons with S08 and with a separate CPU invocation."""

import json
import math
import subprocess
import sys

from boundaries import query

# docs/seeded-display.md, 800 volumes. Retain the published measurement precision.
FIRST = [-2_496_000, 1_872_000, 2_340_000]
SECOND = [-value for value in FIRST]
PUBLISHED = {
    "42": [(403, 29.983510, 4170.406, 84.048588), (451, 30.056174, 4171.733, 83.884952)],
    "43": [(403, 30.000526, 4170.814, 84.011424), (451, 29.992567, 4170.623, 84.028804)],
}


def check_inventory(state, inventory):
    # S07 scenario mass and S08 projection tolerance, docs/seeded-checks.md.
    mass = state["massKilograms"]
    energy = state["internalEnergyJoules"]
    assert math.isclose(mass, 5.0763445e24, rel_tol=16 * sys.float_info.epsilon), mass
    assert math.isfinite(energy) and energy > 0, energy
    if state["initialPointCount"] == 800 and state["step"] == "0":
        assert abs(energy - 1.8086372763e31) <= 5e20, energy
    totals = {"massKilograms": mass, "internalEnergyJoules": energy}
    # Internal energy exchanges with kinetic and potential energy. It is fixed within a revision.
    previous = inventory.setdefault(state["runIdentity"], {})
    assert previous.setdefault(state["revision"], totals) == totals, (state["runIdentity"], state["revision"], totals)


def check_height(reading):
    assert reading["heightZero"] == "equalVolumeSphere", reading
    acceleration = math.hypot(*reading["accelerationMetersPerSecondSquared"])
    assert abs(acceleration - reading["gravityMetersPerSecondSquared"]) <= 4 * math.ulp(acceleration), reading
    radius = reading["referenceRadiusMeters"]
    distance = math.dist(reading["positionMeters"], reading["centerOfMassMeters"])
    height = distance - radius
    assert abs(height - reading["signedHeightMeters"]) <= 4 * math.ulp(max(distance, radius)), reading


def site(game, state, position=FIRST, *, day_seconds=None):
    reading = query(game, state, positionMeters=position, day_seconds=day_seconds)
    assert reading["positionMeters"] == position and reading["occupied"], reading
    assert 0 <= int(reading["point"]) < int(state["pointCount"]), reading
    assert 0 <= reading["liquidMassPercent"] <= 100 and reading["components"], reading
    assert 0 < reading["ironMassPercent"] < 100 and reading["gravityMetersPerSecondSquared"] > 0, reading
    check_height(reading)
    mass = reading["massKilograms"]
    components = {component["name"]: component for component in reading["components"]}
    assert components.keys() == {"iron", "forsterite"}, components
    assert len(reading["cornersMeters"]) == 4 and len(reading["components"]) == 2, reading
    assert abs(math.fsum(item["massKilograms"] for item in components.values()) - mass) <= 2 * math.ulp(mass)
    for item in components.values():
        amount = item["massKilograms"]
        assert item["massFraction"] == amount / mass, item
        phases = item["solidMassKilograms"] + item["liquidMassKilograms"]
        assert abs(phases - amount) <= 4 * math.ulp(amount), item
    assert reading["ironMassPercent"] == 100 * components["iron"]["massFraction"], reading
    return reading


def probes(game, state):
    results = []
    for position, expected in zip((FIRST, SECOND), PUBLISHED[state["seed"]]):
        reading = site(game, state, position)
        results.append(reading)
        if state["step"] != "0":
            continue
        point, iron, temperature, pressure = expected
        assert reading["point"] == point, reading
        # One half of the last published digit plus binary conversion roundoff.
        for key, value, tolerance in (
            ("ironMassPercent", iron, 0.0000005),
            ("temperatureKelvin", temperature, 0.0005),
            ("pressurePascals", pressure * 1e9, 500),
            ("densityKilogramsPerCubicMeter", 5486.8254, 0.00005),
            ("depthMeters", 2_295_575.473, 0.0005),
        ):
            assert abs(reading[key] - value) <= tolerance + 2 * math.ulp(value), (key, reading[key], value, tolerance)
    return results


def vacuum(game, state, buried):
    # Sample vacuum beyond the actual faceted surface. Use the gap midpoint when the reference sphere lies outside it.
    radius = buried["referenceRadiusMeters"]
    center = buried["centerOfMassMeters"]
    distance = math.dist(buried["positionMeters"], center)
    surface = distance + buried["depthMeters"]
    outside = (surface + radius) / 2 if surface < radius else surface + 50_000
    position = [
        origin + (coordinate - origin) * outside / distance
        for origin, coordinate in zip(center, buried["positionMeters"])
    ]
    empty = query(game, state, positionMeters=position)
    check_height(empty)
    assert not empty["occupied"] and empty["depthMeters"] is None, empty
    if state["initialPointCount"] == 800 and state["step"] == "0":
        assert empty["signedHeightMeters"] < 0, (radius, surface, empty)
    assert empty.get("temperatureKelvin") is None and empty.get("point") is None, empty
    assert empty["gravityMetersPerSecondSquared"] > 0, empty
    return empty


def compare_engine(executable, directory, identity, reading, *, filename="engine.json"):
    configuration = [
        identity["seed"], identity["surfaceRefinements"], identity["stepCount"], identity["step"],
        *reading["positionMeters"], identity["mixingAmplitude"],
    ]
    command = [executable, "--planet-query", *map(str, configuration)]
    result = subprocess.run(command, check=True, stdout=subprocess.PIPE, timeout=320)
    (directory / filename).write_bytes(result.stdout)
    reference = json.loads(result.stdout)
    neighborhoods = reference.pop("neighborhoods", [])
    observed = {**identity, **reading}
    # Independent ratios may multiply by 100 before dividing. Preserve the same binary64 precision.
    for key in ("ironMassPercent", "liquidMassPercent"):
        expected = reference.pop(key)
        assert abs(observed[key] - expected) <= 4 * math.ulp(expected), (key, observed[key], expected)
    for key, expected in reference.items():
        assert observed[key] == expected, (key, observed[key], expected)
    return neighborhoods
