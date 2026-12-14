"""Check both scales against the submitted inspector and a uniform volume reference."""

import math


SCALES = (100_000, 500_000)


def verify_neighborhood_schemas(schemas):
    width = schemas["game_query"]["properties"]["halfWidthMeters"]
    assert width["type"] == "number" and width["exclusiveMinimum"] == 0
    assert "halfWidthMeters" not in schemas["game_set_view"]["properties"]


def verify_neighborhoods(client, state, site, surface):
    assert "neighborhoods" not in surface
    for width in (0, -1, True, None, "100000"):
        client.call("game_query", {**site, "halfWidthMeters": width}, expect_error=True)
    client.call("game_query", {**site, "halfWidthMeters": 1e-300}, expect_error=True)
    near, far = [read_neighborhood(client, site, width, surface) for width in SCALES]
    for reading in (near, far):
        assert 0 < reading["occupiedCubicMeters"] < reading["queryCubicMeters"], reading
    assert near["occupiedCubicMeters"] < far["occupiedCubicMeters"], (near, far)
    assert near["massKilograms"] < far["massKilograms"], (near, far)

    position = {"positionMeters": [math.fsum(axis) / 4 for axis in zip(*surface["reading"]["cornersMeters"])]}
    center = client.call("game_query", position)
    assert center["reading"]["point"] == surface["reading"]["point"], (center, surface)
    cube = read_neighborhood(client, position, 1, center)
    verify_uniform_cube(cube, center["reading"])

    position = {"positionMeters": [0, 0, 20_000_000]}
    vacuum = client.call("game_query", position)
    empty = read_neighborhood(client, position, SCALES[-1], vacuum)
    assert not vacuum["reading"]["occupied"] and vacuum["reading"]["gravityMetersPerSecondSquared"] > 0
    assert empty["queryCubicMeters"] == (2 * SCALES[-1]) ** 3
    assert empty["occupiedCubicMeters"] == empty["massKilograms"] == empty["internalEnergyJoules"] == 0
    assert empty["components"] == []
    for field in ("occupiedMeanDensityKilogramsPerCubicMeter", "massWeightedTemperatureKelvin",
                  "volumeWeightedPressurePascals", "liquidMassPercent"):
        assert empty[field] is None, (field, empty)
    assert client.call("game_get_state") == state


def read_neighborhood(client, site, width, point):
    volume = client.call("game_query", {**site, "halfWidthMeters": width})
    readings = volume.pop("neighborhoods")
    assert len(readings) == 1 and volume == point, (volume, point, readings)
    reading = readings[0]
    assert reading["halfWidthMeters"] == width, reading
    center = point["reading"]["positionMeters"]
    assert reading["lowerMeters"] == [coordinate - width for coordinate in center], reading
    assert reading["upperMeters"] == [coordinate + width for coordinate in center], reading
    return reading


def verify_uniform_cube(cube, point):
    assert cube["queryCubicMeters"] == cube["occupiedCubicMeters"] == 8, cube
    contribution, = cube["contributions"]
    assert contribution["point"] == point["point"] and contribution["occupiedCubicMeters"] == 8, contribution
    expected = {
        "massKilograms": 8 * point["densityKilogramsPerCubicMeter"],
        "internalEnergyJoules": 8 * point["internalEnergyJoules"] / point["volumeCubicMeters"],
        "occupiedMeanDensityKilogramsPerCubicMeter": point["densityKilogramsPerCubicMeter"],
        "massWeightedTemperatureKelvin": point["temperatureKelvin"],
        "volumeWeightedPressurePascals": point["pressurePascals"],
        "liquidMassPercent": point["liquidMassPercent"],
    }
    # The independent computation takes rounded cell properties, a quotient and up to two component sums.
    for field, value in expected.items():
        tolerance = 8 * math.ulp(value)
        assert abs(cube[field] - value) <= tolerance, (field, cube[field], value, tolerance)
    assert [row["component"] for row in cube["components"]] == [row["component"] for row in point["components"]]
    for actual, component in zip(cube["components"], point["components"]):
        for field in ("massKilograms", "liquidMassKilograms"):
            value = 8 * component[field] / point["volumeCubicMeters"]
            tolerance = 8 * math.ulp(value)
            assert abs(actual[field] - value) <= tolerance, (field, actual[field], value, tolerance, "kg")


def verify_inspector_neighborhoods(client, image):
    readings = image["neighborhoods"]
    assert tuple(reading["halfWidthMeters"] for reading in readings) == SCALES, readings
    point = client.call("game_query")
    assert point["reading"] == image["reading"]
    assert point["runIdentity"] == image["runIdentity"] and point["revision"] == image["revision"]
    for width, reading in zip(SCALES, readings):
        assert read_neighborhood(client, {}, width, point) == reading
