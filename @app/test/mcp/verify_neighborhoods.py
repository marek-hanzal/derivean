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

    verify_vacuum(client, surface["reading"])
    assert client.call("game_get_state") == state


def vacuum_position(reading):
    # A probe well beyond the starting body, with room for the largest inspector cube.
    # Whole metres keep the cube span exact when adding and subtracting the half-width.
    radius = reading["referenceRadiusMeters"]
    assert radius > 0 and math.isfinite(radius), reading
    return [0, 0, math.ceil(reading["centerOfMassMeters"][2] + 4 * radius + max(SCALES))]


def verify_vacuum(client, surface):
    # Center the cube 10 km beyond the convex surface along the radius. The cube still encloses the crossing.
    crossing = surface["positionMeters"]
    direction = [coordinate - center for coordinate, center in zip(crossing, surface["centerOfMassMeters"])]
    distance = math.hypot(*direction)
    position = {"positionMeters": [coordinate + 10_000 * component / distance
                                   for coordinate, component in zip(crossing, direction)]}
    just_outside = client.call("game_query", position)
    assert not just_outside["reading"]["occupied"], just_outside
    partly_occupied = read_neighborhood(client, position, SCALES[0], just_outside)
    assert 0 < partly_occupied["occupiedCubicMeters"] < partly_occupied["queryCubicMeters"], partly_occupied
    assert partly_occupied["massKilograms"] > 0 and partly_occupied["components"], partly_occupied

    position = {"positionMeters": vacuum_position(surface)}
    vacuum = client.call("game_query", position)
    assert not vacuum["reading"]["occupied"] and vacuum["reading"]["gravityMetersPerSecondSquared"] > 0
    for width in SCALES:
        empty = read_neighborhood(client, position, width, vacuum)
        assert empty["queryCubicMeters"] == (2 * width) ** 3, empty
        assert empty["occupiedCubicMeters"] == empty["massKilograms"] == empty["internalEnergyJoules"] == 0, empty
        assert empty["liquidMassKilograms"] == 0, empty
        assert empty["components"] == empty["contributions"] == [], empty
        for field in ("occupiedMeanDensityKilogramsPerCubicMeter", "massWeightedTemperatureKelvin",
                      "volumeWeightedPressurePascals", "liquidMassPercent"):
            assert empty[field] is None, (field, empty)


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
    fraction = 8 / point["volumeCubicMeters"]
    assert abs(contribution["fractionOfPoint"] - fraction) <= 8 * math.ulp(fraction), (contribution, fraction)
    point_liquid_mass = math.fsum(component["liquidMassKilograms"] for component in point["components"])
    expected = {
        "massKilograms": 8 * point["densityKilogramsPerCubicMeter"],
        "internalEnergyJoules": fraction * point["internalEnergyJoules"],
        "occupiedMeanDensityKilogramsPerCubicMeter": point["densityKilogramsPerCubicMeter"],
        "massWeightedTemperatureKelvin": point["temperatureKelvin"],
        "volumeWeightedPressurePascals": point["pressurePascals"],
        "liquidMassKilograms": fraction * point_liquid_mass,
        "liquidMassPercent": point["liquidMassPercent"],
    }
    # The independent computation takes rounded cell properties, a quotient and up to two component sums.
    for field, value in expected.items():
        tolerance = 8 * math.ulp(value)
        assert abs(cube[field] - value) <= tolerance, (field, cube[field], value, tolerance)
    assert [row["component"] for row in cube["components"]] == [row["component"] for row in point["components"]]
    for actual, component in zip(cube["components"], point["components"]):
        for field in ("massKilograms", "liquidMassKilograms", "solidMassKilograms"):
            value = fraction * component[field]
            # Reported solid mass subtracts the two rounded integrals for total and liquid mass.
            scale = fraction * component["massKilograms"] if field == "solidMassKilograms" else value
            tolerance = 8 * math.ulp(scale)
            assert abs(actual[field] - value) <= tolerance, (field, actual[field], value, tolerance, "kg")
        share = component["massFraction"]
        tolerance = 8 * math.ulp(share)
        assert abs(actual["massFraction"] - share) <= tolerance, (actual, share, tolerance)


def verify_inspector_neighborhoods(client, image):
    readings = image["neighborhoods"]
    assert tuple(reading["halfWidthMeters"] for reading in readings) == SCALES, readings
    point = client.call("game_query")
    assert point["reading"] == image["reading"]
    assert point["runIdentity"] == image["runIdentity"] and point["revision"] == image["revision"]
    for width, reading in zip(SCALES, readings):
        assert read_neighborhood(client, {}, width, point) == reading
