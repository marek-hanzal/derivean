"""Check the material and thermal integrals exposed for two cubes in one revision."""

import math
from fractions import Fraction

from boundaries import query_reply

HALF_WIDTHS = (100_000, 500_000)


def assert_near(label, key, actual, expected, tolerance):
    assert math.isfinite(actual) and abs(actual - expected) <= tolerance, (label, key, actual, expected, tolerance)


def read_neighborhood(game, state, position, half_width, *, day_seconds=None):
    observed = query_reply(game, state, day_seconds=day_seconds, positionMeters=position, halfWidthMeters=half_width)
    reading = observed["reading"]
    (neighborhood,) = observed["neighborhoods"]
    assert reading["positionMeters"] == position and neighborhood["halfWidthMeters"] == half_width, observed
    check_integral(position, neighborhood, int(state["pointCount"]))
    return neighborhood


def read_neighborhoods(game, state, position, *, day_seconds=None):
    small, large = (
        read_neighborhood(game, state, position, half_width, day_seconds=day_seconds) for half_width in HALF_WIDTHS
    )
    for key in ("occupiedCubicMeters", "massKilograms"):
        assert small[key] <= large[key], (position, key, small, large)
    return [small, large]


def check_integral(position, neighborhood, point_count):
    half_width = neighborhood["halfWidthMeters"]
    # Reconstruct the binary64 box edges in planet XYZ before subtracting them.
    lower, upper = [[value + direction * half_width for value in position] for direction in (-1, 1)]
    assert neighborhood["lowerMeters"] == lower and neighborhood["upperMeters"] == upper, (position, neighborhood)
    # S09d multiplies the exact differences of those binary64 edges and rounds the volume once.
    query_volume = float(math.prod(Fraction(end) - Fraction(start) for start, end in zip(lower, upper)))
    occupied = neighborhood["occupiedCubicMeters"]
    assert neighborhood["queryCubicMeters"] == query_volume, (position, neighborhood, query_volume)
    assert 0 <= occupied <= query_volume + 128 * math.ulp(query_volume), (position, neighborhood)
    mass = neighborhood["massKilograms"]
    components = neighborhood["components"]
    contributions = neighborhood["contributions"]
    points = [item["point"] for item in contributions]
    assert points == sorted(set(points)) and all(0 <= point < point_count for point in points), contributions
    for part in contributions:
        assert part["occupiedCubicMeters"] > 0 and 0 < part["fractionOfPoint"] <= 1, part
    accounted_volume = math.fsum(item["occupiedCubicMeters"] for item in contributions)
    assert_near(position, "occupiedCubicMeters", occupied, accounted_volume, 128 * math.ulp(occupied))
    if occupied == 0:
        assert mass == neighborhood["internalEnergyJoules"] == 0 and not components, neighborhood
        assert neighborhood["liquidMassKilograms"] == 0, neighborhood
        for key in (
            "occupiedMeanDensityKilogramsPerCubicMeter", "massWeightedTemperatureKelvin",
            "volumeWeightedPressurePascals", "liquidMassPercent",
        ):
            assert neighborhood[key] is None, (key, neighborhood)
        return
    assert mass > 0 and neighborhood["internalEnergyJoules"] > 0, neighborhood
    assert len(components) == 2, components
    assert_near(position, "massKilograms", mass, math.fsum(item["massKilograms"] for item in components), 4 * math.ulp(mass))
    for component in components:
        constituent, liquid = component["massKilograms"], component["liquidMassKilograms"]
        assert constituent > 0 and 0 <= liquid <= constituent + 4 * math.ulp(constituent), component
    liquid = math.fsum(item["liquidMassKilograms"] for item in components)
    for key, expected in (
        ("occupiedMeanDensityKilogramsPerCubicMeter", mass / occupied),
        ("liquidMassKilograms", liquid),
        ("liquidMassPercent", 100 * liquid / mass),
    ):
        assert_near(position, key, neighborhood[key], expected, 8 * math.ulp(expected))
    assert 0 < neighborhood["massWeightedTemperatureKelvin"], neighborhood
    assert 0 <= neighborhood["volumeWeightedPressurePascals"], neighborhood
