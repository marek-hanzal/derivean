"""Find a newly split volume and its physical composition interface from the archived geometry."""

import math

from neighborhoods import read_neighborhoods
from readings import FIRST, site
from voxel_archives import archived_geometry


def centroid(corners):
    return [math.fsum(coordinates) / len(corners) for coordinates in zip(*corners)]


def detail_position(archive, state):
    initial = state["initialPointCount"]
    assert state["pointCount"] >= initial + 2, state
    # S09e reserves the parent slot for one child and appends the remaining children.
    candidates = (centroid(corners) for point, corners in enumerate(archived_geometry(archive)) if point >= initial)
    return min(candidates, key=lambda position: math.dist(FIRST, position))


def interface_positions(before, after):
    parents = [old for old, new in zip(archived_geometry(before), archived_geometry(after)) if old != new]
    assert len(parents) == 2, len(parents)
    shared = sorted(set(parents[0]).intersection(parents[1]))
    assert len(shared) == 3, (parents, shared)
    center = centroid(shared)
    # Approach the same face from both open interiors with a displacement of one part in 10,000 of the tetrahedron altitude.
    positions = []
    for parent in parents:
        (opposite,) = set(parent).difference(shared)
        positions.append([middle + (corner - middle) * 0.0001 for middle, corner in zip(center, opposite)])
    return {"face": shared, "center": center, "positions": positions}


def read_interface(game, state, geometry, *, day_seconds=None):
    readings = [site(game, state, position, day_seconds=day_seconds) for position in geometry["positions"]]
    difference = abs(readings[0]["ironMassPercent"] - readings[1]["ironMassPercent"])
    assert readings[0]["point"] != readings[1]["point"] and difference > 64 * math.ulp(30.0), readings
    return {
        **geometry,
        "readings": readings,
        "ironMassPercentagePointJump": difference,
        "maxIronMassPercent": max(item["ironMassPercent"] for item in readings),
        "maxTemperatureKelvin": max(item["temperatureKelvin"] for item in readings),
        "neighborhoods": read_neighborhoods(game, state, geometry["center"], day_seconds=day_seconds),
    }
