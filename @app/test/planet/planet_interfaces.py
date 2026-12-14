"""Find a newly split volume and its physical composition interface from the archived geometry."""

import math

from diagnostic_archives import archived_points
from neighborhoods import read_neighborhoods
from readings import FIRST, site
from voxel_archives import archived_geometry


def centroid(corners):
    return [math.fsum(coordinates) / len(corners) for coordinates in zip(*corners)]


def child_coverage(state, probes, *, require_if_split=False):
    initial, count = state["initialPointCount"], state["pointCount"]
    assert count >= initial and all(0 <= point < count for point in probes), (initial, count, probes)
    children = sorted({point for point in probes if point >= initial})
    if require_if_split and count > initial:
        assert children, (initial, count, probes)
    result = {"appendedOwners": count - initial, "queriedAppendedOwners": children}
    if not children:
        result.update(status="notCovered", reason="noSplit" if count == initial else "outsideVisitedSites")
    else:
        result.update(status="covered")
    return result


def detail_position(archive, state):
    initial = state["initialPointCount"]
    assert state["pointCount"] > initial, state
    # S09e reserves the parent slot for one child and appends the remaining children.
    candidates = (centroid(corners) for point, corners in enumerate(archived_geometry(archive)) if point >= initial)
    return min(candidates, key=lambda position: math.dist(FIRST, position))


def first_component_fraction(point):
    return point.components[0][1] / math.fsum(value for _, value in point.components)


def interface_positions(archive, initial):
    # Motion changes all corners. Find a shared face directly in the current revision.
    owners = list(archived_points(archive))
    faces = {}
    choices = []
    for index, owner in enumerate(owners):
        for opposite in range(4):
            face = tuple(sorted(corner for number, corner in enumerate(owner.corners) if number != opposite))
            other = faces.setdefault(face, index)
            if other == index:
                continue
            neighbor = owners[other]
            if owner.layer != neighbor.layer:
                continue
            if abs(first_component_fraction(owner) - first_component_fraction(neighbor)) > 64 * math.ulp(0.3):
                choices.append((index < initial, math.dist(FIRST, centroid(face)), other, index, face))
    assert choices, "No shared same-layer composition interface in the committed geometry"
    _, _, first, second, shared = min(choices)
    parents = (owners[first].corners, owners[second].corners)
    center = centroid(shared)
    # Approach the same face from both open interiors with a displacement of one part in 10,000 of the tetrahedron altitude.
    positions = []
    for parent in parents:
        (opposite,) = set(parent).difference(shared)
        positions.append([middle + (corner - middle) * 0.0001 for middle, corner in zip(center, opposite)])
    return {"face": shared, "center": center, "positions": positions, "owners": [first, second]}


def read_interface(game, state, geometry, *, day_seconds=None):
    readings = [site(game, state, position, day_seconds=day_seconds) for position in geometry["positions"]]
    difference = abs(readings[0]["ironMassPercent"] - readings[1]["ironMassPercent"])
    assert [item["point"] for item in readings] == geometry["owners"] and difference > 64 * math.ulp(30.0), readings
    return {
        **geometry,
        "readings": readings,
        "ironMassPercentagePointJump": difference,
        "maxIronMassPercent": max(item["ironMassPercent"] for item in readings),
        "maxTemperatureKelvin": max(item["temperatureKelvin"] for item in readings),
        "neighborhoods": read_neighborhoods(game, state, geometry["center"], day_seconds=day_seconds),
    }
