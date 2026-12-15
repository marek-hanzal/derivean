"""Reconstruct the physical reference and exposed radii from committed S01 tetrahedra."""

import math
from itertools import combinations

from diagnostic_archives import close_inventory, cross, volume
from planet_interfaces import centroid
from voxel_surface import coordinate_tolerance, difference, dot


def measured_geometry(points):
    masses = [math.fsum(value for _, value in point.components) for point in points]
    centers = [centroid(point.corners) for point in points]
    total = math.fsum(masses)
    center = [math.fsum(mass * value for mass, value in zip(masses, axis)) / total for axis in zip(*centers)]
    occupied = math.fsum(volume(point.corners) for point in points)
    return {
        "centerOfMassMeters": center,
        "volumeCubicMeters": occupied,
        "referenceRadiusMeters": math.cbrt(3 * occupied / (4 * math.pi)),
    }


def exterior_faces(points):
    # The S07 mesh and S10 shared-edge splits have identical triangles on both sides of each interior face.
    exposed = {}
    for index, point in enumerate(points):
        for corners in combinations(point.corners, 3):
            key = tuple(sorted(corners))
            if key in exposed:
                del exposed[key]
            else:
                exposed[key] = index
    return exposed


def outward_crossings(faces, center, position):
    # Project each exterior triangle onto a plane perpendicular to the radius. The signed areas
    # opposite its vertices interpolate the radial distance where the triangle covers that ray.
    radial = difference(position, center)
    length = math.hypot(*radial)
    direction = [value / length for value in radial]
    for corners, index in faces.items():
        relative = [difference(corner, center) for corner in corners]
        areas = [dot(direction, cross(relative[axis - 2], relative[axis - 1])) for axis in range(3)]
        if min(areas) < 0 < max(areas):
            continue
        total = math.fsum(areas)
        if total:
            radius = math.fsum(area * dot(corner, direction) for area, corner in zip(areas, relative)) / total
            if radius > 0:
                yield radius, index


def check_projection(points, readings):
    geometry = measured_geometry(points)
    center = geometry["centerOfMassMeters"]
    radius = geometry["referenceRadiusMeters"]
    faces = exterior_faces(points)
    for name, reading in readings.items():
        close_inventory(name, "reference radius m", reading["referenceRadiusMeters"], radius)
        position = reading["positionMeters"]
        # The mass moment cancels near the origin. Use the planetary coordinate scale for its error.
        tolerance = coordinate_tolerance([radius], position)
        assert math.dist(reading["centerOfMassMeters"], center) <= tolerance, (name, reading, center)
        distance = math.dist(center, position)
        exits = [(length, index) for length, index in outward_crossings(faces, center, position) if length >= distance]
        assert exits, (name, center, position)
        surface_radius, owner = min(exits)
        depth = surface_radius - distance
        assert abs(depth - reading["depthMeters"]) <= tolerance, (name, depth, reading["depthMeters"], tolerance)
        geometry[name] = {"depthMeters": depth, "radiusMeters": surface_radius, "surfacePoint": owner}
    return geometry


def check_initial(points, refinement):
    # Four shells, uniform cube-root mass spacing (docs/hydrostatic.md). S08 exchanges
    # individual constituents, while every point's total kilograms stay unchanged.
    total = 0.85 * 5.97217e24
    angular_faces = 20 * 4**refinement
    assert len(points) == 10 * angular_faces, (len(points), angular_faces)
    assert all(not any(point.momentum) and not point.momentum_gradients for point in points)
    tolerance = 2 ** -40  # S06/S07 projection budget in docs/initial-graph.md.
    for layer in range(4):
        owners = [point for point in points if point.layer == layer]
        parts = 1 if layer == 0 else 3
        assert len(owners) == parts * angular_faces, (layer, len(owners))
        expected = total * ((layer + 1) ** 3 - layer**3) / 64
        masses = [math.fsum(value for _, value in point.components) for point in owners]
        assert math.isclose(math.fsum(masses), expected, rel_tol=tolerance), (layer, math.fsum(masses), expected)
        # Relaxation moves vertices at fixed mass. Corresponding descendants of the 20
        # congruent starting triangles keep their projected masses, even at unequal density.
        assert all(0 < volume(point.corners) < math.inf for point in owners), layer
        stride = parts * 4**refinement
        for offset in range(stride):
            column = masses[offset::stride]
            assert math.isclose(min(column), max(column), rel_tol=tolerance), (layer, offset, min(column), max(column))
    assert len(exterior_faces(points)) == angular_faces, "Initial surface has a gap or an unmatched interior face"
    # ComponentKeys.hpp, docs/initial-planet.md and the 16-epsilon exchange budget in docs/seeded-matter.md.
    for component, fraction in ((2, 0.30), (3, 0.70)):
        mass = math.fsum(value for point in points for key, value in point.components if key == component)
        assert math.isclose(mass, total * fraction, rel_tol=tolerance + 16 * math.ulp(1.0)), (component, mass)
