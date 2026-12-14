"""Independent local-ray expectations for the planar S01 production probe."""

import math

VOXEL_EDGE_METERS = 0.125
REGION_VOXELS_PER_EDGE = 16
REGION_EDGE_METERS = REGION_VOXELS_PER_EDGE * VOXEL_EDGE_METERS


def coordinate_tolerance(*positions):
    # Allow for binary64 cancellation when reconstructing a metre-scale ray in planet XYZ.
    return 8 * math.ulp(max(1, *(abs(value) for position in positions for value in position)))


def difference(first, second):
    return [value - origin for value, origin in zip(first, second)]


def dot(first, second):
    return math.fsum(value * direction for value, direction in zip(first, second))


def point_on_ray(ray, distance):
    return [origin + distance * direction for origin, direction in zip(ray["originMeters"], ray["direction"])]


def region_of(position):
    return tuple(math.floor(coordinate / REGION_EDGE_METERS) for coordinate in position)


def signed_distance(plane, position):
    anchor, normal = plane
    return dot(difference(position, anchor), normal)


def exterior_plane(surface, corners):
    planes = []
    for opposite in range(4):
        anchor, second, third = [corner for index, corner in enumerate(corners) if index != opposite]
        first_edge = difference(second, anchor)
        second_edge = difference(third, anchor)
        normal = [
            first_edge[1] * second_edge[2] - first_edge[2] * second_edge[1],
            first_edge[2] * second_edge[0] - first_edge[0] * second_edge[2],
            first_edge[0] * second_edge[1] - first_edge[1] * second_edge[0],
        ]
        length = math.hypot(*normal)
        assert length > 0, corners
        outward = -math.copysign(1, dot(normal, difference(corners[opposite], anchor)))
        planes.append((anchor, [outward * value / length for value in normal]))
    exterior = min(planes, key=lambda plane: abs(signed_distance(plane, surface)))
    assert abs(signed_distance(exterior, surface)) <= coordinate_tolerance(surface, *corners), (surface, corners)
    # Use the picked surface point as the nearby reference to avoid cancellation across a planetary facet.
    return (surface, exterior[1]), tuple(plane for plane in planes if plane != exterior)


def resolved_status(first, last, bound):
    if min(first, last) > bound or max(first, last) < -bound:
        return "miss"
    if min(first, last) < -bound and max(first, last) > bound:
        return "hit"
    return "withinBoundaryBand"


def check_surface_ray(probe, surface):
    exterior, other_planes = surface
    origin = probe["ray"]["originMeters"]
    end = point_on_ray(probe["ray"], probe["ray"]["maximumDistanceMeters"])
    tolerance = coordinate_tolerance(exterior[0], origin, end)
    # A cube touching either endpoint or the segment must see only the selected exterior plane.
    margin = math.sqrt(3) * VOXEL_EDGE_METERS + tolerance
    assert all(max(signed_distance(plane, origin), signed_distance(plane, end)) < -margin for plane in other_planes), (
        "ray left the verified planar patch", probe["ray"], other_planes
    )
    normal = exterior[1]
    first, last = signed_distance(exterior, origin), signed_distance(exterior, end)
    rate = dot(normal, probe["ray"]["direction"])
    # For a half-space, majority coverage is decided at the cube centre. On an exposed
    # face the two centres straddle the plane. Half the cube's normal projection bounds
    # the signed distance anywhere on that face, including a digital step's corner.
    voxel_bound = VOXEL_EDGE_METERS * math.fsum(map(abs, normal)) / 2 + tolerance
    expectations = {}
    for representation, bound in (("matter", tolerance), ("collision", voxel_bound)):
        expected = resolved_status(first, last, bound)
        contact = probe[representation]
        if expected != "withinBoundaryBand":
            assert contact["status"] == expected, (representation, expected, first, last, bound, probe)
        if contact["status"] == "hit":
            # Equivalent to a ray-distance tolerance of bound / abs(rate) when transverse.
            error = math.fsum((first, rate * contact["distanceMeters"]))
            assert abs(error) <= bound, (representation, error, bound, first, last, rate, probe)
        expectations[representation] = expected
    result = {"expectedStatus": expectations, "signedEndpointDistancesMeters": [first, last]}
    if expectations["collision"] == "hit":
        # A transverse ray with both endpoints outside opposite sides of the band
        # must hit within this interval. At a region plane either adjacent voxel can own the face.
        lower, upper = sorted(((-first - voxel_bound) / rate, (-first + voxel_bound) / rate))
        interval = [point_on_ray(probe["ray"], distance) for distance in (lower, upper)]
        region_lower = region_of([min(a, b) - tolerance for a, b in zip(*interval)])
        region_upper = region_of([max(a, b) + tolerance for a, b in zip(*interval)])
        result["possibleRegionRange"] = [region_lower, region_upper]
    return result
