"""Reconstruct the bent section independently in swept area and radial volume coordinates."""

import math

from plate_motion import check, scale
from relief_columns import SURFACE_DENSITY, SURFACE_GRAVITY
from verify_planet_material_mcp import RADIUS_METERS, SILICATE_CUTS_METERS, balance_counts, sector_volume, signed_count


def panel_cut(host, side, direction):
    # Recover the parallel cut from the measured ray in the host's tangent chart (Panel.hpp).
    address = host["volume"]["address"]
    width = host["volume"]["panelWidth"]
    normal, negative = divmod(address["block"], 2)
    sign = -1 if negative else 1
    outward = sign * direction[normal]
    assert outward > 0, (address, direction)
    point = direction[(normal + 1) % 3] / outward, sign * direction[(normal + 2) % 3] / outward
    across, upper = divmod(side, 2)
    along = 1 - across

    def limits(axis):
        start = address["root"][axis]
        return tuple(math.tan((index / width - 0.5) * math.pi / 2) for index in (start, start + 1))

    ends = limits(across)
    lower, higher = limits(along)
    check(address, "along tangent", point[along], (lower + higher) / 2, 1)
    return ends[upper], sum(ends) / 2, lower, higher, point[across]


def swept_distance(cut, length, intervals):
    # Projecting (across, along, 1) onto the sphere gives dΩ = da db / (1 + a² + b²)^(3/2).
    # Integrate along the narrowing strip analytically, then across it with composite Simpson
    # (NIST DLMF 3.5.7 in docs/credits.md). This uses no spherical triangle decomposition.
    edge, apex, lower, upper, stop = cut
    step = (stop - edge) / intervals

    def strip(index):
        across = edge + step * index
        inset = (upper - lower) / 2 * (step * index / (apex - edge))
        factor = 1 + across**2

        def primitive(along):
            return along / (factor * math.sqrt(factor + along**2))

        return primitive(upper - inset) - primitive(lower + inset)

    weighted = math.fsum((4 if index % 2 else 2) * strip(index) for index in range(1, intervals))
    angle = abs(step) * (strip(0) + weighted + strip(intervals)) / 3
    return angle * RADIUS_METERS**2 / length


def verify_section(host, source, body):
    side = body["hostSide"]
    length = host["volume"]["plates"]["interfaces"][side]["lengthMeters"]
    footprint = body["footprintSquareMeters"]
    reach = footprint / length
    radius = SILICATE_CUTS_METERS[-1]
    site = host["cellIndex"], side, host["observedClock"]
    assert body["bendRadiusMeters"] == radius and 0 < reach <= radius, (site, reach, radius)
    check(site, "reach m", body["reachMeters"], reach, reach)
    # Hemingway & Matsuyama (2017), equation 9 in docs/credits.md. Integrate r² dr through
    # the displaced host. Only its marked mass fraction occupies the footprint.
    stock, = host["volume"]["materialProfile"]["portions"]
    fraction = signed_count(body["massCounts"]) / balance_counts(stock)[0]
    base = host["volume"]["relief"]["basalDisplacementMeters"] - radius
    volume = sector_volume(host["areaSquareMeters"], base, host["volume"]["surfaceHeightMeters"])
    thickness = volume * fraction / footprint
    # Integrate the game's load over the strip. Each square metre supports rock down
    # to the bend or the remaining thickness, whichever is smaller (BendMotion.cpp).
    contact = min(cell["volume"]["plates"]["connectedFraction"] for cell in (host, source))
    crossing = min(reach, math.sqrt(2 * radius * thickness))
    supported = length * (crossing**3 / (6 * radius) + (reach - crossing) * thickness)
    force = SURFACE_DENSITY * SURFACE_GRAVITY * contact * supported
    check(site, "integrated reaction N", body["normalForceNewtons"], force, force)
    entrance = min(body["hostHeightMeters"], body["sourceHeightMeters"])
    stations = body["stations"]
    assert len(stations) == 17, (site, len(stations))
    for index, station in enumerate(stations):
        location = *site, index
        distance = reach * index / 16
        check(location, "swept m", station["distanceMeters"], distance, reach)
        latitude, longitude = map(math.radians, (station["latitudeDegrees"], station["longitudeDegrees"]))
        direction = [math.cos(latitude) * math.cos(longitude), math.sin(latitude),
                     -math.cos(latitude) * math.sin(longitude)]
        check(location, "geographic ray", station["directionUnit"], direction, 1)
        cut = panel_cut(host, side, direction)
        edge, apex, _, _, stop = cut
        allowance = 32 * math.ulp(1)
        assert min(edge, apex) - allowance <= stop <= max(edge, apex) + allowance, (location, cut)
        # Allow roundoff of tangent recovery from geographic degrees at planetary scale.
        coarse, fine = (swept_distance(cut, length, divisions) for divisions in (64, 128))
        check(location, "quadrature m", coarse, fine, RADIUS_METERS)
        check(location, "ray area / length m", fine, distance, 4 * RADIUS_METERS)
        top, bottom = station["topDepthMeters"], station["bottomDepthMeters"]
        # The parabolic cover is a game assumption in m³/m². Radial depth itself is not quadratic.
        assert top < bottom, (location, top, bottom)
        check(location, "cover m³/m²", sector_volume(1, -top, entrance), distance**2 / (2 * radius), RADIUS_METERS)
        check(location, "thickness m³/m²", sector_volume(1, -bottom, -top), thickness, RADIUS_METERS)
        spans = station["localSpans"]
        assert 1 <= len(spans) <= 2 and all(span["topDepthMeters"] < span["bottomDepthMeters"] for span in spans)
        if len(spans) == 2:
            assert spans[0]["bottomDepthMeters"] < spans[1]["topDepthMeters"]
        displaced = sum(sector_volume(1, -span["bottomDepthMeters"], -span["topDepthMeters"]) for span in spans)
        check(location, "local solid m³/m²", displaced, thickness, RADIUS_METERS)
    assert stations[-1]["topDepthMeters"] > stations[0]["topDepthMeters"], (site, "unresolved bend")


def station_sites(body):
    middle = body["stations"][8]
    spans = middle["localSpans"]
    top, bottom = spans[0]["topDepthMeters"], spans[0]["bottomDepthMeters"]
    ray = {field: middle[field] for field in ("latitudeDegrees", "longitudeDegrees")}
    inside = dict(ray, depthMeters=(top + bottom) / 2)
    return (dict(ray, depthMeters=top - 1), inside, dict(ray, depthMeters=spans[-1]["bottomDepthMeters"] + 1),
            dict(inside, horizontalRefinements=3, depthRefinements=2))


def verify_points(host, body, samples):
    origin = {field: body[field] for field in ("hostCellIndex", "sourceCellIndex", "hostSide")}
    stock = host["volume"]["materialProfile"]
    for cell, inside in zip(samples, (False, True, False, True), strict=True):
        volume = cell["volume"]
        depth = volume["depthMeters"]
        site = origin, cell["observedClock"], depth
        assert cell["cellIndex"] == host["cellIndex"] and volume["underthrusts"] == host["volume"]["underthrusts"], site
        center = volume["voxel"]["centerMeters"]
        expected = scale(body["stations"][8]["directionUnit"], RADIUS_METERS - depth)
        check(site, "point m", center, expected, RADIUS_METERS)
        if inside:
            assert volume.get("underthrustAtPoint") == dict(origin, pointMeters=center), site
            profile = volume["materialProfile"]
            assert profile["ownerAddress"] == stock["ownerAddress"] and profile["portions"] == stock["portions"], site
            assert profile["specificInternalEnergyJoulesPerKilogram"] == body["specificEnergyJoulesPerKilogram"], site
        else:
            assert "underthrustAtPoint" not in volume, site
    coarse, fine = (samples[index]["volume"]["address"] for index in (1, 3))
    assert coarse == dict(fine, horizontalLevel=0, depthLevel=0, offset=[0, 0, 0]), (coarse, fine)
    assert (fine["horizontalLevel"], fine["depthLevel"]) == (3, 2), fine
