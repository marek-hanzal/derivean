"""Check point occupancy and identify moving cuts of a fixed metric probe."""

import math

from verify_planet_material_mcp import (MAXIMUM_HEIGHT_METERS, SILICATE_CUTS_METERS,
                                        TOP_SILICATE_PLANE, require_match)


def local_heights(volume):
    terrain = volume.get("terrain")
    if terrain is None:
        return (volume["surfaceHeightMeters"],)
    top = terrain["surfaceHeightMeters"]
    floor, ceiling = terrain["floorHeightMeters"], terrain["ceilingHeightMeters"]
    assert (floor is None) == (ceiling is None), terrain
    if floor is None:
        return (top,)
    assert terrain["faultMarkerIndex"] is not None and floor < ceiling < top, terrain
    return floor, ceiling, top


def verify_terrain(cell, probe=None):
    volume = cell["volume"]
    depth = volume["depthMeters"]
    site = cell["cellIndex"], depth, cell["observedClock"]
    voxel = volume["voxel"]
    projected = math.fsum(share["volumeCubicMeters"] for share in voxel["shares"])
    require_match("material coverage (m³)", projected + voxel["outsideCubicMeters"], voxel["volumeCubicMeters"])
    if probe is not None and "terrain" in probe:
        assert probe["terrain"] == volume["terrain"], site
    if "terrain" not in volume:
        # The undeformed sphere needs no reconstruction. A displaced stock in
        # a published flow proves that the planetary reconstruction is active.
        relief = volume["relief"]
        if "change" in relief:
            assert volume["surfaceHeightMeters"] == relief["basalDisplacementMeters"] == 0, (site, "missing terrain")
        return

    terrain = volume["terrain"]
    marker = terrain["faultMarkerIndex"]
    assert marker is None or (type(marker) is int and 0 <= marker < cell["totalCellCount"]), (site, marker)
    if volume.get("faults") is not None:
        assert terrain["faultsInsideOpeningScope"] == "marker-walls-only", site
    else:
        assert "faultsInsideOpeningScope" not in terrain, site

    heights = local_heights(volume)
    assert all(type(value) in (float, int) and math.isfinite(value) for value in heights), (site, heights)
    assert terrain["depthBelowSurfaceMeters"] == heights[-1] + depth, (site, terrain)
    # From the exterior, each strictly higher cut switches the fill once.
    # An exact tie stays in the outward interval, including on the ceiling.
    higher = sum(height > -depth for height in heights)
    occupied = higher in (1, 3)
    assert terrain["insideGap"] is (higher == 2) and terrain["containsPoint"] is occupied, (site, terrain)
    profile = volume["materialProfile"]
    center = voxel["centerMaterial"]
    state = "single" if occupied else "empty"
    assert terrain["materialState"] == profile["state"] == center["state"] == state, (site, terrain, center)
    assert terrain["ownerAddress"] == profile["ownerAddress"], (site, terrain, profile["ownerAddress"])
    if not occupied:
        assert "underthrustAtPoint" not in volume and "mantleFlow" not in volume, site
        assert not profile["portions"] and not center["owners"], site
        assert profile["ownerAddress"]["root"][2] == TOP_SILICATE_PLANE + 1, (site, profile["ownerAddress"])


def touches_moving_cut(volume):
    """Only material interfaces can move. Grid parts and the metric cube stay fixed."""
    voxel = volume["voxel"]
    depth = volume["depthMeters"]
    reach = math.sqrt(3) * voxel["edgeMeters"] / 2
    terrain = volume.get("terrain")
    base = volume["relief"]["basalDisplacementMeters"] - SILICATE_CUTS_METERS[-1]
    if any(abs(depth + height) <= reach for height in (base, *local_heights(volume))):
        return True
    # A steep rock wall can cut a corner without crossing the centre ray.
    if terrain and {share["state"] for share in voxel["shares"]} == {"empty", "single"}:
        assert all(stock["owner"]["volume"]["root"][2] == TOP_SILICATE_PLANE for stock in voxel["ownerStocks"])
        return True
    # A probe across a seam can also touch the neighbouring displaced base.
    columns = {(part["address"]["block"], *part["address"]["root"][:2]) for part in voxel["parts"]}
    if len(columns) <= 1:
        return False
    return (abs(depth - SILICATE_CUTS_METERS[-1]) <= MAXIMUM_HEIGHT_METERS + reach
            or (terrain is None and abs(depth) <= MAXIMUM_HEIGHT_METERS + reach))


def verify_owner_transition(first, last):
    previous, current = (volume["materialProfile"]["ownerAddress"] for volume in (first, last))
    if previous == current:
        return False
    # A cavity uses the exterior stock even if its roof still covers the point.
    planes = {previous["root"][2], current["root"][2]}
    assert previous["block"] != 6 and TOP_SILICATE_PLANE in planes and max(planes) - min(planes) == 1, (
        first["depthMeters"], previous, current)
    assert current == dict(previous, root=[*previous["root"][:2], current["root"][2]]), (previous, current)
    return True
