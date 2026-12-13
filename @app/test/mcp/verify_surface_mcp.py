"""Cross-check displaced rock, transport through shared faces and observed ground on one paused snapshot."""

import math

from verify_planet_material_mcp import (COOLING_DEPTH_METERS, CORE_DEPTH_METERS, PARTIAL_MELT_DEPTH_METERS, RADIUS_METERS,
                                        SILICATE_CUTS_METERS, signed_count)
from verify_thermal_evolution import verify_cell_profiles

HEIGHT_FIELD = "surfaceHeightMeters"
MATERIAL_LAYERS = ("material", "density", "specific-internal-energy", "energy-deviation", "temperature", "melt-fraction")
PROFILE_LAYERS = (*MATERIAL_LAYERS, "gravity", "pressure")
MANTLE_LAYERS = ("mantle-flow", "mixing-heat")
STRENGTH_LAYERS = ("shear-strength", "shell-thickness")
SURFACE_LAYERS = ("surface-height", *MANTLE_LAYERS, *STRENGTH_LAYERS, "faults", "plates")


def map_frames():
    yield from ({"layer": layer, "depthMeters": depth} for layer in PROFILE_LAYERS
                for depth in (0.125, RADIUS_METERS, PARTIAL_MELT_DEPTH_METERS, -0.125))
    for layer in SURFACE_LAYERS:
        yield {"projection": "globe", "layer": layer, "depthMeters": 750}
        yield {"projection": "flat", "layer": layer, "depthMeters": PARTIAL_MELT_DEPTH_METERS}


def verify_snapshot(result, state):
    assert result["observedClock"] == state["elapsedClock"]
    for field in ("snapshotRevision", "worldRunIdentifier", "seed"):
        assert result[field] == state[field]


def read_column(client, state, index, depth, *, probe=None, **options):
    cell = client.call("game_get_planet_cell", {"cellIndex": index, "depthMeters": depth, **options})
    verify_snapshot(cell, state)
    assert cell["cellIndex"] == index
    verify_cell_profiles(cell, depth, probe)
    return cell


def verify_player_ground(client, state):
    player = state["player"]
    ground = read_column(client, state, player["groundCellIndex"], COOLING_DEPTH_METERS)
    height = player["surfaceDisplacementMeters"]
    assert height == ground[HEIGHT_FIELD]
    # The collision column uses the nearest 12.5 cm layer, with ties away from zero.
    expected = math.copysign(math.floor(abs(height) * 8 + 0.5) / 8, height)
    assert player["groundElevationMeters"] == expected, (height, player["groundElevationMeters"], expected, "m")


def ranked_height(client, state, order):
    ranked = client.call("game_query_planet_cells", {"field": HEIGHT_FIELD, "order": order, "limit": 1})
    verify_snapshot(ranked, state)
    assert ranked["matchingCellCount"] == state["cellCount"] and ranked["unit"] == "m"
    assert ranked["field"] == HEIGHT_FIELD and ranked["order"] == order
    extreme, = ranked["cells"]
    key = "minimum" if order == "ascending" else "maximum"
    assert extreme["value"] == extreme[HEIGHT_FIELD] == ranked["statistics"][key]
    return extreme


def verify_mantle_availability(client, state, *, initial):
    if initial:
        client.call("game_set_view", {"layer": "plates"}, expect_error=True)
    # A mixed slice can have a valid overlay even when a particular column is empty.
    for depth in ((750,) if initial else (-COOLING_DEPTH_METERS, CORE_DEPTH_METERS + 0.125)):
        for layer in MANTLE_LAYERS:
            client.call("game_set_view", {"layer": layer, "depthMeters": depth, "grid": False}, expect_error=True)
        read_column(client, state, 42, depth)
    assert client.call("game_get_state")["view"] == state["view"]
    if not initial:
        highest = ranked_height(client, state, "descending")[HEIGHT_FIELD]
        for depth in (0, -0.125):
            available = state["planetRadiusMeters"] - depth < state["planetRadiusMeters"] + highest
            for layer in MANTLE_LAYERS:
                view = client.call("game_set_view", {"layer": layer, "depthMeters": depth}, expect_error=not available)
                if available:
                    assert view["layer"] == layer and view["depthMeters"] == depth
            read_column(client, state, 42, depth)
        client.call("game_set_view", state["view"])
        assert client.call("game_get_state")["view"] == state["view"]
        for depth in (750, COOLING_DEPTH_METERS, PARTIAL_MELT_DEPTH_METERS, CORE_DEPTH_METERS):
            read_column(client, state, 42, depth)


def verify_surface_extremes(client, state):
    for order, sign in (("ascending", -1), ("descending", 1)):
        extreme = ranked_height(client, state, order)
        index, height = extreme["cellIndex"], extreme[HEIGHT_FIELD]
        assert sign * height > 0, (index, height, order)
        inside = read_column(client, state, index, COOLING_DEPTH_METERS)["volume"]
        assert inside[HEIGHT_FIELD] == height
        view = client.call("game_set_view", {"layer": "surface-height", "probeCellIndex": index, "depthMeters": 0})
        selected = client.call("game_get_state")
        assert selected["view"] == view and view["layer"] == "surface-height"
        probe = selected["probedCell"]
        assert probe["gridCellIndex"] == index and probe[HEIGHT_FIELD] == height
        # The exact boundary belongs to empty space. The reference cut may now have a different owner.
        for depth in (-height - 0.125, -height, -height + 0.125, 0, 750):
            volume = read_column(client, state, index, depth)["volume"]
            assert volume[HEIGHT_FIELD] == height
            if depth == 0:
                assert probe["materialProfile"] == volume["materialProfile"] and probe["voxel"] == volume["voxel"]
            if depth == -height:
                voxel = volume["voxel"]
                assert {share["state"] for share in voxel["shares"]} == {"empty", "single"}
                assert len(voxel["contacts"]) == 1 and voxel["contacts"][0]["areaSquareMeters"] > 0
            if volume["materialProfile"]["state"] == "single":
                assert volume["materialProfile"]["portions"] == inside["materialProfile"]["portions"]
                assert volume["mantleFlow"] == inside["mantleFlow"]
        refined = read_column(client, state, index, 0, horizontalRefinements=1)["volume"]
        assert refined[HEIGHT_FIELD] == height and "mantleFlow" not in refined
    client.call("game_set_view", dict(state["view"], probeCellIndex=None))
    assert client.call("game_get_state")["view"] == state["view"]


def verify_transport_contacts(client, state):
    """Read both sides of a panel corner and a complete radial column during the first interval."""
    top = read_column(client, state, 0, COOLING_DEPTH_METERS)
    volume = top["volume"]
    flow = volume["mantleFlow"]
    seam_counts = []
    for face in volume["faceParts"]:
        side = face["side"]
        if side >= 4:
            continue
        neighbor = top["neighbors"][side]
        other = read_column(client, state, neighbor["cellIndex"], COOLING_DEPTH_METERS)
        assert neighbor[HEIGHT_FIELD] == other[HEIGHT_FIELD]
        adjacent = other["volume"]
        assert face["neighbor"]["address"] == adjacent["address"]
        reverse = face["neighbor"]["side"]
        for field in ("outwardMassCounts", "outwardSurfaceMassCounts"):
            outward = signed_count(flow[field][side])
            assert outward == -signed_count(adjacent["mantleFlow"][field][reverse]), (field, side, reverse)
        if adjacent["address"]["block"] != volume["address"]["block"]:
            seam_counts.append(signed_count(flow["outwardMassCounts"][side]))
    assert len(seam_counts) == 2 and any(seam_counts), seam_counts

    radial = []
    for depth in (*reversed(SILICATE_CUTS_METERS[:-1]), CORE_DEPTH_METERS):
        below = read_column(client, state, 0, depth)["volume"]
        assert below[HEIGHT_FIELD] == volume[HEIGHT_FIELD]
        lower = below["mantleFlow"]
        radial.append(signed_count(flow["outwardMassCounts"][4]))
        assert radial[-1] == -signed_count(lower["outwardMassCounts"][5]), (depth, radial)
        assert signed_count(flow["mixingHeatGainCounts"]) == (
            signed_count(lower["upperMixingHeatCounts"]) - signed_count(flow["upperMixingHeatCounts"]))
        flow = lower
    assert signed_count(flow["mixingHeatGainCounts"]) == -signed_count(flow["upperMixingHeatCounts"])
    assert any(radial), radial
