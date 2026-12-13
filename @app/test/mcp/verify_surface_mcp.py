"""Cross-check displaced rock, transport through shared faces and observed ground on one paused snapshot."""

import math

from verify_terrain_point import verify_support

from verify_planet_material_mcp import (BASAL_DENSITY, BASAL_RADIUS_METERS, COOLING_DEPTH_METERS, CORE_DEPTH_METERS,
                                        DENSITY, PARTIAL_MELT_DEPTH_METERS, RADIUS_METERS, SILICATE_CUTS_METERS,
                                        reference_hydrostatics, require_match, sector_volume, signed_count)
from verify_thermal_evolution import ORIGIN, interfaces, verify_cell_profiles

HEIGHT_FIELD = "surfaceHeightMeters"
MATERIAL_LAYERS = ("material", "density", "specific-internal-energy", "energy-deviation", "temperature", "melt-fraction")
PROFILE_LAYERS = (*MATERIAL_LAYERS, "gravity", "pressure")
MANTLE_LAYERS = ("mantle-flow", "mixing-heat")
STRENGTH_LAYERS = ("shear-strength", "shell-thickness")
SURFACE_LAYERS = ("surface-height", "relief", *MANTLE_LAYERS, *STRENGTH_LAYERS, "faults", "plates", "magma", "lava")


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


def basal_depth(volume):
    # Round the moved radius once before converting to the requested probe depth.
    return RADIUS_METERS - (BASAL_RADIUS_METERS + volume["relief"]["basalDisplacementMeters"])


def verify_relief(cell):
    """Check raw pressure on the common datum and the two contributions to surface displacement."""
    volume = cell["volume"]
    relief = volume["relief"]
    area = cell["areaSquareMeters"]
    height, basal = interfaces(volume)
    assert relief["compensationRadiusMeters"] == RADIUS_METERS - SILICATE_CUTS_METERS[-2]
    require_match("surface density (kg/m³)", relief["surfaceDensityKilogramsPerCubicMeter"], DENSITY["silicate"])
    require_match("basal density (kg/m³)", relief["basalDensityKilogramsPerCubicMeter"], BASAL_DENSITY)

    # Hemingway & Matsuyama (2017), §2.3. Small displacements with gravity at each reference face.
    # Dynamic support affects the flux, not the hydrostatic reading.
    def pressure(surface, base):
        gravity = reference_hydrostatics(0)["gravityMetersPerSecondSquared"]
        below = reference_hydrostatics(SILICATE_CUTS_METERS[-1])["gravityMetersPerSecondSquared"]
        return DENSITY["silicate"] * gravity * surface + (BASAL_DENSITY - DENSITY["silicate"]) * below * base

    require_match("compensation pressure anomaly (Pa)", relief["pressureAnomalyPascals"], pressure(height, basal))
    swept = sector_volume(area, 0, height) - sector_volume(area, 0, basal, BASAL_RADIUS_METERS)
    require_match("upper volume anomaly (m³)", sector_volume(area, 0, relief["uncompensatedHeightMeters"]), swept)
    if cell["observedClock"] == ORIGIN:
        return
    change = relief["change"]
    opening = change["openingSurfaceHeightMeters"]
    base = change["openingBasalDisplacementMeters"]
    require_match("opening pressure anomaly (Pa)", change["openingPressureAnomalyPascals"], pressure(opening, base))
    assert change["massFractionBits"] == 50
    if not any(signed_count(change[layer + "MassGainCounts"]) for layer in ("surface", "basal")):
        assert (opening, base) == (height, basal)
    # Integrate each increment directly, even below one rounding step of the accumulated displacement.
    for layer, field, density in (("surface", "surfaceHeightGainMeters", DENSITY["silicate"]),
                                  ("basal", "basalHeightGainMeters", BASAL_DENSITY)):
        mass = signed_count(change[layer + "MassGainCounts"]) / 2**50
        assert mass == change[layer + "MassGainKilograms"]
        require_match(layer + " transfer (kg)", mass,
                      density * sector_volume(area, 0, change[field], RADIUS_METERS + opening))
        opening += change[field]
    tolerance = 32 * max(math.ulp(value) for value in (height, basal, base, change["openingSurfaceHeightMeters"]))
    assert abs(opening - height) <= tolerance, (cell["cellIndex"], opening, height, tolerance, "m")


def read_column(client, state, index, depth, *, probe=None, **options):
    cell = client.call("game_get_planet_cell", {"cellIndex": index, "depthMeters": depth, **options})
    verify_snapshot(cell, state)
    assert cell["cellIndex"] == index
    verify_cell_profiles(cell, depth, probe)
    verify_relief(cell)
    return cell


def verify_player_ground(client, state):
    player = state["player"]
    ground = read_column(client, state, player["groundCellIndex"], COOLING_DEPTH_METERS)
    height = player["surfaceDisplacementMeters"]
    assert height == ground[HEIGHT_FIELD]
    verify_support(client, player, height)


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
        for layer in ("plates", "magma", "lava"):
            client.call("game_set_view", {"layer": layer}, expect_error=True)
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
        assert probe["relief"] == inside["relief"]
        assert probe.get("lava") == inside.get("lava")
        # The exact boundary belongs to empty space. The reference cut may now have a different owner.
        cut = -inside.get("terrain", inside)[HEIGHT_FIELD]
        for depth in (cut - 0.125, cut, cut + 0.125, 0, 750):
            volume = read_column(client, state, index, depth)["volume"]
            assert volume[HEIGHT_FIELD] == height
            if depth == 0:
                assert probe["materialProfile"] == volume["materialProfile"] and probe["voxel"] == volume["voxel"]
            if depth == cut:
                assert volume["materialProfile"]["state"] == "empty"
                voxel = volume["voxel"]
                assert {share["state"] for share in voxel["shares"]} == {"empty", "single"}
                assert len(voxel["contacts"]) == 1 and voxel["contacts"][0]["areaSquareMeters"] > 0
            if volume["materialProfile"]["state"] == "single":
                assert volume["materialProfile"]["portions"] == inside["materialProfile"]["portions"]
                assert volume["mantleFlow"] == inside["mantleFlow"]
        # At the displaced base, the upper stock owns the exact cut. The metric cube spans both stocks.
        cut = basal_depth(inside)
        above, boundary, below = (read_column(client, state, index, cut + offset)["volume"]
                                  for offset in (-0.125, 0, 0.125))
        assert above["mantleFlow"] == boundary["mantleFlow"] == inside["mantleFlow"]
        assert below["mantleFlow"]["silicateLayer"] + 1 == boundary["mantleFlow"]["silicateLayer"]
        assert below["relief"] == boundary["relief"] == above["relief"] == inside["relief"]
        voxel = boundary["voxel"]
        assert {stock["identifier"] for stock in voxel["ownerStocks"]} == {
            sample["materialProfile"]["portions"][0]["identifier"] for sample in (above, below)}
        assert len(voxel["contacts"]) == 1 and voxel["contacts"][0]["areaSquareMeters"] > 0
        refined = read_column(client, state, index, 0, horizontalRefinements=1)["volume"]
        assert refined[HEIGHT_FIELD] == height and "mantleFlow" not in refined
    client.call("game_set_view", dict(state["view"], probeCellIndex=None))
    assert client.call("game_get_state")["view"] == state["view"]


def verify_lateral_contacts(client, state, depth, transfer):
    cell = read_column(client, state, 0, depth)
    volume = cell["volume"]
    flow = volume["mantleFlow"]
    seam_counts = []
    for face in volume["faceParts"]:
        side = face["side"]
        if side >= 4:
            continue
        neighbor = cell["neighbors"][side]
        other = read_column(client, state, neighbor["cellIndex"], depth)
        assert neighbor[HEIGHT_FIELD] == other[HEIGHT_FIELD]
        adjacent = other["volume"]
        assert face["neighbor"]["address"] == adjacent["address"]
        reverse = face["neighbor"]["side"]
        for field in ("outwardMassCounts", transfer):
            outward = signed_count(flow[field][side])
            assert outward == -signed_count(adjacent["mantleFlow"][field][reverse]), (field, side, reverse)
        if adjacent["address"]["block"] != volume["address"]["block"]:
            seam_counts.append((signed_count(flow["outwardMassCounts"][side]), signed_count(flow[transfer][side])))
    assert len(seam_counts) == 2 and all(any(pair) for pair in zip(*seam_counts)), (transfer, seam_counts)
    return volume


def verify_transport_contacts(client, state):
    """Read both sides of a panel corner and a complete radial column during the first interval."""
    volume = verify_lateral_contacts(client, state, COOLING_DEPTH_METERS, "outwardSurfaceMassCounts")
    verify_lateral_contacts(client, state, SILICATE_CUTS_METERS[-2], "outwardBasalMassCounts")
    flow = volume["mantleFlow"]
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
