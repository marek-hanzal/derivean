"""Check the spherical shells, transition, central block and private metric voxel probes."""

import math

from verify_planet_material_mcp import (CORE_DEPTH_METERS, require_match, verify_material_profile,
                                        verify_voxel_material)


def verify_grid_geometry(state):
    radius = state["planetRadiusMeters"]
    assert math.isfinite(radius) and radius > 0
    area = 4 * math.pi * radius**2
    require_match("sphere area", state["totalSurfaceAreaSquareMeters"], area)
    assert state["outerRadiusMeters"] == 1.25 * radius
    assert state["panelWidth"] == 42 and state["cellCount"] == 6 * state["panelWidth"]**2


def verify_intersection(voxel, edge):
    assert voxel["edgeMeters"] == edge and voxel["volumeCubicMeters"] == edge**3
    parts = voxel["parts"]
    addresses = [part["address"] for part in parts]
    assert parts and all(part["volumeCubicMeters"] > 0 for part in parts)
    assert len({str(address) for address in addresses}) == len(parts)
    assert voxel["outsideCubicMeters"] >= 0
    total = math.fsum(part["volumeCubicMeters"] for part in parts) + voxel["outsideCubicMeters"]
    require_match("voxel closure", total, edge**3)
    assert abs(voxel["closureErrorCubicMeters"]) <= edge**3 * 1e-11
    shares = voxel["shares"]
    require_match("material coverage", math.fsum(s["volumeFraction"] for s in shares)
                  + voxel["outsideCubicMeters"] / edge**3, 1)
    verify_voxel_material(voxel)


def verify_volume_round_trip(located, indexed):
    # The point probe is unchanged. Geographic inversion can shift the metric cube a few nanometres.
    left, right = located.copy(), indexed.copy()
    actual, expected = left.pop("voxel"), right.pop("voxel")
    assert left == right
    for cube in (actual, expected):
        verify_intersection(cube, 0.125)
    assert math.dist(actual["centerMeters"], expected["centerMeters"]) < 5e-9
    for axis, original in zip(actual["axes"], expected["axes"], strict=True):
        assert math.dist(axis, original) < 1e-14
    assert actual["outsideCubicMeters"] == expected["outsideCubicMeters"]
    for part, reference in zip(actual["parts"], expected["parts"], strict=True):
        assert part["address"] == reference["address"]
        assert abs(part["volumeCubicMeters"] - reference["volumeCubicMeters"]) <= 4e-8 * 0.125**3


def verify_volume_slices(client, state):
    radius = state["planetRadiusMeters"]
    top = radius - state["outerRadiusMeters"]
    initial = state["view"]
    verify_intersection(state["player"]["footVoxel"], 0.125)
    cell_index = state["probedCell"]["gridCellIndex"]
    for layer, depth in (("cell-volume", top), ("cell-volume", top / 2), ("material", -0.125),
                         ("density", 0.0), ("specific-internal-energy", 0.125), ("cell-volume", 100.0),
                         ("density", radius / 4), ("material", 2_000_000), ("density", CORE_DEPTH_METERS - 0.125),
                         ("material", CORE_DEPTH_METERS), ("density", CORE_DEPTH_METERS + 0.125),
                         ("specific-internal-energy", radius - 1_000_000), ("cell-volume", radius)):
        view = client.call("game_set_view", {"layer": layer, "depthMeters": depth})
        current = client.call("game_get_state")
        assert view == current["view"] and view["depthMeters"] == depth and view["layer"] == layer
        probe = current["probedCell"]
        cell = client.call("game_get_planet_cell", {"cellIndex": cell_index})
        assert current["worldRunIdentifier"] == cell["worldRunIdentifier"] == state["worldRunIdentifier"]
        assert current["snapshotRevision"] == cell["snapshotRevision"] == state["snapshotRevision"]
        assert current["elapsedClock"] == cell["observedClock"] == state["elapsedClock"]
        volume = cell["volume"]
        assert probe["volumeDepthMeters"] == volume["depthMeters"] == depth
        assert probe["gridCellVolumeCubicMeters"] == volume["volumeCubicMeters"] > 0
        voxel = volume["voxel"]
        assert voxel == probe["voxel"]
        verify_intersection(voxel, 0.125)
        if depth == top:
            assert math.isclose(voxel["outsideCubicMeters"] / 0.125**3, 0.5, abs_tol=4e-8)
        elif depth == 0.0:
            assert len(voxel["parts"]) == 2 and voxel["outsideCubicMeters"] == 0
            for part in voxel["parts"]:
                # Geographic projection rounds the centre position by a few nanometres.
                assert math.isclose(part["volumeCubicMeters"] / 0.125**3, 0.5, abs_tol=4e-8)
        assert probe["materialProfile"] == volume["materialProfile"]
        verify_material_profile(volume)
        if depth in (0, CORE_DEPTH_METERS):
            materials = {stock["material"] for stock in voxel["ownerStocks"]}
            assert materials == ({"silicate"} if depth == 0 else {"metal", "silicate"})
            assert len(voxel["contacts"]) == 1 and voxel["contacts"][0]["areaSquareMeters"] > 0
        if depth == radius:
            assert volume["address"]["block"] == 6 and len(voxel["ownerStocks"]) == 8
            assert len(voxel["contacts"]) == 12
            another_ray = client.call("game_get_planet_cell", {"cellIndex": state["cellCount"] - 1})
            assert another_ray["volume"]["materialProfile"] == volume["materialProfile"]
        faces = volume["faceParts"]
        assert len(faces) == len({face["side"] for face in faces}) == 6
        assert all(face["areaSquareMeters"] > 0 for face in faces)
        on_boundary = volume["outerRadiusOnRayMeters"] == state["outerRadiusMeters"]
        assert sum(face["neighbor"] is None for face in faces) == int(on_boundary)
        if depth == 0:
            # At the reference surface the outward shell owns the point.
            inner, outer = volume["innerRadiusOnRayMeters"], volume["outerRadiusOnRayMeters"]
            assert inner == radius and outer > radius
            angle = cell["areaSquareMeters"] / radius**2
            require_match("spherical sector volume", volume["volumeCubicMeters"],
                          angle * (outer - inner) * (outer**2 + outer * inner + inner**2) / 3)
    client.call("game_set_view", initial)
    location = {"latitudeDegrees": -12.34, "longitudeDegrees": 45.0, "depthMeters": 100.0}
    original = client.call("game_get_planet_cell", location)["volume"]
    refined = dict(location, horizontalRefinements=3, depthRefinements=2)
    detail = client.call("game_get_planet_cell", refined)["volume"]
    assert detail["address"]["horizontalLevel"] == 3 and detail["address"]["depthLevel"] == 2
    verify_material_profile(original)
    verify_material_profile(detail)
    assert detail["materialProfile"] == dict(original["materialProfile"], scope="containing-volume")
    assert 0 < detail["volumeCubicMeters"] < original["volumeCubicMeters"]
    assert client.call("game_get_planet_cell", location)["volume"] == original
    assert client.call("game_get_planet_cell", refined)["volume"] == detail
    rotated = dict(refined, voxelEdgeMeters=0.25, voxelYawDegrees=12, voxelPitchDegrees=-17, voxelRollDegrees=64)
    voxel = client.call("game_get_planet_cell", rotated)["volume"]["voxel"]
    verify_intersection(voxel, 0.25)
    assert voxel["axes"] != detail["voxel"]["axes"]
    assert len({part["address"]["block"] for part in voxel["parts"]}) == 2
    for invalid in ({"voxelEdgeMeters": 0}, {"voxelPitchDegrees": "tilt"}, {"depthMeters": top - 1},
                    {"depthMeters": radius + 1}, {"depthRefinements": -1}, {"horizontalRefinements": 25},
                    {"depthRefinements": 1.5}, {"cellIndex": cell_index}, {"latitudeDegrees": -91}):
        client.call("game_get_planet_cell", {**location, **invalid}, expect_error=True)
    assert client.call("game_get_state") == state
