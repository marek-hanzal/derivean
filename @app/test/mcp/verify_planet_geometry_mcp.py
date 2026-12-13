"""Check the spherical shells, transition, central block and private metric voxel probes."""

import math

from verify_planet_material_mcp import (CORE_DEPTH_METERS, PARTIAL_MELT_DEPTH_METERS, SHELL_DEPTH_METERS,
                                        SILICATE_CUTS_METERS, require_match, verify_voxel_material)
from verify_thermal_evolution import verify_cell_profiles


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
    # The initial survey and the metric cube share a point. Geographic inversion
    # can shift both copies by a few nanometres without changing the column.
    def column(volume):
        fields = volume.copy()
        cube = fields.pop("voxel")
        survey = fields["faults"].copy()
        assert survey.pop("pointMeters") == cube["centerMeters"]
        assert survey["traces"] == []
        fields["faults"] = survey
        return fields

    assert column(located) == column(indexed)
    actual, expected = located["voxel"], indexed["voxel"]
    for cube in (actual, expected):
        verify_intersection(cube, 0.125)
    assert math.dist(actual["centerMeters"], expected["centerMeters"]) < 5e-9
    for axis, original in zip(actual["axes"], expected["axes"], strict=True):
        assert math.dist(axis, original) < 1e-14
    assert actual["outsideCubicMeters"] == expected["outsideCubicMeters"]
    for part, reference in zip(actual["parts"], expected["parts"], strict=True):
        assert part["address"] == reference["address"]
        assert abs(part["volumeCubicMeters"] - reference["volumeCubicMeters"]) <= 4e-8 * 0.125**3


def verify_radial_cuts(client, state):
    # The first sphere follows 21 transition intervals. Check every mantle cut even without material contrast.
    for outer_plane, cut in enumerate((CORE_DEPTH_METERS, *SILICATE_CUTS_METERS, 0), start=21):
        # At 28.4 nm, the represented radius lies 28.405 nm below the core cut but only
        # 27.940 nm below the remaining cuts. Comparing depth differences misses that distinction.
        middle_plane = outer_plane - 1 if cut == CORE_DEPTH_METERS else outer_plane
        for offset, plane in ((-0.125, outer_plane), (0, outer_plane), (28e-9, outer_plane),
                              (28.4e-9, middle_plane), (30e-9, outer_plane - 1)):
            depth = cut + offset
            samples = []
            for index in (11, 2681):
                cell = client.call("game_get_planet_cell", {"cellIndex": index, "depthMeters": depth})
                assert cell["worldRunIdentifier"] == state["worldRunIdentifier"]
                assert cell["snapshotRevision"] == state["snapshotRevision"]
                assert cell["observedClock"] == state["elapsedClock"]
                volume = cell["volume"]
                assert volume["address"]["root"][2] == plane, (index, depth, volume["address"], plane)
                verify_cell_profiles(cell, depth)
                samples.append(volume["hydrostatics"])
            assert samples[0] == samples[1], (depth, samples)


def read_seed_profiles(client, state, *, reverse=False):
    # Cross the same panel seam at several mantle depths and just inside the core.
    longitudes = (44.9999, 45.0001)
    sites = [(longitude, depth) for longitude in longitudes
             for depth in (750, 150_000, 400_000, PARTIAL_MELT_DEPTH_METERS, 2_000_000, CORE_DEPTH_METERS + 0.125)]
    profiles = {}
    for longitude, depth in (reversed(sites) if reverse else sites):
        samples = {}
        location = dict(latitudeDegrees=13, longitudeDegrees=longitude, depthMeters=depth)
        refined = dict(location, horizontalRefinements=3, depthRefinements=2)
        for query in ((refined, location) if reverse else (location, refined)):
            cell = client.call("game_get_planet_cell", query)
            assert cell["worldRunIdentifier"] == state["worldRunIdentifier"] and cell["seed"] == state["seed"]
            assert cell["snapshotRevision"] == state["snapshotRevision"]
            assert cell["observedClock"] == state["elapsedClock"]
            volume = cell["volume"]
            verify_cell_profiles(cell, depth)
            assert volume["address"]["horizontalLevel"] == query.get("horizontalRefinements", 0)
            assert volume["address"]["depthLevel"] == query.get("depthRefinements", 0)
            profile = volume["materialProfile"]
            samples[profile["scope"]] = profile
        assert samples["containing-volume"] == dict(samples["volume"], scope="containing-volume")
        profiles[longitude, depth] = samples["volume"]
    for longitude in longitudes:
        assert len({profiles[longitude, depth]["portions"][0]["identifier"]
                    for depth in (750, 150_000, 400_000, 2_000_000)}) == 4
        # Both samples lie between the 1/16 and 1/4 radius cuts. Only the local pressure changes.
        shallow = profiles[longitude, 400_000]
        deep = profiles[longitude, PARTIAL_MELT_DEPTH_METERS]
        assert shallow["ownerAddress"] == deep["ownerAddress"] and shallow["portions"] == deep["portions"]
        upper, lower = shallow["silicate"], deep["silicate"]
        assert upper["meltMassFraction"] == 1 and 0 < lower["meltMassFraction"] < 1, (longitude, upper, lower)
        for field in ("solidusKelvin", "liquidusKelvin", "temperatureKelvin"):
            assert upper[field] < lower[field], (longitude, field, upper, lower)
    assert len({profile["ownerAddress"]["block"] for profile in profiles.values()}) == 2
    return profiles


def verify_volume_slices(client, state):
    radius = state["planetRadiusMeters"]
    top = radius - state["outerRadiusMeters"]
    initial = state["view"]
    verify_intersection(state["player"]["footVoxel"], 0.125)
    cell_index = state["probedCell"]["gridCellIndex"]
    for layer, depth in (("surface-height", 0), ("cell-volume", top), ("gravity", top / 2), ("material", -0.125),
                         ("density", 0.0), ("specific-internal-energy", 0.125), ("cell-volume", 100.0),
                         ("energy-deviation", 750), ("energy-deviation", CORE_DEPTH_METERS + 0.125),
                         ("temperature", 0), ("temperature", 750), ("melt-fraction", 750),
                         ("melt-fraction", PARTIAL_MELT_DEPTH_METERS), ("temperature", PARTIAL_MELT_DEPTH_METERS),
                         ("pressure", SHELL_DEPTH_METERS), ("material", 2_000_000),
                         ("shear-strength", 2_000_000), ("shell-thickness", top),
                         ("density", CORE_DEPTH_METERS - 0.125), ("material", CORE_DEPTH_METERS),
                         ("temperature", CORE_DEPTH_METERS + 28e-9), ("melt-fraction", CORE_DEPTH_METERS + 28.4e-9),
                         ("density", CORE_DEPTH_METERS + 0.125),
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
        verify_cell_profiles(cell, depth, probe)
        assert volume["shellThicknessMeters"] == 0, (depth, volume["shellThicknessMeters"], "m at molten start")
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
        if depth in (0, CORE_DEPTH_METERS):
            materials = {stock["material"] for stock in voxel["ownerStocks"]}
            assert materials == ({"silicate"} if depth == 0 else {"metal", "silicate"})
            assert len(voxel["contacts"]) == 1 and voxel["contacts"][0]["areaSquareMeters"] > 0
        if depth == radius:
            assert volume["address"]["block"] == 6 and len(voxel["ownerStocks"]) == 8
            assert len(voxel["contacts"]) == 12
            another_ray = client.call("game_get_planet_cell", {"cellIndex": state["cellCount"] - 1})
            assert another_ray["volume"]["materialProfile"] == volume["materialProfile"]
            assert another_ray["volume"]["hydrostatics"] == volume["hydrostatics"]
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
    original_cell = client.call("game_get_planet_cell", location)
    original = original_cell["volume"]
    refined = dict(location, horizontalRefinements=3, depthRefinements=2)
    detail_cell = client.call("game_get_planet_cell", refined)
    detail = detail_cell["volume"]
    assert detail["address"]["horizontalLevel"] == 3 and detail["address"]["depthLevel"] == 2
    verify_cell_profiles(original_cell, location["depthMeters"])
    verify_cell_profiles(detail_cell, location["depthMeters"])
    assert detail["hydrostatics"] == original["hydrostatics"]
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
