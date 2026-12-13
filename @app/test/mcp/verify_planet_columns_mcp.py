"""Independent closure checks on the depth samples of one committed column."""

import math

BUOYANCY_FIELD = "upperLayerBuoyancyMetersPerSecondSquared"


def require_match(quantity, actual, expected):
    # Covers summation over surface polygons and roundoff in spherical volumes.
    assert math.isclose(actual, expected, rel_tol=1e-11), (quantity, actual, expected)


def verify_grid_geometry(state):
    radius = state["planetRadiusMeters"]
    assert math.isfinite(radius) and 0 < state["liquidCore"]["radiusMeters"] < radius
    area = 4 * math.pi * radius**2
    require_match("sphere area", state["totalSurfaceAreaSquareMeters"], area)
    assert state["outerRadiusMeters"] > radius
    assert state["cellCount"] == 6 * state["panelWidth"]**2


def verify_intersection(voxel, edge):
    assert voxel["edgeMeters"] == edge and voxel["volumeCubicMeters"] == edge**3
    parts = voxel["parts"]
    addresses = [part["address"] for part in parts]
    assert all(part["volumeCubicMeters"] > 0 for part in parts)
    assert len({str(address) for address in addresses}) == len(parts)
    assert voxel["outsideCubicMeters"] >= 0
    total = math.fsum(part["volumeCubicMeters"] for part in parts) + voxel["outsideCubicMeters"]
    require_match("voxel closure", total, edge**3)
    assert abs(voxel["closureErrorCubicMeters"]) <= edge**3 * 1e-11
    shares = voxel["shares"]
    require_match("material coverage", math.fsum(s["volumeFraction"] for s in shares)
                  + voxel["outsideCubicMeters"] / edge**3, 1)
    energies = [owner["specificEnthalpyJoulesPerKilogram"] for share in shares for owner in share["owners"]]
    assert voxel["minimumSpecificEnthalpyJoulesPerKilogram"] == min(energies, default=None)
    assert voxel["maximumSpecificEnthalpyJoulesPerKilogram"] == max(energies, default=None)
    for contact in voxel["contacts"]:
        assert contact["areaSquareMeters"] > 0
        assert voxel["components"][contact["firstComponent"]]["share"] == contact["firstShare"]
        assert voxel["components"][contact["secondComponent"]]["share"] == contact["secondShare"]
        assert shares[contact["firstShare"]]["owners"] != shares[contact["secondShare"]]["owners"]
        assert math.hypot(*contact["areaVectorSquareMeters"]) <= contact["areaSquareMeters"] + 1e-12 * edge**2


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
    for depth in (top, -100.0, 0.0, 100.0, radius):
        view = client.call("game_set_view", {"layer": "cell-volume", "depthMeters": depth})
        current = client.call("game_get_state")
        assert view == current["view"] and view["depthMeters"] == depth
        probe = current["probedCell"]
        cell = client.call("game_get_planet_cell", {"cellIndex": cell_index})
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
            assert not voxel["contacts"]
            assert [share["state"] for share in voxel["shares"]] == ["single", "unavailable"]
            assert "projectedMassKilograms" not in voxel["shares"][1]
        profile = volume["materialProfile"]
        assert probe["materialProfile"] == profile
        if depth == 100.0:
            assert profile["state"] == "single" and profile["scope"] == "volume"
            assert profile["ownerAddress"] == volume["address"]
            assert profile["portions"] == cell["interiorLayers"][0]["portions"]
            portion = profile["portions"][0]
            assert portion["originAddress"] == profile["ownerAddress"]
            local = portion["silicateProfile"]
            assert 0 <= portion["meltFraction"] <= 1 and 0 <= local["meltVolumeFraction"] <= 1
            assert 0 < local["effectiveViscosityPascalSeconds"] < math.inf
            assert isinstance(local["extrapolatedLiquidViscosity"], bool)
            assert math.isclose(local["dryDensityKilogramsPerCubicMeter"],
                                local["storedDensityKilogramsPerCubicMeter"], rel_tol=1e-11)
            accounting = profile["accounting"]
            assert accounting["pendingRemainders"] == []
            assert accounting["massQuantumKilograms"] == 2.0**-50
            assert accounting["enthalpyQuantumJoules"] == 2.0**-32
            assert accounting["momentumQuantumKilogramMetersPerSecond"] == 2.0**-44
            mass = portion["massKilograms"]
            assert portion["binary64MassStepKilograms"] == mass - math.nextafter(mass, 0)
            version, encoded = portion["exactBalance"].split(":")
            assert version == "1" and len(encoded) == 160
            raw = bytes.fromhex(encoded)
            counts = [int.from_bytes(raw[i:i + 16], "big", signed=True) for i in range(0, 80, 16)]
            assert counts[0] * 2.0**-50 == mass and counts[1] * 2.0**-32 == portion["enthalpyJoules"]
            assert [value * 2.0**-44 for value in counts[2:]] == portion["momentumKilogramMetersPerSecond"]
            assert portion["material"] == "silicate" and portion["version"] == 1
            require_match("specific enthalpy", profile["specificEnthalpyJoulesPerKilogram"],
                          portion["enthalpyJoules"] / portion["massKilograms"])
            client.call("game_set_view", {"layer": "specific-enthalpy"})
            assert client.call("game_get_state")["probedCell"]["materialProfile"] == profile
        else:
            assert profile == {"state": "unavailable"}
        faces = volume["faceParts"]
        assert len(faces) == len({face["side"] for face in faces}) == 6
        assert all(face["areaSquareMeters"] > 0 for face in faces)
        assert sum(face["neighbor"] is None for face in faces) == int(depth == top)
        if depth == 100.0:
            require_match("top interior volume", volume["volumeCubicMeters"],
                          cell["interiorLayers"][0]["volumeCubicMeters"])
    boundary = radius - cell["interiorLayers"][0]["innerRadiusMeters"]
    client.call("game_set_view", {"layer": "cell-volume", "depthMeters": boundary})
    voxel = client.call("game_get_state")["probedCell"]["voxel"]
    assert voxel == client.call("game_get_planet_cell", {"cellIndex": cell_index})["volume"]["voxel"]
    assert len(voxel["shares"]) == 2 and len(voxel["contacts"]) == 1
    for share in voxel["shares"]:
        assert math.isclose(share["volumeFraction"], 0.5, abs_tol=4e-8)
        assert share["owners"][0]["name"] == "silicate"
    require_match("clipped spherical interface", voxel["contacts"][0]["areaSquareMeters"], 0.125**2)
    rotated = client.call("game_get_planet_cell", {"cellIndex": cell_index, "voxelPitchDegrees": 30,
                                                   "horizontalRefinements": 3, "depthRefinements": 2})
    require_match("inclined spherical interface", rotated["volume"]["voxel"]["contacts"][0]["areaSquareMeters"],
                  0.125**2 / math.cos(math.radians(30)))
    client.call("game_set_view", initial)
    location = {"latitudeDegrees": -12.34, "longitudeDegrees": 45.0, "depthMeters": 100.0}
    original = client.call("game_get_planet_cell", location)["volume"]
    refined = dict(location, horizontalRefinements=3, depthRefinements=2)
    detail = client.call("game_get_planet_cell", refined)["volume"]
    assert detail["address"]["horizontalLevel"] == 3 and detail["address"]["depthLevel"] == 2
    assert detail["materialProfile"]["scope"] == "containing-volume"
    assert detail["materialProfile"]["ownerAddress"] == original["address"]
    assert detail["materialProfile"]["portions"] == original["materialProfile"]["portions"]
    assert 0 < detail["volumeCubicMeters"] < original["volumeCubicMeters"]
    assert client.call("game_get_planet_cell", location)["volume"] == original
    assert client.call("game_get_planet_cell", refined)["volume"] == detail
    rotated = dict(refined, voxelEdgeMeters=0.25, voxelYawDegrees=12, voxelPitchDegrees=-17, voxelRollDegrees=64)
    voxel = client.call("game_get_planet_cell", rotated)["volume"]["voxel"]
    verify_intersection(voxel, 0.25)
    assert voxel["axes"] != detail["voxel"]["axes"]
    assert len({part["address"]["block"] for part in voxel["parts"]}) == 2
    for invalid in ({"voxelEdgeMeters": 0}, {"voxelPitchDegrees": "tilt"}, {"depthMeters": top - 1}, {"depthMeters": radius + 1}, {"depthRefinements": -1},
                    {"horizontalRefinements": 25}, {"depthRefinements": 1.5}):
        client.call("game_get_planet_cell", {**location, **invalid}, expect_error=True)
    assert client.call("game_get_state") == state


def verify_column(state, cell):
    ocean, core, atmosphere = state["magmaOcean"], state["liquidCore"], state["atmosphere"]
    layers = cell["interiorLayers"]
    column = cell["atmosphereColumn"]
    assert len(layers) == ocean["layerCount"] > 1
    at_origin = state["elapsedClock"] == {"epochSeconds": 0, "localSeconds": 0}
    surface_radius = state["planetRadiusMeters"]
    assert math.isfinite(core["boundaryTemperatureKelvin"]) and core["boundaryTemperatureKelvin"] > 0
    require_match("top depth", ocean["upperLayerDepthMeters"], surface_radius - layers[0]["sampleRadiusMeters"])
    assert cell[BUOYANCY_FIELD] == layers[0]["buoyancyMetersPerSecondSquared"]
    angle = cell["areaSquareMeters"] / surface_radius**2
    previous_radius = surface_radius
    previous_pressure = atmosphere["surfacePressurePascals"]
    portions = []
    for layer in layers:
        outer, inner = layer["outerRadiusMeters"], layer["innerRadiusMeters"]
        require_match("shared face", outer, previous_radius)
        assert outer > layer["sampleRadiusMeters"] > inner > 0
        require_match("shared pressure", layer["outerPressurePascals"], previous_pressure)
        assert previous_pressure < layer["samplePressurePascals"] < layer["innerPressurePascals"]
        previous_radius, previous_pressure = inner, layer["innerPressurePascals"]
        volume = angle * (outer**3 - inner**3) / 3
        require_match("sector volume", layer["volumeCubicMeters"], volume)
        mass = math.fsum(portion["massKilograms"] for portion in layer["portions"])
        density = layer["bulkDensityKilogramsPerCubicMeter"]
        require_match("bulk density", density, mass / volume)
        assert layer["referenceDensityKilogramsPerCubicMeter"] > 0
        if at_origin:
            require_match("shell density", layer["referenceDensityKilogramsPerCubicMeter"],
                          density - layer["densityAnomalyKilogramsPerCubicMeter"])
        gravity = layer["gravityMetersPerSecondSquared"]
        assert gravity > 0 and density > 0 and layer["temperatureKelvin"] > 0
        require_match("radial buoyancy", layer["buoyancyMetersPerSecondSquared"],
                      -gravity * layer["densityAnomalyKilogramsPerCubicMeter"] / density)
        portions.extend(layer["portions"])
    require_match("core radius", core["radiusMeters"], previous_radius)
    require_match("core pressure", core["boundaryPressurePascals"], previous_pressure)
    mantle_volume = math.fsum(layer["volumeCubicMeters"] for layer in layers) * (4 * math.pi / angle)
    require_match("mantle volume", mantle_volume, 4 * math.pi * (surface_radius**3 - core["radiusMeters"]**3) / 3)
    for portion in portions:
        elements = portion["elementMassesKilograms"]
        assert elements.keys() == cell["elementMassesKilograms"].keys()
        assert all(math.isfinite(value) and value >= 0 for value in elements.values())
        require_match("portion mass", portion["massKilograms"], math.fsum(elements.values()))
        if at_origin:
            assert portion["momentumKilogramMetersPerSecond"] == [0, 0, 0]
        assert portion["potentialTemperatureKelvin"] > 0 and 0 <= portion["meltFraction"] <= 1
        assert portion["impactHeatingBasis"] == "before-surface-exchange"
        assert portion["impactHeatingJoules"] > 0
    for field in ("meltFraction", "potentialTemperatureKelvin"):
        weighted = math.fsum(part[field] * part["massKilograms"] for part in portions)
        require_match(field, weighted / cell["silicateMassKilograms"], cell[field])
    if at_origin:
        before_contact = cell["silicateMassKilograms"] + column["massFromRockKilograms"]
        inherited = state["impact"]["inheritedEnthalpyJoulesPerKilogram"] * before_contact
        require_match("column heating", math.fsum(part["impactHeatingJoules"] for part in portions),
                      cell["enthalpyJoules"] + column["energyFromRockJoules"] - inherited)
    for element, mass in cell["elementMassesKilograms"].items():
        require_match(element, math.fsum(part["elementMassesKilograms"][element] for part in portions), mass)
    require_match("enthalpy", math.fsum(part["enthalpyJoules"] for part in portions), cell["enthalpyJoules"])
    assert column["momentumKilogramMetersPerSecond"] == [0, 0, 0]
    assert column["gasMoles"].keys() == atmosphere["partialPressuresPascals"].keys()
    assert all(value >= 0 for value in column["gasMoles"].values())
    assert column["contactTemperatureKelvin"] == cell["contactTemperatureKelvin"] > 0
    assert column["extrapolatedVaporPressure"] == (column["contactTemperatureKelvin"] > 4000)
    require_match("partial pressures", math.fsum(column["partialPressuresPascals"].values())
                  + column["vaporPressurePascals"], column["surfacePressurePascals"])
    assert column["silicateVaporKilogramsPerSquareMeter"] == cell["silicateVaporKilogramsPerSquareMeter"]
    vapor = column["vaporElementMassesKilograms"]
    assert vapor.keys() == cell["elementMassesKilograms"].keys() and all(value >= 0 for value in vapor.values())
    vapor_mass = math.fsum(vapor.values())
    require_match("vapor per area", vapor_mass / cell["areaSquareMeters"], cell["silicateVaporKilogramsPerSquareMeter"])
    # CIAAW abridged weights on the same basis as the gas inventory, in g/mol.
    weights = {"molecularHydrogen": 2.016, "water": 18.015, "carbonMonoxide": 28.010, "carbonDioxide": 44.009,
               "molecularNitrogen": 28.014, "molecularOxygen": 31.998, "atomicHydrogen": 1.008, "atomicOxygen": 15.999,
               "hydroxyl": 17.007, "atomicNitrogen": 14.007, "nitrogenMonoxide": 30.006}
    mass = vapor_mass + math.fsum(weights[gas] * moles / 1000 for gas, moles in column["gasMoles"].items())
    gravity = atmosphere["surfacePressurePascals"] * state["totalSurfaceAreaSquareMeters"] / atmosphere["massKilograms"]
    require_match("local gas load", column["surfacePressurePascals"], gravity * mass / cell["areaSquareMeters"])
    assert math.isfinite(column["gasEnthalpyJoules"]) and math.isfinite(column["energyResidualJoules"])
