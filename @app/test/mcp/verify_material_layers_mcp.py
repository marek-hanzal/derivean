"""Compare map-depth diagnostics to independent point queries on a confirmed world."""

import math

from verify_material_transfer_mcp import verify_advected_fraction

DEPTH_FIELDS = {"advectedMassFraction": "1", "pressurePascals": "Pa", "pressureAnomalyPascals": "Pa",
                "speedMetersPerSecond": "m/s", "densityKilogramsPerCubicMeter": "kg/m^3",
                "specificInternalEnergyJoulesPerKilogram": "J/kg"}


def verify_depth_rankings(client, state):
    original = state["view"]
    depth = state["magmaOcean"]["upperLayerDepthMeters"]
    client.call("game_set_view", {"depthMeters": depth, "layer": "advected-mass"})
    for field, unit in DEPTH_FIELDS.items():
        ranked = client.call("game_query_planet_cells", {"field": field, "limit": 1})
        assert ranked["depthMeters"] == depth and ranked["unit"] == unit
        assert ranked["snapshotRevision"] == state["snapshotRevision"]
        assert ranked["observedClock"] == state["elapsedClock"]
        assert ranked["matchingCellCount"] == state["cellCount"]
        top = ranked["cells"][0]
        cell = client.call("game_get_planet_cell", {"cellIndex": top["cellIndex"]})
        measured = cell["volume"]["materialProfile"][field]
        assert top["value"] == top[field] == measured, (field, top["value"], top[field], measured, top["cellIndex"])
        if field == "advectedMassFraction":
            verify_advected_fraction(cell["volume"]["materialProfile"])
            assert 0 <= ranked["statistics"]["minimum"] <= measured <= 1
            assert (measured > 0) == (state["elapsedSeconds"] > 0)
        if field == "speedMetersPerSecond":
            assert (top["value"] > 0) == (state["elapsedSeconds"] > 0)
    client.call("game_set_view", {"depthMeters": 0.0, "layer": "free-surface"})
    field = "surfaceDisplacementMeters"
    heights = client.call("game_query_planet_cells", {"field": field, "limit": 1})
    assert heights["unit"] == "m" and heights["matchingCellCount"] == state["cellCount"]
    if state["elapsedSeconds"] == 0:
        assert heights["statistics"]["minimum"] == heights["statistics"]["maximum"] == 0
        client.call("game_query_planet_cells", {"field": "pressurePascals"}, expect_error=True)
        client.call("game_query_planet_cells", {"field": "advectedMassFraction"}, expect_error=True)
    else:
        highest = heights["cells"][0]
        assert heights["statistics"]["minimum"] < 0 < highest["value"]
        elevated = client.call("game_get_planet_cell", {"cellIndex": highest["cellIndex"]})
        assert highest["value"] == highest[field] == elevated[field] == elevated["volume"][field]
        assert elevated["interiorLayers"][0]["outerRadiusMeters"] == state["planetRadiusMeters"] + elevated[field]
        low = client.call("game_query_planet_cells", {"field": field, "maximumValue": 0.0, "limit": 0})
        client.call("game_set_view", {"layer": "pressure"})
        pressure = client.call("game_query_planet_cells", {"field": "pressurePascals", "limit": 1})
        assert 0 < pressure["matchingCellCount"] == state["cellCount"] - low["matchingCellCount"] < state["cellCount"]
        arrivals = client.call("game_query_planet_cells", {"field": "advectedMassFraction", "limit": 1})
        assert arrivals["matchingCellCount"] == pressure["matchingCellCount"]
        arrival = arrivals["cells"][0]
        displaced = client.call("game_get_planet_cell", {"cellIndex": arrival["cellIndex"]})
        assert arrival["value"] == displaced["volume"]["materialProfile"]["advectedMassFraction"]
        peak = pressure["cells"][0]
        detail = client.call("game_get_planet_cell", {"cellIndex": peak["cellIndex"]})
        assert peak[field] > 0 and peak["value"] == detail["volume"]["materialProfile"]["pressurePascals"]
    client.call("game_set_view", {"depthMeters": original["depthMeters"], "layer": original["layer"]})


def verify_materials(state, cell):
    core, ocean, atmosphere = state["liquidCore"], state["magmaOcean"], state["atmosphere"]
    elements = ocean["elementMassesKilograms"].keys()
    assert {"iron", "nickel", "silicon", "oxygen", "hydrogen", "carbon", "nitrogen"} <= elements
    assert all(reservoir["initialStateOnly"] is True for reservoir in (core, atmosphere, ocean))
    # Allow accumulation error across independently represented columns.
    for reservoir in (core, ocean, atmosphere, cell):
        masses = reservoir["elementMassesKilograms"]
        assert masses.keys() == elements and all(math.isfinite(value) and value >= 0 for value in masses.values())
        mass = reservoir["massKilograms"] if "massKilograms" in reservoir else reservoir["silicateMassKilograms"]
        assert math.isclose(math.fsum(masses.values()), mass, rel_tol=1e-11), (masses, mass)
    outside_core = ocean["silicateMassKilograms"] + atmosphere["massKilograms"]
    assert math.isclose(outside_core, 4.0301e24, rel_tol=1e-11), outside_core
    assert math.isclose(outside_core + core["massKilograms"], 5.9722e24, rel_tol=1e-11)
    pressures = atmosphere["partialPressuresPascals"]
    assert set(pressures) == {"molecularHydrogen", "water", "carbonMonoxide", "carbonDioxide",
                              "molecularNitrogen", "molecularOxygen", "atomicHydrogen", "atomicOxygen",
                              "atomicNitrogen", "hydroxyl", "nitrogenMonoxide"}
    assert atmosphere["surfacePressurePascals"] > 0
    assert all(math.isfinite(value) and value >= 0 for value in pressures.values())
    assert atmosphere["vaporPressurePascals"] >= 0
    assert math.isclose(math.fsum(pressures.values()) + atmosphere["vaporPressurePascals"],
                        atmosphere["surfacePressurePascals"], rel_tol=1e-11)
    assert atmosphere["meanMolarMassKilogramsPerMole"] > 0 and atmosphere["equilibrationTemperatureKelvin"] > 0
    assert math.isfinite(atmosphere["oxygenFugacityOffsetLog10"])


def verify_initial_point(profile):
    """Check storage, derived readings and the dry material reference on a homogeneous volume."""
    portion, = profile["portions"]
    assert portion["entrySide"] is None and profile["advectedMassFraction"] == 0
    assert portion["originAddress"] == profile["ownerAddress"]
    local = portion["silicateProfile"]
    assert 0 <= portion["meltFraction"] <= 1 and 0 <= local["meltVolumeFraction"] <= 1
    assert 0 < local["effectiveViscosityPascalSeconds"] < math.inf
    assert isinstance(local["extrapolatedLiquidViscosity"], bool)
    assert math.isclose(local["dryDensityKilogramsPerCubicMeter"],
                        local["storedDensityKilogramsPerCubicMeter"], rel_tol=1e-11)
    assert profile["pressurePascals"] == local["pressurePascals"]
    assert profile["pressureAnomalyPascals"] == local["pressurePascals"] - local["shellSamplePressurePascals"]
    assert profile["densityKilogramsPerCubicMeter"] == local["storedDensityKilogramsPerCubicMeter"]
    assert profile["speedMetersPerSecond"] == 0
    accounting = profile["accounting"]
    assert accounting["pendingRemainders"] == []
    assert accounting["massQuantumKilograms"] == 2.0**-50
    assert accounting["internalEnergyQuantumJoules"] == 2.0**-32
    assert accounting["momentumQuantumKilogramMetersPerSecond"] == 2.0**-44
    mass = portion["massKilograms"]
    assert portion["binary64MassStepKilograms"] == mass - math.nextafter(mass, 0)
    version, encoded = portion["exactBalance"].split(":")
    assert version == "2" and len(encoded) == 160
    raw = bytes.fromhex(encoded)
    counts = [int.from_bytes(raw[i:i + 16], "big", signed=True) for i in range(0, 80, 16)]
    assert counts[0] * 2.0**-50 == mass and counts[1] * 2.0**-32 == portion["internalEnergyJoules"]
    assert [value * 2.0**-44 for value in counts[2:]] == portion["momentumKilogramMetersPerSecond"]
    assert portion["material"] == "silicate" and portion["version"] == 2
    assert profile["specificInternalEnergyJoulesPerKilogram"] == portion["internalEnergyJoules"] / mass
