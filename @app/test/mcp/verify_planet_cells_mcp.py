"""Observe the authoritative grid, coordinate lookups and reset semantics."""

import math

from mcp_client import discover, open_game
from verify_atomic_tick_mcp import verify_mantle_balance
from verify_pre_impact_mcp import verify_pre_impact
from verify_planet_columns_mcp import (BUOYANCY_FIELD, verify_column, verify_grid_geometry,
                                       verify_volume_round_trip, verify_volume_slices)

IRRADIANCE_FIELD = "incidentSolarIrradianceWattsPerSquareMeter"
ENERGY_FIELD = "incidentSolarEnergyJoulesPerSquareMeter"
COLUMN_FIELDS = {"contactTemperatureKelvin": "K", "silicateVaporKilogramsPerSquareMeter": "kg/m^2",
                 "silicateMassKilograms": "kg", "enthalpyJoules": "J", "potentialTemperatureKelvin": "K",
                 "meltFraction": "1", BUOYANCY_FIELD: "m/s^2"}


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


def verify_column_rankings(observe, state):
    ocean = state["magmaOcean"]
    count = state["cellCount"]
    rankings = {field: observe("game_query_planet_cells", field=field, limit=1) for field in COLUMN_FIELDS}
    for field, unit in COLUMN_FIELDS.items():
        result = rankings[field]
        assert result["matchingCellCount"] == count and result["unit"] == unit
        top = result["cells"][0]
        assert "interiorLayers" not in top and "atmosphereColumn" not in top
        detail = observe("game_get_planet_cell", cellIndex=top["cellIndex"])
        if field == BUOYANCY_FIELD:
            assert result["statistics"]["minimum"] < 0 < result["statistics"]["maximum"]
            verify_column(state, detail)
        assert top["value"] == result["statistics"]["maximum"] == top[field]
        assert all(top[name] == detail[name] for name in (*COLUMN_FIELDS, "elementMassesKilograms"))
    for field in ("silicateMassKilograms", "enthalpyJoules"):
        statistics = rankings[field]["statistics"]
        assert statistics["minimum"] * count <= ocean[field] <= statistics["maximum"] * count
    assert rankings["contactTemperatureKelvin"]["statistics"]["minimum"] > 0
    assert rankings["silicateVaporKilogramsPerSquareMeter"]["statistics"]["minimum"] >= 0
    assert rankings["silicateMassKilograms"]["statistics"]["minimum"] > 0
    melt = rankings["meltFraction"]["statistics"]
    assert 0 <= melt["minimum"] <= melt["maximum"] <= 1
    temperature = rankings["potentialTemperatureKelvin"]["statistics"]
    assert 0 < temperature["minimum"] < temperature["maximum"]
    # Hot and cold columns have different masses even at equal area.
    actual, expected = temperature["massWeightedMean"], ocean["meanPotentialTemperatureKelvin"]
    assert math.isclose(actual, expected, rel_tol=1e-11), f"Got {actual} K, expected {expected} K within 1e-11 relative"


def verify_unavailable_energy(client, state, cell):
    assert state["solarEnergyIntervalSeconds"] is None and state["probedCell"][ENERGY_FIELD] is None
    assert cell["solarEnergyIntervalSeconds"] is None and cell[ENERGY_FIELD] is None
    assert all(neighbor[ENERGY_FIELD] is None for neighbor in cell["neighbors"])
    client.call("game_query_planet_cells", {"field": ENERGY_FIELD, "limit": 0}, expect_error=True)


def verify_interval_energy(client):
    client.call("game_step", {"seconds": 2})
    state = client.await_step()
    assert state["status"] == "ready" and state["solarEnergyIntervalSeconds"] == 2
    probe = state["probedCell"]
    cell = client.call("game_get_planet_cell", {"cellIndex": probe["gridCellIndex"]})
    assert cell[ENERGY_FIELD] == probe[ENERGY_FIELD] >= 0
    neighbor = cell["neighbors"][0]
    adjacent = client.call("game_get_planet_cell", {"cellIndex": neighbor["cellIndex"]})
    assert adjacent[ENERGY_FIELD] == neighbor[ENERGY_FIELD] >= 0
    ranked = client.call("game_query_planet_cells", {"field": ENERGY_FIELD, "limit": 8})
    for result in (cell, adjacent, ranked):
        assert result["worldRunIdentifier"] == state["worldRunIdentifier"]
        assert result["snapshotRevision"] == state["snapshotRevision"]
        assert result["observedClock"] == state["elapsedClock"]
        assert result["solarEnergyIntervalSeconds"] == 2
    assert ranked["matchingCellCount"] == state["cellCount"] and ranked["unit"] == "J/m^2"
    assert ranked["statistics"]["minimum"] == 0 < ranked["statistics"]["maximum"] == ranked["cells"][0]["value"]
    assert all(sample["value"] == sample[ENERGY_FIELD] for sample in ranked["cells"])

    # Exclude ties with the last result to get a complete subset for an independent weighted mean.
    brightest = [sample for sample in ranked["cells"] if sample["value"] > ranked["cells"][-1]["value"]]
    summary = client.call("game_query_planet_cells", {"field": ENERGY_FIELD, "limit": 0,
                                                       "minimumValue": brightest[-1]["value"]})
    assert not summary["cells"] and summary["matchingCellCount"] == len(brightest)
    total = math.fsum(sample["value"] * sample["areaSquareMeters"] for sample in brightest)
    mean = total / math.fsum(sample["areaSquareMeters"] for sample in brightest)
    # Allow roundoff from two summation orders over at most seven samples.
    actual = summary["statistics"]["areaWeightedMean"]
    assert math.isclose(actual, mean, rel_tol=1e-14), f"Got {actual} J/m², expected {mean} J/m² within 1e-14 relative"
    return state


def verify_grid(client, state, seed, count):
    assert state["status"] == "ready" and not state["running"]
    assert state["seed"] == seed and state["cellCount"] == state["probedCell"]["gridTotalCellCount"] == count
    assert state["elapsedSeconds"] == state["acceptedTicks"] == state["completedTicks"] == 0
    verify_grid_geometry(state)
    verify_volume_slices(client, state)

    def observe(tool, **arguments):
        result = client.call(tool, arguments)
        assert result["totalCellCount"] == count and result["seed"] == seed
        assert result["observedClock"] == state["elapsedClock"]
        for field in ("worldRunIdentifier", "snapshotRevision"):
            assert result[field] == state[field]
        return result

    cell = observe("game_get_planet_cell", cellIndex=count - 1)
    verify_unavailable_energy(client, state, cell)
    assert cell["cellIndex"] == count - 1
    assert cell["areaSquareMeters"] > 0 and len(cell["neighbors"]) == 4
    located = observe("game_get_planet_cell", latitudeDegrees=cell["latitudeDegrees"],
                      longitudeDegrees=cell["longitudeDegrees"])
    assert located["cellIndex"] == cell["cellIndex"]
    verify_volume_round_trip(located["volume"], cell["volume"])
    shared = cell["neighbors"][0]
    assert "interiorLayers" not in shared and "atmosphereColumn" not in shared
    neighbor = observe("game_get_planet_cell", cellIndex=shared["cellIndex"])
    assert all(neighbor[field] == shared[field] for field in (IRRADIANCE_FIELD, *COLUMN_FIELDS, "elementMassesKilograms"))
    reverse = next(edge for edge in neighbor["neighbors"] if edge["cellIndex"] == cell["cellIndex"])
    assert reverse["areaSquareMeters"] == cell["areaSquareMeters"]
    client.call("game_get_planet_cell", {"cellIndex": count}, expect_error=True)

    areas = observe("game_query_planet_cells", field="areaSquareMeters", limit=32)
    assert len(areas["cells"]) == 32
    assert all(sample["elementMassesKilograms"].keys() == state["magmaOcean"]["elementMassesKilograms"].keys()
               for sample in areas["cells"])
    assert areas["matchingCellCount"] == count
    assert areas["solarEnergyIntervalSeconds"] is None and areas["cells"][0][ENERGY_FIELD] is None
    assert math.isclose(areas["matchingAreaSquareMeters"], state["totalSurfaceAreaSquareMeters"], rel_tol=1e-11)
    assert areas["cells"][0]["value"] == areas["statistics"]["maximum"]
    probe = state["probedCell"]
    probed = observe("game_get_planet_cell", cellIndex=probe["gridCellIndex"])
    assert all(probed[field] == probe[field] for field in (IRRADIANCE_FIELD, *COLUMN_FIELDS, "elementMassesKilograms"))
    assert probe["atmosphereColumn"] == probed["atmosphereColumn"]
    verify_pre_impact(state)
    verify_materials(state, probed)
    verify_column(state, probed)
    verify_column_rankings(observe, state)
    incident = observe("game_query_planet_cells", field=IRRADIANCE_FIELD, limit=1)
    assert incident["matchingCellCount"] == count and incident["unit"] == "W/m^2"
    brightest = incident["cells"][0]
    assert 0 < brightest["value"] == brightest[IRRADIANCE_FIELD] == incident["statistics"]["maximum"]
    assert observe("game_get_planet_cell", cellIndex=brightest["cellIndex"])[IRRADIANCE_FIELD] == brightest["value"]
    print(f"Seed {seed}, {count} cells, radius {state['planetRadiusMeters']:.3f} m, "
          f"panel width {state['panelWidth']}")


def verify_probe_focus(client, state):
    # At startup the camera faces the player. A reset can retain a previous viewing angle.
    cell_index = state["probedCell"]["gridCellIndex"]
    for invalid in (-1, 0.1, True, 2**40):
        client.call("game_set_view", {"probeCellIndex": invalid, "depthMeters": 100}, expect_error=True)
    assert client.call("game_get_state") == state
    for projection in ("flat", "globe"):
        surface = client.call("game_set_view", {"projection": "surface"})
        client.call("game_set_view", {"projection": "surface", "probeCellIndex": 0}, expect_error=True)
        assert client.call("game_get_state")["view"] == surface
        view = client.call("game_set_view", {"projection": projection, "probeCellIndex": 0})
        assert view["projection"] == projection
        assert client.call("game_get_state")["probedCell"]["gridCellIndex"] == 0
    for selection in (0, 1, None):
        client.call("game_set_view", {"probeCellIndex": selection})
        selected = client.call("game_get_state")
        assert selected["probedCell"]["gridCellIndex"] == (cell_index if selection is None else selection)
        assert selected["player"] == state["player"]
        assert selected["snapshotRevision"] == state["snapshotRevision"]
        assert selected["elapsedClock"] == state["elapsedClock"]
    assert client.call("game_get_state") == state


def verify_planet_cells_and_snapshot_identity(binary):
    with open_game(binary, "--generation-inspector") as client:
        tools = discover(client)
        fields = tools["game_query_planet_cells"]["properties"]["field"]["enum"]
        assert {IRRADIANCE_FIELD, ENERGY_FIELD, *COLUMN_FIELDS}.issubset(fields)
        assert set(tools["game_reset"]["properties"]) == {"seed"}
        state = client.call("game_get_state")
        count = 6 * state["panelWidth"] ** 2
        verify_probe_focus(client, state)
        verify_grid(client, state, "42", count)
        for arguments in ({"seed": 73}, {"seed": "18446744073709551616"},
                          {"seed": "73", "cellCount": 2646}, {"cellCount": count}):
            client.call("game_reset", arguments, expect_error=True)
        assert client.call("game_get_state") == state
        initial = state
        state = verify_interval_energy(client)
        for field in ("preImpact", "impact", "planetRadiusMeters", "liquidCore", "atmosphere", "magmaOcean"):
            assert state[field] == initial[field]
        verify_mantle_balance(state, initial)
        queued = client.call("game_step", {"seconds": state["sun"]["meanSolarDaySeconds"] + 1})
        if queued["status"] == "computing":
            assert queued["snapshotRevision"] == state["snapshotRevision"] and queued["solarEnergyIntervalSeconds"] == 2
            assert queued["probedCell"][ENERGY_FIELD] == state["probedCell"][ENERGY_FIELD]
        long_step = client.await_step()
        assert long_step["status"] == "ready" and long_step["snapshotRevision"] == state["snapshotRevision"] + 1
        verify_unavailable_energy(client, long_step, client.call("game_get_planet_cell", {"cellIndex": 42}))
        client.call("game_step", {"seconds": 1})
        state = client.await_step()
        assert state["solarEnergyIntervalSeconds"] == 1
        maximum_seed = "18446744073709551615"
        for arguments, seed in (({"seed": "73"}, "73"), ({}, "73"),
                                ({"seed": maximum_seed}, maximum_seed), ({}, maximum_seed)):
            reset = client.call("game_reset", arguments)
            assert reset["worldRunIdentifier"] != state["worldRunIdentifier"]
            verify_grid(client, reset, seed, count)
            if seed == state["seed"]:
                assert reset["preImpact"] == state["preImpact"]
                assert reset["impact"] == state["impact"]
                assert reset["planetRadiusMeters"] == state["planetRadiusMeters"]
                assert reset["liquidCore"] == state["liquidCore"]
                assert reset["atmosphere"] == state["atmosphere"]
                for element, mass in state["magmaOcean"]["elementMassesKilograms"].items():
                    actual = reset["magmaOcean"]["elementMassesKilograms"][element]
                    assert math.isclose(actual, mass, rel_tol=1e-11), (element, actual, mass)
            else:
                assert reset["atmosphere"]["surfacePressurePascals"] != state["atmosphere"]["surfacePressurePascals"]
            before, after = state["probedCell"], reset["probedCell"]
            assert before["gridCellIndex"] == after["gridCellIndex"]
            if seed == state["seed"]:
                assert all(before[field] == after[field] for field in (*COLUMN_FIELDS, "elementMassesKilograms"))
            else:
                assert reset["preImpact"] != state["preImpact"]
                # These two seeds give different volatile inventories on the very same grid resolution.
                assert reset["planetRadiusMeters"] != state["planetRadiusMeters"]
            state = reset
