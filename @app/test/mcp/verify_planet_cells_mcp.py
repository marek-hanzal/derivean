"""Observe both authoritative grids, coordinate lookups and reset semantics."""

import math

from mcp_client import discover, open_game

IRRADIANCE_FIELD = "incidentSolarIrradianceWattsPerSquareMeter"
ENERGY_FIELD = "incidentSolarEnergyJoulesPerSquareMeter"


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
    assert cell["areaSquareMeters"] > 0 and cell["polygonSideCount"] == len(cell["neighbors"])
    assert observe("game_get_planet_cell", latitudeDegrees=cell["latitudeDegrees"],
                   longitudeDegrees=cell["longitudeDegrees"]) == cell
    shared = cell["neighbors"][0]
    neighbor = observe("game_get_planet_cell", cellIndex=shared["cellIndex"])
    assert neighbor[IRRADIANCE_FIELD] == shared[IRRADIANCE_FIELD]
    reverse = next(edge for edge in neighbor["neighbors"] if edge["cellIndex"] == cell["cellIndex"])
    for field in ("edgeIndex", "edgeLengthMeters", "centerDistanceMeters"):
        assert reverse[field] == shared[field]
    client.call("game_get_planet_cell", {"cellIndex": count}, expect_error=True)

    areas = observe("game_query_planet_cells", field="areaSquareMeters", limit=1)
    assert areas["matchingCellCount"] == count
    assert areas["solarEnergyIntervalSeconds"] is None and areas["cells"][0][ENERGY_FIELD] is None
    assert math.isclose(areas["matchingAreaSquareMeters"], state["totalSurfaceAreaSquareMeters"], rel_tol=1e-11)
    assert areas["cells"][0]["value"] == areas["statistics"]["maximum"]
    pentagons = observe("game_query_planet_cells", field="polygonSideCount", maximumValue=5, limit=0)
    assert pentagons["matchingCellCount"] == 12 and not pentagons["cells"]
    probe = state["probedCell"]
    assert observe("game_get_planet_cell", cellIndex=probe["gridCellIndex"])[IRRADIANCE_FIELD] == probe[IRRADIANCE_FIELD]
    incident = observe("game_query_planet_cells", field=IRRADIANCE_FIELD, limit=1)
    assert incident["matchingCellCount"] == count and incident["unit"] == "W/m^2"
    brightest = incident["cells"][0]
    assert 0 < brightest["value"] == brightest[IRRADIANCE_FIELD] == incident["statistics"]["maximum"]
    assert observe("game_get_planet_cell", cellIndex=brightest["cellIndex"])[IRRADIANCE_FIELD] == brightest["value"]
    print(f"Seed {seed}, {count} cells, spacing {state['meanCellSpacingKilometers']:.2f} km")


def verify_planet_cells_and_snapshot_identity(binary):
    with open_game(binary, "--generation-inspector") as client:
        tools = discover(client)
        fields = tools["game_query_planet_cells"]["properties"]["field"]["enum"]
        assert {IRRADIANCE_FIELD, ENERGY_FIELD}.issubset(fields)
        assert set(tools["game_reset"]["properties"]["cellCount"]["enum"]) == {2562, 10242}
        state = client.call("game_get_state")
        verify_grid(client, state, "42", 10242)
        for arguments in ({"seed": 73}, {"seed": "18446744073709551616"}, {"seed": "73", "cellCount": 1024}):
            client.call("game_reset", arguments, expect_error=True)
        assert client.call("game_get_state") == state
        state = verify_interval_energy(client)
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
        for arguments, seed, count in (({"seed": "73", "cellCount": 2562}, "73", 2562),
                                       ({}, "73", 2562),
                                       ({"seed": maximum_seed}, maximum_seed, 2562),
                                       ({"cellCount": 10242}, maximum_seed, 10242)):
            reset = client.call("game_reset", arguments)
            assert reset["worldRunIdentifier"] != state["worldRunIdentifier"]
            verify_grid(client, reset, seed, count)
            state = reset
