"""Observe the authoritative grid, coordinate lookups and reset semantics."""

import math

from mcp_client import discover, open_game
from verify_planet_material_mcp import DEVIATION_FIELD, REFERENCE_ENERGY
from verify_surface_mcp import HEIGHT_FIELD, verify_surface_extremes, verify_transport_contacts
from verify_thermal_evolution import verify_cell_profiles
from verify_planet_geometry_mcp import (read_seed_profiles, verify_grid_geometry, verify_radial_cuts,
                                        verify_volume_round_trip, verify_volume_slices)

IRRADIANCE_FIELD = "incidentSolarIrradianceWattsPerSquareMeter"
ENERGY_FIELD = "incidentSolarEnergyJoulesPerSquareMeter"
AREA_FIELD = "areaSquareMeters"
CELL_FIELDS = {"cellIndex", "latitudeDegrees", "longitudeDegrees", AREA_FIELD, HEIGHT_FIELD, IRRADIANCE_FIELD, ENERGY_FIELD}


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
    verify_cell_profiles(cell, state["view"]["depthMeters"], probe)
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
    heights = observe("game_query_planet_cells", field=HEIGHT_FIELD, limit=1)
    assert heights["unit"] == "m" and heights["matchingCellCount"] == count
    assert heights["statistics"]["minimum"] == heights["statistics"]["maximum"] == 0
    assert cell[HEIGHT_FIELD] == heights["cells"][0]["value"] == heights["cells"][0][HEIGHT_FIELD] == 0
    assert cell["areaSquareMeters"] > 0 and len(cell["neighbors"]) == 4
    located = observe("game_get_planet_cell", latitudeDegrees=cell["latitudeDegrees"],
                      longitudeDegrees=cell["longitudeDegrees"])
    assert located["cellIndex"] == cell["cellIndex"]
    verify_volume_round_trip(located["volume"], cell["volume"])
    shared = cell["neighbors"][0]
    assert set(shared) == CELL_FIELDS
    neighbor = observe("game_get_planet_cell", cellIndex=shared["cellIndex"])
    assert all(neighbor[field] == shared[field] for field in shared)
    reverse = next(edge for edge in neighbor["neighbors"] if edge["cellIndex"] == cell["cellIndex"])
    assert reverse["areaSquareMeters"] == cell["areaSquareMeters"]
    client.call("game_get_planet_cell", {"cellIndex": count}, expect_error=True)

    areas = observe("game_query_planet_cells", field="areaSquareMeters", limit=32)
    assert len(areas["cells"]) == 32
    assert areas["unit"] == "m^2" and all(set(sample) == CELL_FIELDS | {"value"} for sample in areas["cells"])
    assert all(sample["value"] == sample[AREA_FIELD] for sample in areas["cells"])
    assert areas["cells"] == sorted(areas["cells"], key=lambda sample: (-sample["value"], sample["cellIndex"]))
    assert areas["matchingCellCount"] == count
    assert areas["solarEnergyIntervalSeconds"] is None and areas["cells"][0][ENERGY_FIELD] is None
    assert math.isclose(areas["matchingAreaSquareMeters"], state["totalSurfaceAreaSquareMeters"], rel_tol=1e-11)
    assert areas["cells"][0]["value"] == areas["statistics"]["maximum"]
    smallest = observe("game_query_planet_cells", field=AREA_FIELD, order="ascending", limit=1)
    assert smallest["cells"][0]["value"] == areas["statistics"]["minimum"] > 0
    empty = observe("game_query_planet_cells", field=AREA_FIELD, maximumValue=0)
    assert not empty["cells"] and empty["matchingCellCount"] == 0 and empty["statistics"] is None
    probe = state["probedCell"]
    probed = observe("game_get_planet_cell", cellIndex=probe["gridCellIndex"])
    assert all(probed[field] == probe[field] for field in (IRRADIANCE_FIELD, ENERGY_FIELD))
    assert math.isclose(probe["gridCellAreaSquareKilometers"], probed[AREA_FIELD] * 1e-6, rel_tol=1e-15)
    assert probe["voxel"] == probed["volume"]["voxel"]
    verify_cell_profiles(probed, state["view"]["depthMeters"], probe)
    incident = observe("game_query_planet_cells", field=IRRADIANCE_FIELD, limit=1)
    assert incident["matchingCellCount"] == count and incident["unit"] == "W/m^2"
    # The illuminated disk projects one quarter of the sphere's area. Allow summation over the full grid.
    actual = incident["statistics"]["areaWeightedMean"]
    expected = state["sun"]["irradianceWattsPerSquareMeter"] / 4
    assert math.isclose(actual, expected, rel_tol=1e-11), (actual, expected, "W/m²")
    brightest = incident["cells"][0]
    assert 0 < brightest["value"] == brightest[IRRADIANCE_FIELD] == incident["statistics"]["maximum"]
    assert observe("game_get_planet_cell", cellIndex=brightest["cellIndex"])[IRRADIANCE_FIELD] == brightest["value"]
    events = client.call("game_find_planet_events")
    assert events["events"] == [] and events["observedClock"] == state["elapsedClock"]
    assert events["worldRunIdentifier"] == state["worldRunIdentifier"]
    assert events["snapshotRevision"] == state["snapshotRevision"]
    print(f"Seed {seed}, {count} cells, radius {state['planetRadiusMeters']:.3f} m, panel width {state['panelWidth']}")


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


def verify_planet_cells_and_snapshot_identity(binary, *, solar_day=False):
    with open_game(binary, "--generation-inspector") as client:
        tools = discover(client)
        fields = tools["game_query_planet_cells"]["properties"]["field"]["enum"]
        assert set(fields) == {AREA_FIELD, HEIGHT_FIELD, IRRADIANCE_FIELD, ENERGY_FIELD}
        assert set(tools) == {"game_get_state", "game_step", "game_set_running", "game_reset", "game_save_checkpoint",
                              "game_set_view", "game_screenshot", "game_get_planet_cell", "game_query_planet_cells",
                              "game_find_planet_events", "game_visit_surface", "game_control_player"}
        assert set(tools["game_get_planet_cell"]["properties"]) == {
            "cellIndex", "latitudeDegrees", "longitudeDegrees", "depthMeters", "horizontalRefinements",
            "depthRefinements", "voxelEdgeMeters", "voxelYawDegrees", "voxelPitchDegrees", "voxelRollDegrees"}

        assert set(tools["game_reset"]["properties"]) == {"seed"}
        state = client.call("game_get_state")
        count = 6 * state["panelWidth"] ** 2
        verify_probe_focus(client, state)
        verify_grid(client, state, "42", count)
        verify_radial_cuts(client, state)
        for arguments in ({"seed": 73}, {"seed": "18446744073709551616"},
                          {"seed": "73", "cellCount": 2646}, {"cellCount": count}):
            client.call("game_reset", arguments, expect_error=True)
        for arguments in ({"field": "invalid"}, {"field": AREA_FIELD, "minimumValue": 2, "maximumValue": 1},
                          {"field": AREA_FIELD, "limit": 33}, {"field": AREA_FIELD, "order": "invalid"}):
            client.call("game_query_planet_cells", arguments, expect_error=True)
        assert client.call("game_get_state") == state
        initial = state
        profiles = {"42": read_seed_profiles(client, initial)}
        state = verify_interval_energy(client)
        verify_surface_extremes(client, state)
        verify_transport_contacts(client, state)
        duration = state["sun"]["meanSolarDaySeconds"] + 1 if solar_day else 0.25
        queued = client.call("game_step", {"seconds": duration})
        if queued["status"] == "computing":
            assert queued["snapshotRevision"] == state["snapshotRevision"] and queued["solarEnergyIntervalSeconds"] == 2
            assert queued["probedCell"][ENERGY_FIELD] == state["probedCell"][ENERGY_FIELD]
        advanced = client.await_step()
        assert advanced["status"] == "ready" and advanced["snapshotRevision"] == state["snapshotRevision"] + 1
        if solar_day:
            verify_unavailable_energy(client, advanced, client.call("game_get_planet_cell", {"cellIndex": 42}))
        else:
            assert advanced["solarEnergyIntervalSeconds"] == duration
        client.call("game_step", {"seconds": 1})
        state = client.await_step()
        assert state["solarEnergyIntervalSeconds"] == 1
        maximum_seed = "18446744073709551615"
        for arguments, seed in (({"seed": "47"}, "47"), ({}, "47"),
                                ({"seed": maximum_seed}, maximum_seed), ({}, maximum_seed), ({"seed": "42"}, "42")):
            reset = client.call("game_reset", arguments)
            assert reset["worldRunIdentifier"] == state["worldRunIdentifier"] + 1
            assert reset["snapshotRevision"] == state["snapshotRevision"] + 1
            verify_grid(client, reset, seed, count)
            # The reference sphere and its incoming sunlight are shared. Stocks belong to the seed.
            for field in ("planetRadiusMeters", "outerRadiusMeters", "totalSurfaceAreaSquareMeters", "sun"):
                assert reset[field] == initial[field], field
            stock_fields = ("materialProfile", "voxel", "silicateStrength", "shellThicknessMeters")
            for field, value in initial["probedCell"].items():
                if field not in stock_fields or seed == initial["seed"]:
                    assert reset["probedCell"][field] == value, field
            readings = read_seed_profiles(client, reset, reverse=seed in profiles)
            if seed in profiles:
                assert profiles[seed] == readings, seed
            else:
                profiles[seed] = readings
            state = reset
        # Two readings each round mass, joules and the quotient. Ignore differences on that scale.
        roundoff = 8 * math.ulp(max(REFERENCE_ENERGY.values()))
        for seed in ("42", "47"):
            deviations = [profile[DEVIATION_FIELD] for profile in profiles[seed].values()]
            assert max(deviations) - min(deviations) > roundoff, (seed, deviations, "J/kg")
        assert any(abs(profile[DEVIATION_FIELD] - profiles["47"][site][DEVIATION_FIELD]) > roundoff
                   for site, profile in profiles["42"].items()), "Seeds 42 and 47 have indistinguishable deviations"
