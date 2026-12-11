"""Observe both authoritative grids, coordinate lookups and reset semantics."""

import math

from mcp_client import discover, open_game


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
    assert cell["cellIndex"] == count - 1
    assert cell["areaSquareMeters"] > 0 and cell["polygonSideCount"] == len(cell["neighbors"])
    assert observe("game_get_planet_cell", latitudeDegrees=cell["latitudeDegrees"],
                   longitudeDegrees=cell["longitudeDegrees"]) == cell
    shared = cell["neighbors"][0]
    neighbor = observe("game_get_planet_cell", cellIndex=shared["cellIndex"])
    reverse = next(edge for edge in neighbor["neighbors"] if edge["cellIndex"] == cell["cellIndex"])
    for field in ("edgeIndex", "edgeLengthMeters", "centerDistanceMeters"):
        assert reverse[field] == shared[field]
    client.call("game_get_planet_cell", {"cellIndex": count}, expect_error=True)

    areas = observe("game_query_planet_cells", field="areaSquareMeters", limit=1)
    assert areas["matchingCellCount"] == count
    assert math.isclose(areas["matchingAreaSquareMeters"], state["totalSurfaceAreaSquareMeters"], rel_tol=1e-11)
    assert areas["cells"][0]["value"] == areas["statistics"]["maximum"]
    pentagons = observe("game_query_planet_cells", field="polygonSideCount", maximumValue=5, limit=0)
    assert pentagons["matchingCellCount"] == 12 and not pentagons["cells"]
    print(f"Seed {seed}, {count} cells, spacing {state['meanCellSpacingKilometers']:.2f} km")


def verify_planet_cells_and_snapshot_identity(binary):
    with open_game(binary, "--generation-inspector") as client:
        tools = discover(client)
        assert set(tools["game_reset"]["properties"]["cellCount"]["enum"]) == {2562, 10242}
        state = client.call("game_get_state")
        verify_grid(client, state, "42", 10242)
        for arguments in ({"seed": 73}, {"seed": "18446744073709551616"}, {"seed": "73", "cellCount": 1024}):
            client.call("game_reset", arguments, expect_error=True)
        assert client.call("game_get_state") == state
        maximum_seed = "18446744073709551615"
        for arguments, seed, count in (({"seed": "73", "cellCount": 2562}, "73", 2562),
                                       ({}, "73", 2562),
                                       ({"seed": maximum_seed}, maximum_seed, 2562),
                                       ({"cellCount": 10242}, maximum_seed, 10242)):
            reset = client.call("game_reset", arguments)
            assert reset["worldRunIdentifier"] != state["worldRunIdentifier"]
            verify_grid(client, reset, seed, count)
            state = reset
