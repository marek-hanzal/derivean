"""Cross the generation horizon and inspect the first live second with the split clock."""

from mcp_client import discover, open_game
from verify_planet_material_mcp import COOLING_DEPTH_METERS
from verify_shell_mcp import verify_shell_cooling
from verify_surface_mcp import verify_player_ground, verify_surface_extremes
from verify_surface_visit_mcp import verify_surface_visits, verify_visit_schema
from verify_thermal_evolution import (verify_cell_profiles, verify_inventory_evolution, verify_stock_change,
                                      verify_surface_cooling, verify_thermal_budget)


def verify_planet_generation_boundary(binary, *, evolve=True):
    with open_game(binary, "--generation-inspector") as client:
        tools = discover(client)
        origin = client.call("game_get_state")
        verify_visit_schema(client, tools, origin)
        assert origin["generationInspector"] and not origin["running"]
        assert origin["elapsedSeconds"] == 0 and origin["calendar"] is None
        generation_end = origin["generationEndSeconds"]
        assert generation_end == 4_568_000_000 * 31_557_600

        def read_cell(state, depth):
            cell = client.call("game_get_planet_cell", {"cellIndex": 2681, "depthMeters": depth})
            assert cell["seed"] == state["seed"] and cell["worldRunIdentifier"] == state["worldRunIdentifier"]
            assert cell["observedClock"] == state["elapsedClock"]
            assert cell["snapshotRevision"] == state["snapshotRevision"]
            verify_cell_profiles(cell, depth)
            return cell

        def read_sites(state):
            return read_cell(state, COOLING_DEPTH_METERS), read_cell(state, 750)

        previous = initial = read_sites(origin)

        def step(seconds):
            nonlocal previous
            state = client.step(seconds)
            verify_thermal_budget(state["thermalBudget"])
            assert state["planetRadiusMeters"] == origin["planetRadiusMeters"]
            current = read_sites(state)
            verify_surface_cooling(initial[0], current[0])
            verify_inventory_evolution(previous[1], current[1])
            verify_stock_change(previous[0], current[0])
            previous = current
            verify_player_ground(client, state)
            return state

        # Exercise the split-clock API even on short runs. The native planet-ticks suite
        # separately initializes a fixture at the generation boundary to test clipping.
        if not evolve:
            quarter = step(0.25)
            assert quarter["phase"] == "generation" and quarter["calendar"] is None
            assert quarter["elapsedClock"] == {"epochSeconds": 0, "localSeconds": 0.25}
            assert quarter["sun"]["directionUnit"] != origin["sun"]["directionUnit"]
            second = step(0.75)
            assert second["elapsedClock"] == {"epochSeconds": 0, "localSeconds": 1}
            print("Generation clock and subsecond solar motion passed. Full handoff requires --generation.")
            return

        direct = step(generation_end)
        direct_sites = read_sites(direct)
        verify_surface_extremes(client, direct)
        assert direct["solarEnergyIntervalSeconds"] is None
        assert direct["sun"]["directionUnit"] != origin["sun"]["directionUnit"]
        assert direct["moon"]["earthCenteredPositionMeters"] != origin["moon"]["earthCenteredPositionMeters"]
        previous = read_sites(client.call("game_reset"))
        cold = verify_shell_cooling(client, step)
        # A scalar binary64 cannot distinguish adjacent seconds at this epoch.
        step(generation_end - 32 - cold["elapsedSeconds"])
        before = step(31)
        assert before["phase"] == "generation" and before["generationProgressFraction"] < 1
        assert before["elapsedClock"] == {"epochSeconds": generation_end - 32, "localSeconds": 31}
        boundary = step(10)
        for clipped, full in zip(read_sites(boundary), direct_sites, strict=True):
            assert clipped["volume"] == full["volume"]
        assert boundary["solarEnergyIntervalSeconds"] == 1  # Only the remaining second was committed.
        assert boundary["phase"] == "live" and boundary["generationProgressFraction"] == 1
        assert boundary["elapsedClock"] == {"epochSeconds": generation_end, "localSeconds": 0}
        assert boundary["calendar"] == {"year": 0, "month": 12, "day": 21, "secondOfDay": 0}

        for field in ("seed", "elapsedClock", "calendar", "sun", "thermalBudget", "generationProgressFraction"):
            assert boundary[field] == direct[field], field
        assert boundary["moon"]["earthCenteredPositionMeters"] == direct["moon"]["earthCenteredPositionMeters"]
        client.call("game_step", {"seconds": 31_557_601}, expect_error=True)
        assert client.call("game_get_state") == boundary

        quarter = step(0.25)
        assert quarter["solarEnergyIntervalSeconds"] == 0.25
        assert quarter["elapsedClock"] == {"epochSeconds": generation_end, "localSeconds": 0.25}
        assert quarter["sun"]["directionUnit"] != boundary["sun"]["directionUnit"]
        assert quarter["calendar"] == boundary["calendar"]
        second = step(0.75)
        assert second["elapsedClock"] == {"epochSeconds": generation_end, "localSeconds": 1}
        assert second["calendar"]["secondOfDay"] == 1
        reset = client.call("game_reset", {"seed": "47"})
        previous = initial = read_sites(reset)
        halfway = step(generation_end // 2)
        assert halfway["seed"] == "47" and halfway["generationProgressFraction"] == 0.5
        end = step(generation_end // 2)
        assert end["seed"] == "47" and end["elapsedClock"] == direct["elapsedClock"]
        verify_surface_extremes(client, end)
        assert end["calendar"] == direct["calendar"] and end["sun"] == direct["sun"]
        verify_surface_visits(client)
        print("Direct, clipped and two-part generation, live limit and subsecond solar motion passed")
