"""Cross the generation horizon and inspect the first live second with the split clock."""

from mcp_client import discover, open_game
from verify_planet_material_mcp import verify_volume_profiles
from verify_thermal_evolution import verify_surface_cooling


def verify_planet_generation_boundary(binary, *, evolve=True):
    with open_game(binary, "--generation-inspector") as client:
        discover(client)
        origin = client.call("game_get_state")
        assert origin["generationInspector"] and not origin["running"]
        assert origin["elapsedSeconds"] == 0 and origin["calendar"] is None
        generation_end = origin["generationEndSeconds"]
        assert generation_end == 4_568_000_000 * 31_557_600

        location = {"cellIndex": 2681, "depthMeters": 750}

        def read_volume(state):
            cell = client.call("game_get_planet_cell", location)
            assert cell["seed"] == state["seed"] and cell["worldRunIdentifier"] == state["worldRunIdentifier"]
            assert cell["observedClock"] == state["elapsedClock"]
            assert cell["snapshotRevision"] == state["snapshotRevision"]
            verify_volume_profiles(cell["volume"], location["depthMeters"])
            return cell["volume"]

        volumes = {origin["seed"]: read_volume(origin)}

        def step(seconds):
            state = client.step(seconds)
            assert state["planetRadiusMeters"] == origin["planetRadiusMeters"]
            verify_surface_cooling(volumes[state["seed"]], read_volume(state))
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
        direct_volume = read_volume(direct)
        assert direct["solarEnergyIntervalSeconds"] is None
        assert direct["sun"]["directionUnit"] != origin["sun"]["directionUnit"]
        assert direct["moon"]["earthCenteredPositionMeters"] != origin["moon"]["earthCenteredPositionMeters"]
        client.call("game_reset")
        # A scalar binary64 cannot distinguish adjacent seconds at this epoch.
        step(generation_end - 32)
        before = step(31)
        assert before["phase"] == "generation" and before["generationProgressFraction"] < 1
        assert before["elapsedClock"] == {"epochSeconds": generation_end - 32, "localSeconds": 31}
        boundary = step(10)
        assert read_volume(boundary) == direct_volume
        assert boundary["solarEnergyIntervalSeconds"] == 1  # Only the remaining second was committed.
        assert boundary["phase"] == "live" and boundary["generationProgressFraction"] == 1
        assert boundary["elapsedClock"] == {"epochSeconds": generation_end, "localSeconds": 0}
        assert boundary["calendar"] == {"year": 0, "month": 12, "day": 21, "secondOfDay": 0}

        for field in ("seed", "elapsedClock", "calendar", "sun", "generationProgressFraction"):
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
        volumes["47"] = read_volume(reset)
        halfway = step(generation_end // 2)
        assert halfway["seed"] == "47" and halfway["generationProgressFraction"] == 0.5
        end = step(generation_end // 2)
        assert end["seed"] == "47" and end["elapsedClock"] == direct["elapsedClock"]
        assert end["calendar"] == direct["calendar"] and end["sun"] == direct["sun"]
        print("Direct, clipped and two-part generation, live limit and subsecond solar motion passed")
