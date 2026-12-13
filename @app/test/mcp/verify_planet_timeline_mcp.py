"""Cross the generation horizon and inspect the first live second with the split clock."""

from mcp_client import discover, open_game


def verify_planet_generation_boundary(binary, *, evolve=True):
    with open_game(binary, "--generation-inspector") as client:
        discover(client)
        origin = client.call("game_get_state")
        assert origin["generationInspector"] and not origin["running"]
        assert origin["elapsedSeconds"] == 0 and origin["calendar"] is None
        generation_end = origin["generationEndSeconds"]
        assert generation_end == 4_568_000_000 * 31_557_600

        def step(seconds):
            client.call("game_step", {"seconds": seconds})
            state = client.await_step()
            assert state["status"] == "ready" and state["elapsedClock"] == state["targetClock"]
            assert state["planetRadiusMeters"] == origin["planetRadiusMeters"]
            cell = client.call("game_get_planet_cell", {"cellIndex": 42})
            assert cell["observedClock"] == state["elapsedClock"]
            assert cell["snapshotRevision"] == state["snapshotRevision"]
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

        # A scalar binary64 cannot distinguish adjacent seconds at this epoch.
        step(generation_end - 32)
        before = step(31)
        assert before["phase"] == "generation" and before["generationProgressFraction"] < 1
        assert before["elapsedClock"] == {"epochSeconds": generation_end - 32, "localSeconds": 31}
        boundary = step(10)
        assert boundary["solarEnergyIntervalSeconds"] == 1  # Only the remaining second was committed.
        assert boundary["phase"] == "live" and boundary["generationProgressFraction"] == 1
        assert boundary["elapsedClock"] == {"epochSeconds": generation_end, "localSeconds": 0}
        assert boundary["calendar"] == {"year": 0, "month": 12, "day": 21, "secondOfDay": 0}

        quarter = step(0.25)
        assert quarter["solarEnergyIntervalSeconds"] == 0.25
        assert quarter["elapsedClock"] == {"epochSeconds": generation_end, "localSeconds": 0.25}
        assert quarter["sun"]["directionUnit"] != boundary["sun"]["directionUnit"]
        assert quarter["calendar"] == boundary["calendar"]
        second = step(0.75)
        assert second["elapsedClock"] == {"epochSeconds": generation_end, "localSeconds": 1}
        assert second["calendar"]["secondOfDay"] == 1
        print("Generation boundary, calendar, cell clocks and subsecond solar motion passed")
