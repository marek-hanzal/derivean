"""Check manual admission, cancellation, publication and live pause on private game instances."""

import sys
import time

from mcp_client import discover, open_game
from verify_planet_material_mcp import COOLING_DEPTH_METERS
from verify_thermal_evolution import verify_cell_profiles, verify_surface_cooling

GEOMETRY = ("planetRadiusMeters", "outerRadiusMeters", "panelWidth", "cellCount", "totalSurfaceAreaSquareMeters")
SITE = {"cellIndex": 2681, "depthMeters": COOLING_DEPTH_METERS}
VIEW = {"projection": "flat", "layer": "temperature", "probeCellIndex": SITE["cellIndex"],
        "depthMeters": SITE["depthMeters"]}


def observe_surface(client, state):
    probe = state["probedCell"]
    cell = client.call("game_get_planet_cell", SITE)
    assert cell["snapshotRevision"] == state["snapshotRevision"] and cell["observedClock"] == state["elapsedClock"]
    assert cell["worldRunIdentifier"] == state["worldRunIdentifier"] and cell["seed"] == state["seed"]
    assert probe["gridCellIndex"] == cell["cellIndex"] == SITE["cellIndex"]
    assert probe["voxel"] == cell["volume"]["voxel"]
    verify_cell_profiles(cell, SITE["depthMeters"], probe)
    return cell


def verify_pending(queued, previous):
    assert queued["status"] == "computing" and not queued["running"]
    assert queued["acceptedTicks"] == previous["completedTicks"] + 1
    assert 0 <= queued["pendingStepProgressFraction"] <= 1
    for field in ("worldRunIdentifier", "snapshotRevision", "completedTicks", "elapsedClock",
                  "generationProgressFraction", "solarEnergyIntervalSeconds", "thermalBudget",
                  "probedCell", "sun", "moon", *GEOMETRY):
        assert queued[field] == previous[field], field


def verify_cancellation(client):
    initial = client.call("game_get_state")
    # Integrating a complete solar day keeps work in flight across socket polls.
    queued = client.call("game_step", {"seconds": initial["sun"]["meanSolarDaySeconds"]})
    verify_pending(queued, initial)
    client.call("game_step", {"seconds": 1}, expect_error=True)
    pending = client.call("game_get_state")
    verify_pending(pending, initial)
    assert pending["targetClock"] == queued["targetClock"]
    assert pending["pendingStepProgressFraction"] >= queued["pendingStepProgressFraction"]
    reset = client.call("game_reset", {"seed": "47"})
    assert reset["status"] == "ready" and not reset["running"] and reset["pendingStepProgressFraction"] is None
    assert reset["seed"] == "47" and reset["worldRunIdentifier"] == initial["worldRunIdentifier"] + 1
    assert reset["snapshotRevision"] == initial["snapshotRevision"] + 1
    assert reset["elapsedClock"] == reset["targetClock"] == {"epochSeconds": 0, "localSeconds": 0}
    assert reset["acceptedTicks"] == reset["completedTicks"] == 0
    # The same worker must finish the replacement request without publishing the cancelled result.
    current = client.step(0.25)
    assert current["worldRunIdentifier"] == reset["worldRunIdentifier"] and current["seed"] == "47"
    assert current["snapshotRevision"] == reset["snapshotRevision"] + 1 and current["completedTicks"] == 1
    assert current["elapsedClock"] == {"epochSeconds": 0, "localSeconds": 0.25}
    print("Concurrent step rejected, pending day cancelled and replacement run advanced")


def verify_pause(binary):
    with open_game(binary) as client:
        discover(client)
        initial = client.call("game_get_state")
        assert not initial["running"] and initial["sessionStage"] == "live_play"
        running = client.call("game_set_running", {"running": True})
        deadline = time.monotonic() + 10
        while running["completedTicks"] == 0:
            assert running["running"] and time.monotonic() < deadline, running
            time.sleep(0.02)
            running = client.call("game_get_state")
        paused = client.call("game_set_running", {"running": False})
        assert not paused["running"]
        stopped = client.await_step(timeout_seconds=10)
        deadline = time.monotonic() + 10
        while not stopped["player"]["stopped"]:
            assert time.monotonic() < deadline, stopped
            time.sleep(0.01)
            stopped = client.call("game_get_state")
        assert stopped["status"] == "ready" and not stopped["player"]["failed"]
        assert stopped["completedTicks"] == stopped["acceptedTicks"] == paused["acceptedTicks"]
        assert stopped["elapsedClock"] == paused["targetClock"] == stopped["targetClock"]
        assert stopped["player"]["elapsedClock"] == stopped["player"]["targetClock"] == stopped["elapsedClock"]
        assert client.call("game_get_state") == stopped
        print("Pause drains only admitted automatic time on both clocks")


def verify_atomic_ticks(binary):
    with open_game(binary, "--generation-inspector") as client:
        discover(client)
        # Globe observations move with the camera. Use the same surface observer across reset.
        client.call("game_set_view", VIEW)
        previous = client.call("game_set_running", {"running": False})
        previous_cell = observe_surface(client, previous)
        assert previous["acceptedTicks"] == previous["completedTicks"] == 0
        for invalid in (0, -1, 1e-11, True, "4"):
            client.call("game_step", {"seconds": invalid}, expect_error=True)
        assert client.call("game_get_state") == previous
        duration = 2
        for number in (1, 2):
            queued = client.call("game_step", {"seconds": duration})
            verify_pending(queued, previous)
            assert queued["targetClock"] == {"epochSeconds": 0, "localSeconds": number * duration}
            current = client.await_step()
            assert current["status"] == "ready" and not current["running"]
            assert current["snapshotRevision"] == previous["snapshotRevision"] + 1
            assert current["acceptedTicks"] == current["completedTicks"] == number
            assert current["elapsedClock"] == current["targetClock"] == queued["targetClock"]
            assert current["player"]["targetClock"] == current["player"]["elapsedClock"] == previous["player"]["elapsedClock"]
            assert current["sun"]["directionUnit"] != previous["sun"]["directionUnit"]
            for field in GEOMETRY:
                assert current[field] == previous[field]
            current_cell = observe_surface(client, current)
            verify_surface_cooling(previous_cell, current_cell)
            previous_cell = current_cell
            assert client.call("game_get_state") == current
            previous = current

        reset = client.call("game_reset")
        assert reset["acceptedTicks"] == reset["completedTicks"] == 0
        assert reset["worldRunIdentifier"] == previous["worldRunIdentifier"] + 1
        client.call("game_set_view", VIEW)
        direct = client.step(2 * duration)
        assert direct["completedTicks"] == 1
        for field in ("elapsedClock", "sun", "moon", "eclipse", "thermalBudget", *GEOMETRY):
            assert direct[field] == previous[field], field
        # The integrated energy belongs to the last request, unlike instantaneous irradiance.
        assert direct["solarEnergyIntervalSeconds"] == 2 * duration and previous["solarEnergyIntervalSeconds"] == duration
        irradiance = "incidentSolarIrradianceWattsPerSquareMeter"
        assert direct["probedCell"][irradiance] == previous["probedCell"][irradiance]
        assert observe_surface(client, direct)["volume"] == previous_cell["volume"]
        client.call("game_set_view", {"projection": "globe"})
        globe = client.call("game_get_state")
        assert globe["snapshotRevision"] == direct["snapshotRevision"]
        assert globe["moon"]["earthCenteredPositionMeters"] == previous["moon"]["earthCenteredPositionMeters"]
        assert globe["moon"]["phase"] == previous["moon"]["phase"]
        assert globe["moon"]["distanceMeters"] != direct["moon"]["distanceMeters"]
        print("Paused snapshots and astronomy agree for one 4 s tick and two 2 s ticks")
        verify_cancellation(client)
    verify_pause(binary)


if __name__ == "__main__":
    verify_atomic_ticks(sys.argv[1])
