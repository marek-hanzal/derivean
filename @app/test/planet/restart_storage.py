"""Correlate production storage replies and time their observation through MCP."""

import time

from restart_views import physical_sample

STORAGE_TOOLS = ("game_save_planet", "game_load_planet")
BOUNDARY_FIELDS = ("runIdentity", "revision", "step", "stepCount", "timeMode", "elapsedSeconds", "ageYears")
POLL_SECONDS = 0.02


def boundary(state):
    return {field: state[field] for field in BOUNDARY_FIELDS}


def operation(game, kind, slot, expected_phase="succeeded"):
    assert slot, "Storage tests require a private named slot"
    started = time.monotonic()
    accepted = game.call(f"game_{kind}_planet", slot=slot)
    acknowledged = time.monotonic()
    initial = accepted["storage"]
    number = initial["operationNumber"]
    assert number.isascii() and number.isdecimal() and str(int(number)) == number, initial
    round_trips = []
    while True:
        sent = time.monotonic()
        state = game.call("game_get_state")
        observed = time.monotonic()
        current = state["storage"]
        assert current["operationNumber"] == number and current["kind"] == initial["kind"] == kind, state
        if "presented" in state:
            assert state["presented"]["runIdentity"] == state["runIdentity"], state
        round_trips.append({"phase": current["phase"], "seconds": observed - sent})
        if current["phase"] != "pending":
            assert current["phase"] == expected_phase, state
            break
        assert state.get("runIdentity") == accepted.get("runIdentity"), (accepted, state)
        assert state["worldAvailable"] == accepted["worldAvailable"], (accepted, state)
        if observed - started >= 240:
            raise TimeoutError((kind, slot, state))
        time.sleep(POLL_SECONDS)
    timing = {
        "acceptSeconds": acknowledged - started,
        "completionSeconds": observed - started,
        "acceptedPhase": initial["phase"],
        "stateRoundTrips": round_trips,
    }
    if kind == "save" and expected_phase == "succeeded":
        byte_count = current["byteCount"]
        assert int(byte_count) > 0 and str(int(byte_count)) == byte_count, current
        timing["byteCount"] = int(byte_count)
    game.record(storageOperation=kind, slot=slot, storageTiming=timing)
    return initial, state, timing


def save(game, slot, state):
    initial, after, timing = operation(game, "save", slot)
    committed = boundary(state)
    assert initial["boundary"] == after["storage"]["boundary"] == boundary(after) == committed, after
    return timing


def load(game, slot, source, day_seconds=None):
    _, loaded, timing = operation(game, "load", slot)
    assert loaded["storage"]["boundary"] == loaded["origin"] == boundary(source), loaded
    assert loaded["runIdentity"] != loaded["origin"]["runIdentity"], loaded
    assert loaded["phase"] == "paused" and loaded["targetStep"] == loaded["step"], loaded
    assert "localTerrain" not in loaded and "positionMeters" not in loaded["view"] and not loaded["view"]["section"], loaded
    assert physical_sample(loaded, day_seconds) == physical_sample(source, day_seconds), (loaded, source)
    if "presented" in loaded:
        assert boundary(loaded["presented"]) == boundary(loaded), loaded
    # Wait independently of the I/O polling loop. A loaded clock cannot start by itself.
    time.sleep(2 * POLL_SECONDS)
    later = game.call("game_get_state")
    assert boundary(later) == boundary(loaded) and later["origin"] == loaded["origin"], later
    assert later["phase"] == "paused" and later["targetStep"] == loaded["step"], later
    return loaded, timing
