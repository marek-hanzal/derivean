"""Shared committed boundaries and worker transitions for the planet socket checks."""

from fractions import Fraction
import time


IDENTITY = ("runIdentity", "revision", "step", "stepCount", "timeMode", "elapsedSeconds", "ageYears")
MAXIMUM = str(2**64 - 1)


def deep_time(step, count):
    age = Fraction(step * 4_568_000_000, count)
    return age, age * 31_557_600


def verify_deep_time(state):
    assert isinstance(state["worldAvailable"], bool), state
    if not state["worldAvailable"]:
        unavailable = {"step", "revision", "timeMode", "ageYears", "elapsedSeconds", "initializationVersion",
                       "initialPointCount", "pointCount", "reading", "presented", "massKilograms",
                       "internalEnergyJoules", "view"}
        assert unavailable.isdisjoint(state) and state["phase"] in ("initializing", "pauseRequested"), state
        return
    step, count = int(state["step"]), int(state["stepCount"])
    assert 0 <= step <= int(state["targetStep"]) <= count, state
    assert state["step"] == str(step) and state["revision"] == str(step + 1), state
    assert state["initialPointCount"] == 200 * 4 ** state["surfaceRefinements"], state
    assert state["pointCount"] >= state["initialPointCount"], state
    if step == 0:
        assert state["pointCount"] == state["initialPointCount"], state
    assert type(state["initializationVersion"]) is int and state["initializationVersion"] > 0, state
    age, seconds = deep_time(step, count)
    assert state["timeMode"] == "deepTime" and state["ageYears"] == str(age), state
    assert state["elapsedSeconds"] == str(seconds), state


def start_planet(client, request):
    accepted = client.call("game_start_planet", request)
    assert accepted["surfaceRefinements"] == request["surfaceRefinements"], accepted
    assert all(accepted[key] == str(request[key]) for key in ("seed", "stepCount", "targetStep")), accepted
    assert accepted["mixingAmplitude"] == request.get("mixingAmplitude", 0.01), accepted
    assert "presented" not in accepted, accepted
    verify_deep_time(accepted)
    if accepted["worldAvailable"]:
        expected = "paused" if accepted["step"] == accepted["targetStep"] else "running"
        assert accepted["phase"] == expected and "positionMeters" not in accepted["view"], accepted
    else:
        assert accepted["phase"] == "initializing", accepted
    return accepted


def settled(client, run):
    stage_timeout = 60
    deadline = time.monotonic() + stage_timeout
    published = None
    while time.monotonic() < deadline:
        state = client.call("game_get_state")
        assert state["runIdentity"] == run, state
        assert not published or state["worldAvailable"], state
        # A nonzero target can queue motion behind initialization. Bound each wait separately.
        if published is False and state["worldAvailable"]:
            deadline = time.monotonic() + stage_timeout
        published = state["worldAvailable"]
        if state["phase"] in ("paused", "failed"):
            assert state["worldAvailable"], state
            assert all(isinstance(state[field], str) for field in IDENTITY), state
            verify_deep_time(state)
            return state
        time.sleep(0.01)
    raise AssertionError(f"Run {run} did not settle: {state}")


def paused(client, run, step=None):
    state = settled(client, run)
    assert state["phase"] == "paused" and (step is None or state["step"] == str(step)), state
    return state


def boundary(state):
    return {key: state[key] for key in ("runIdentity", "revision")}


def pipeline(client, name, arguments):
    for identifier in ("first", "repeat"):
        client.send({"id": identifier, "method": "tools/call", "params": {"name": name, "arguments": arguments}})
    first, repeat = client.receive(), client.receive()
    assert first["id"] == "first" and "structuredContent" in first["result"], first
    assert repeat["id"] == "repeat" and repeat["result"]["isError"], repeat
    assert "structuredContent" not in repeat["result"], repeat


def verify_day_time_refusals(client, state):
    client.call("game_enter_day_time", expect_error=True)
    interval = {**boundary(state), "numerator": "1", "denominator": 128}
    # All requests fail in Deep Time. Ensure invalid inputs and stale boundaries fail at their own guards.
    for change, reason in (({"numerator": 0}, "must be positive"), ({"denominator": 0}, "must be positive"),
                           ({"runIdentity": MAXIMUM}, "planet boundary"), ({"revision": MAXIMUM}, "planet boundary"),
                           ({}, "Day Time sample")):
        request = {"name": "game_advance_day_time", "arguments": {**interval, **change}}
        result = client.request("tools/call", request)["result"]
        assert result["isError"] and "structuredContent" not in result, result
        assert reason in result["content"][0]["text"], (change, result)
    assert client.call("game_get_state") == state
