"""Verify the native MCP contract against the game without depending on worker timing."""

from fractions import Fraction
import math
import os
from pathlib import Path
import time

from mcp_client import connected, discover, game_process
from verify_local_terrain import verify_local_frame, verify_local_schemas, verify_local_terrain
from verify_section import verify_orientation, verify_section


NATIVE_TOOLS = {
    "game_get_state", "game_screenshot", "game_start_planet", "game_advance", "game_run_to",
    "game_save_planet", "game_load_planet", "game_pause", "game_resume", "game_enter_day_time",
    "game_advance_day_time", "game_set_view", "game_query", "game_set_local_view", "game_query_local",
}
IDENTITY = ("runIdentity", "revision", "step", "stepCount", "timeMode", "elapsedSeconds", "ageYears")
MAXIMUM = str(2**64 - 1)
START = {"seed": "0", "surfaceRefinements": 0, "stepCount": "8", "targetStep": "0"}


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
    if state["mixingAmplitude"] == 0:
        assert state["pointCount"] == state["initialPointCount"], state
    assert type(state["initializationVersion"]) is int and state["initializationVersion"] > 0, state
    age = Fraction(step * 4_568_000_000, count)
    assert state["timeMode"] == "deepTime" and state["ageYears"] == str(age), state
    assert state["elapsedSeconds"] == str(age * 31_557_600), state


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


def paused(client, run, step, mode="deepTime"):
    deadline = time.monotonic() + 60
    while time.monotonic() < deadline:
        state = client.call("game_get_state")
        assert state["runIdentity"] == run and state["phase"] != "failed", state
        if state["phase"] == "paused":
            assert state["worldAvailable"] and state["step"] == str(step) and state["timeMode"] == mode, state
            assert all(isinstance(state[field], str) for field in IDENTITY), state
            if mode == "deepTime":
                verify_deep_time(state)
            else:
                assert type(state["initializationVersion"]) is int and state["initializationVersion"] > 0, state
            return state
        time.sleep(0.01)
    raise AssertionError(f"Run {run} did not pause at {step}: {state}")


def boundary(state):
    return {key: state[key] for key in ("runIdentity", "revision")}


def pipeline(client, name, arguments):
    for identifier in ("first", "repeat"):
        client.send({"id": identifier, "method": "tools/call", "params": {"name": name, "arguments": arguments}})
    first, repeat = client.receive(), client.receive()
    assert first["id"] == "first" and "structuredContent" in first["result"], first
    assert repeat["id"] == "repeat" and repeat["result"]["isError"], repeat
    assert "structuredContent" not in repeat["result"], repeat


def invalid_restarts(client, expected):
    for seed in (-1, 2**53, 1.5, True, None, [], {}, "", "01", "+1", " 2", "1\x00", str(2**64)):
        client.call("game_start_planet", {**START, "seed": seed}, expect_error=True)
    for change in ({"stepCount": 0}, {"targetStep": 9}, {"surfaceRefinements": -1},
                   {"surfaceRefinements": "0"}, {"surfaceRefinements": 3}, {"unknown": 1}):
        client.call("game_start_planet", {**START, **change}, expect_error=True)
    for amplitude in (-0.01, 1.01, True, None, [], {}, "0"):
        client.call("game_start_planet", {**START, "mixingAmplitude": amplitude}, expect_error=True)
    client.call("game_start_planet", {"seed": 1}, expect_error=True)
    client.send({"method": "tools/call", "params": {"name": "game_start_planet", "arguments": START}})
    assert client.call("game_get_state") == expected


def verify_queries(client, state):
    client.call("game_query", expect_error=True)
    for arguments in ({"screen": [-1, 0]}, {"screen": [1.01, 0]}, {"positionMeters": [1, 2]},
                      {"screen": [True, 1]}, {"positionMeters": [0, 0, 0], "screen": [0, 0]}):
        client.call("game_query", arguments, expect_error=True)
    empty = client.call("game_query", {"positionMeters": [0, 0, 20_000_000]})["reading"]
    assert not empty["occupied"] and empty["depthMeters"] is None and empty["gravityMetersPerSecondSquared"] > 0
    assert not {"point", "components", "temperatureKelvin", "densityKilogramsPerCubicMeter"}.intersection(empty)
    site = {"screen": [0.5, 0.5]}
    result = client.call("game_query", site)
    assert all(result[field] == state[field] for field in IDENTITY)
    assert result["initializationVersion"] == state["initializationVersion"]
    reading = result["reading"]
    assert reading["occupied"] and reading["depthMeters"] == 0 and reading["heightZero"] == "equalVolumeSphere"
    assert [crossing["entering"] for crossing in reading["crossings"]] == [True, False]
    assert reading["crossings"][0]["positionMeters"] == reading["positionMeters"]
    assert reading["crossings"][0]["signedHeightMeters"] == reading["signedHeightMeters"]
    assert len(reading["cornersMeters"]) == 4 and len(reading["components"]) == 2
    # Two rounded ratios and their addition, or one split and recombination, at binary64 precision.
    fractions = sum(row["massFraction"] for row in reading["components"])
    assert abs(fractions - 1) <= 3 * math.ulp(1.0), fractions
    for component in reading["components"]:
        mass = component["massKilograms"]
        phases = component["solidMassKilograms"] + component["liquidMassKilograms"]
        assert abs(phases - mass) <= 2 * math.ulp(mass), (phases, mass, "kg")
    assert client.call("game_get_state") == state
    selected = client.call("game_set_view", {**site, "inspectorVisible": True, "daylight": True})
    assert selected["inspectorVisible"] and selected["view"]["daylight"]
    assert client.call("game_query")["reading"] == reading
    for change in ({}, {"layer": "invalid"}, {"screen": [0, 0]}, {"zoom": 0}, {"depthMeters": -1},
                   {"sectionAngleRadians": 1, "section": False}, {"daylight": 0}):
        client.call("game_set_view", change, expect_error=True)
    client.call("game_set_view", {"zoom": 2, "inspectorVisible": False, "depthMeters": 1e15}, expect_error=True)
    assert client.call("game_get_state") == selected
    invalid_restarts(client, selected)
    assert client.call("game_query")["reading"] == reading


def interrupt_run(client):
    request = {"seed": MAXIMUM, "stepCount": MAXIMUM, "targetStep": MAXIMUM, "surfaceRefinements": 2}
    started = start_planet(client, request)
    # A query can cross the first publication even if the acknowledgement had no sample.
    position = [0, 0, 0]
    result = client.request("tools/call", {"name": "game_query", "arguments": {"positionMeters": position}})["result"]
    if result.get("isError"):
        assert not started["worldAvailable"] and "structuredContent" not in result, result
        assert "no planet" in result["content"][0]["text"], result
    else:
        query = result["structuredContent"]
        assert query["runIdentity"] == started["runIdentity"] and query["reading"]["positionMeters"] == position, query
        verify_deep_time(query)
    # A forward retarget must fail while busy. Zero stays invalid even after the pause completes.
    client.call("game_run_to", {"targetStep": str(int(MAXIMUM) - 1)}, expect_error=True)
    stopping = client.call("game_pause")
    assert stopping["runIdentity"] == started["runIdentity"] and stopping["targetStep"] == MAXIMUM, stopping
    assert stopping["phase"] in ("pauseRequested", "paused"), stopping
    verify_deep_time(stopping)
    client.call("game_run_to", {"targetStep": 0}, expect_error=True)
    return started["runIdentity"]


def verify_precision(binary):
    environment = dict(os.environ, SDL_GPU_DRIVER="unavailable", SDL_VIDEO_DRIVER="unavailable")
    with game_process(binary, environment=environment) as (_, endpoint), connected(endpoint) as client:
        schemas = discover(client)
        assert set(schemas) == NATIVE_TOOLS and all(not schema["additionalProperties"] for schema in schemas.values())
        verify_local_schemas(schemas)
        start_schema = schemas["game_start_planet"]
        assert set(start_schema["required"]) == set(START)
        amplitude = start_schema["properties"]["mixingAmplitude"]
        assert (amplitude["type"], amplitude["minimum"], amplitude["maximum"], amplitude["default"]) == (
            "number", 0, 1, 0.01)
        assert set(schemas["game_advance"]["required"]) == {"runIdentity", "revision", "steps"}
        original = client.call("game_get_state")
        invalid_restarts(client, original)
        assert original["worldAvailable"] is False, original
        client.call("game_query", {"positionMeters": [0, 0, 0]}, expect_error=True)
        client.call("game_query_local", expect_error=True)
        client.call("game_set_local_view", {"enabled": True}, expect_error=True)
        previous_run = interrupt_run(client)
        replacement = start_planet(client, {**START, "stepCount": MAXIMUM, "mixingAmplitude": 0})
        run = replacement["runIdentity"]
        assert run != previous_run
        state = paused(client, run, 0)
        assert state["seed"] == "0" and state["stepCount"] == MAXIMUM
        assert state["pointCount"] == state["initialPointCount"] == 200 and state["mixingAmplitude"] == 0
        assert state["ageYears"] == state["elapsedSeconds"] == "0" and "presented" not in state
        client.call("game_screenshot", expect_error=True)
        verify_queries(client, state)
        verify_local_terrain(client)
        jump = {**boundary(state), "steps": 1}
        for change in ({"steps": 0}, {"revision": MAXIMUM}, {"runIdentity": previous_run}):
            client.call("game_advance", {**jump, **change}, expect_error=True)
        client.call("game_advance", {"steps": 1}, expect_error=True)
        client.call("game_enter_day_time", expect_error=True)
        pipeline(client, "game_advance", jump)
        later = paused(client, run, 1)
        client.call("game_advance", jump, expect_error=True)
        assert client.call("game_get_state") == later
        assert later["stepCount"] == MAXIMUM and later["revision"] != state["revision"]
        assert later["view"]["positionMeters"]
        for quantity in ("massKilograms", "internalEnergyJoules"):
            assert later[quantity] == state[quantity], (quantity, later[quantity], state[quantity])
        client.call("game_run_to", {"targetStep": MAXIMUM})
        client.call("game_advance", {**boundary(later), "steps": 1}, expect_error=True)
        client.call("game_run_to", {"targetStep": int(later["step"]) + 10_000_000}, expect_error=True)
        assert client.call("game_get_state")["targetStep"] == MAXIMUM
        client.call("game_pause")
    print("Exact identifiers, run replacement, rejected edits, CPU queries and guarded jumps passed")


def verify_captures(binary):
    with game_process(binary) as (_, endpoint), connected(endpoint) as client:
        discover(client)
        start = start_planet(client, {**START, "seed": MAXIMUM, "stepCount": 1})
        run = start["runIdentity"]
        state = paused(client, run, 0)
        assert state["seed"] == MAXIMUM
        verify_section(client)
        client.call("game_set_view", {"screen": [0.5, 0.5], "section": True, "layer": "pressure"})
        image = client.call("game_screenshot")
        pixels = Path(image["path"]).read_bytes()
        assert pixels.startswith(b"\x89PNG") and image["viewport"]["width"] > 0
        assert image["scale"]["unit"] == "Pa" and image["view"]["section"]
        assert all(image[key] == state[key] for key in IDENTITY)
        assert image["initializationVersion"] == state["initializationVersion"]
        assert image["reading"] == client.call("game_query")["reading"]
        client.call("game_set_view", {"positionMeters": [0, 0, 20_000_000], "section": False})
        client.call("game_advance", {**boundary(state), "steps": MAXIMUM})
        end = paused(client, run, 1)
        assert end["ageYears"] == "4568000000" and end["view"] != image["view"]
        assert not client.call("game_query")["reading"]["occupied"]
        presented = client.call("game_get_state")["presented"]
        assert all(image[key] == value for key, value in presented.items())
        assert presented["reading"] == image["reading"] and presented["step"] == "0"
        assert Path(image["path"]).read_bytes() == pixels
        client.call("game_enter_day_time")
        day = paused(client, run, 1, "dayTime")
        assert day["elapsedSeconds"] == end["elapsedSeconds"]
        interval = {**boundary(day), "numerator": "1", "denominator": 128}
        for change in ({"numerator": 0}, {"denominator": 0}, {"runIdentity": MAXIMUM}):
            client.call("game_advance_day_time", {**interval, **change}, expect_error=True)
        pipeline(client, "game_advance_day_time", interval)
        advanced = paused(client, run, 1, "dayTime")
        client.call("game_advance_day_time", interval, expect_error=True)
        assert Fraction(advanced["elapsedSeconds"]) - Fraction(day["elapsedSeconds"]) == Fraction(1, 128)
        assert advanced["presented"] == presented
        new_image = client.call("game_screenshot")
        assert Path(new_image["path"]).read_bytes().startswith(b"\x89PNG")
        assert all(new_image[key] == advanced[key] for key in IDENTITY)
        assert new_image["initializationVersion"] == advanced["initializationVersion"] == image["initializationVersion"]
        assert not new_image["reading"]["occupied"]
        restarted = start_planet(client, {**START, "seed": 42, "surfaceRefinements": 1, "targetStep": 5})
        assert restarted["runIdentity"] != run
        paused(client, restarted["runIdentity"], 5)
        verify_orientation(client)
        verify_local_frame(client)
    print("Captured sample survives new queries, selection, time and Day Time requests until another submission")
