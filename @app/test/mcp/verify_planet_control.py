"""Verify the native MCP contract against the game without depending on worker timing."""

from fractions import Fraction
import math
import os
from pathlib import Path
import time

from mcp_client import connected, discover, game_process


NATIVE_TOOLS = {
    "game_get_state", "game_screenshot", "game_start_planet", "game_advance", "game_run_to",
    "game_pause", "game_resume", "game_enter_day_time", "game_advance_day_time", "game_set_view", "game_query",
}
IDENTITY = ("runIdentity", "revision", "step", "stepCount", "timeMode", "elapsedSeconds", "ageYears")
MAXIMUM = str(2**64 - 1)
START = {"seed": "0", "surfaceRefinements": 0, "stepCount": "8", "targetStep": "0"}


def paused(client, run, step, mode="deepTime"):
    deadline = time.monotonic() + 60
    while time.monotonic() < deadline:
        state = client.call("game_get_state")
        assert state["runIdentity"] == run and state["phase"] != "failed", state
        if state["phase"] == "paused":
            assert state["worldAvailable"] and state["step"] == str(step) and state["timeMode"] == mode, state
            assert all(isinstance(state[field], str) for field in IDENTITY), state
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


def verify_precision(binary):
    environment = dict(os.environ, SDL_GPU_DRIVER="unavailable", SDL_VIDEO_DRIVER="unavailable")
    with game_process(binary, environment=environment) as (_, endpoint), connected(endpoint) as client:
        schemas = discover(client)
        assert set(schemas) == NATIVE_TOOLS and all(not schema["additionalProperties"] for schema in schemas.values())
        assert set(schemas["game_start_planet"]["required"]) == set(START)
        assert set(schemas["game_advance"]["required"]) == {"runIdentity", "revision", "steps"}
        original = client.call("game_get_state")
        invalid_restarts(client, original)
        slow = {**START, "seed": MAXIMUM, "stepCount": MAXIMUM, "targetStep": MAXIMUM, "surfaceRefinements": 2}
        initializing = client.call("game_start_planet", slow)
        assert all(initializing[key] == value for key, value in slow.items())
        assert not initializing["worldAvailable"] and "revision" not in initializing and "step" not in initializing
        client.call("game_query", {"positionMeters": [0, 0, 0]}, expect_error=True)
        client.call("game_pause")
        client.call("game_run_to", {"targetStep": 8}, expect_error=True)
        replacement = client.call("game_start_planet", {**START, "stepCount": MAXIMUM})
        run = replacement["runIdentity"]
        assert run != initializing["runIdentity"]
        state = paused(client, run, 0)
        assert state["seed"] == "0" and state["stepCount"] == MAXIMUM and state["pointCount"] == 200
        assert state["ageYears"] == state["elapsedSeconds"] == "0" and "presented" not in state
        client.call("game_screenshot", expect_error=True)
        verify_queries(client, state)
        jump = {**boundary(state), "steps": 1}
        for change in ({"steps": 0}, {"revision": MAXIMUM}, {"runIdentity": initializing["runIdentity"]}):
            client.call("game_advance", {**jump, **change}, expect_error=True)
        client.call("game_advance", {"steps": 1}, expect_error=True)
        client.call("game_enter_day_time", expect_error=True)
        pipeline(client, "game_advance", jump)
        later = paused(client, run, 1)
        client.call("game_advance", jump, expect_error=True)
        assert client.call("game_get_state") == later
        assert Fraction(later["ageYears"]) == Fraction(4_568_000_000, int(MAXIMUM))
        assert Fraction(later["elapsedSeconds"]) == Fraction(later["ageYears"]) * 31_557_600
        assert later["revision"] != state["revision"] and later["view"]["positionMeters"]
        for quantity in ("massKilograms", "internalEnergyJoules"):
            assert later[quantity] == state[quantity], (quantity, later[quantity], state[quantity])
        client.call("game_run_to", {"targetStep": MAXIMUM})
        client.call("game_advance", {**boundary(later), "steps": 1}, expect_error=True)
        client.call("game_run_to", {"targetStep": int(later["step"]) + 10_000_000}, expect_error=True)
        assert client.call("game_get_state")["targetStep"] == MAXIMUM
        client.call("game_pause")
    print("Exact identifiers, replacement during initialization, rejected edits, CPU queries and guarded jumps passed")


def verify_section(client):
    client.call("game_set_view", {"positionMeters": [3_000_000, 0, 0], "section": True, "sectionAngleRadians": 0.3})
    position = [0, 3_000_000, 0]
    client.call("game_set_view", {"positionMeters": position})
    image = client.call("game_screenshot")
    assert Path(image["path"]).read_bytes().startswith(b"\x89PNG")
    assert image["reading"]["positionMeters"] == position
    assert "marker" in image, f"Selected XYZ {position} outside its own section"
    assert image["view"]["sectionAngleRadians"] == 0.3
    screen = [0.55, 0.45]
    client.call("game_set_view", {"screen": screen})
    image = client.call("game_screenshot")
    assert Path(image["path"]).read_bytes().startswith(b"\x89PNG")
    # Allow for two basis transformations and normalization of the unit viewport.
    assert math.dist(image["marker"], screen) <= 8 * math.ulp(1.0), (image["marker"], screen)
    client.call("game_set_view", {"section": False})


def verify_captures(binary):
    with game_process(binary) as (_, endpoint), connected(endpoint) as client:
        discover(client)
        start = client.call("game_start_planet", {**START, "seed": MAXIMUM, "stepCount": 1})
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
        assert not new_image["reading"]["occupied"]
        restarted = client.call("game_start_planet", START)
        assert restarted["runIdentity"] != run and "presented" not in restarted
        assert "revision" not in restarted and "elapsedSeconds" not in restarted
    print("Captured sample survives new queries, selection, time and Day Time requests until another submission")
