"""Verify the native MCP contract against the game without depending on worker timing."""

import math
import os
import re

from mcp_client import connected, discover, game_process
from verify_local_terrain import verify_local_schemas, verify_local_terrain
from verify_motion import verify_initial_motion, verify_interval, verify_owner_work
from verify_neighborhoods import vacuum_position, verify_neighborhood_schemas, verify_neighborhoods
from verify_planet_boundary import (IDENTITY, MAXIMUM, boundary, deep_time, paused, pipeline, settled, start_planet,
                                    verify_day_time_refusals, verify_deep_time)
from verify_sphere import verify_sphere_queries, verify_sphere_schema


NATIVE_TOOLS = {
    "game_get_state", "game_get_planet_diagnostics", "game_screenshot", "game_start_planet",
    "game_advance", "game_run_to",
    "game_save_planet", "game_load_planet", "game_pause", "game_resume", "game_enter_day_time",
    "game_advance_day_time", "game_set_view", "game_query", "game_set_local_view", "game_query_local",
}
# Use a 10 s interval for the socket checks. Send this count as a string beyond the safe integer range.
START = {"seed": "0", "surfaceRefinements": 0, "stepCount": "14415511680000000", "targetStep": "0"}


def invalid_restarts(client, expected):
    for seed in (-1, 2**53, 1.5, True, None, [], {}, "", "01", "+1", " 2", "1\x00", str(2**64)):
        client.call("game_start_planet", {**START, "seed": seed}, expect_error=True)
    for change in ({"stepCount": 0}, {"stepCount": 8, "targetStep": 9}, {"surfaceRefinements": -1},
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
    site = {"screen": [0.5, 0.5]}
    result = client.call("game_query", site)
    assert all(result[field] == state[field] for field in IDENTITY)
    assert result["initializationVersion"] == state["initializationVersion"]
    reading = result["reading"]
    assert reading["occupied"] and reading["depthMeters"] == 0 and reading["heightZero"] == "equalVolumeSphere"
    assert [crossing["entering"] for crossing in reading["crossings"]] == [True, False]
    assert reading["crossings"][0]["positionMeters"] == reading["positionMeters"]
    assert reading["crossings"][0]["signedHeightMeters"] == reading["signedHeightMeters"]
    assert len(reading["cornersMeters"]) == 4
    components = reading["components"]
    # This zero-mixing control retains both S07 components at their measured local masses.
    assert [row["component"] for row in components] == [2, 3], components
    assert math.fsum(row["massKilograms"] for row in components) == reading["massKilograms"], reading
    # Two rounded ratios and their addition, or one split and recombination, at binary64 precision.
    fractions = sum(row["massFraction"] for row in components)
    assert abs(fractions - 1) <= 3 * math.ulp(1.0), fractions
    for component in components:
        mass = component["massKilograms"]
        assert mass > 0 and component["massFraction"] == mass / reading["massKilograms"], component
        phases = component["solidMassKilograms"] + component["liquidMassKilograms"]
        assert abs(phases - mass) <= 2 * math.ulp(mass), (phases, mass, "kg")
    empty = client.call("game_query", {"positionMeters": vacuum_position(reading)})["reading"]
    assert not empty["occupied"] and empty["depthMeters"] is None and empty["gravityMetersPerSecondSquared"] > 0
    assert not {"point", "components", "temperatureKelvin", "densityKilogramsPerCubicMeter"}.intersection(empty)
    verify_neighborhoods(client, state, site, result)
    verify_sphere_queries(client, state, site, result)
    selected = client.call("game_set_view", {**site, "inspectorVisible": True, "daylight": True})
    assert selected["inspectorVisible"] and selected["view"]["daylight"]
    assert client.call("game_query")["reading"] == reading
    selected_sphere = client.call("game_query", {"radiusMeters": 1})
    assert selected_sphere["reading"] == reading
    assert selected_sphere["sphere"] == client.call("game_query", {**site, "radiusMeters": 1})["sphere"]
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


def verify_unresolved_step(client, selected, jump):
    # See docs/motion-work.md#geometry-and-storage. This compression has the right sign but unresolved work.
    initial = verify_initial_motion(client, selected)
    region = {"halfWidthMeters": 100_000, "radiusMeters": 100_000}
    before = client.call("game_query", region)
    assert before["trackedMaterial"]["availability"] == "available", before
    client.call("game_advance", jump)
    failed = settled(client, selected["runIdentity"])
    assert failed["phase"] == "failed", failed
    error = failed["error"]
    conflict = re.search(
        r"Motion at point 0, \+(\S+) s\. Pressure work (\S+) J conflicts with volume change (\S+) m\^3 "
        r"at (\S+) Pa below coordinate resolution (\S+) m\^3", error)
    assert conflict, error
    seconds, work, change, pressure, resolution = map(float, conflict.groups())
    _, duration = deep_time(1, int(MAXIMUM))
    assert seconds == float(duration), (error, duration, "s")
    assert all(map(math.isfinite, (work, change, pressure, resolution))), error
    assert 0 < -change <= resolution and 0 < work <= pressure * resolution, error
    # The socket reports the stored volume change. The solver also checks its first variation separately.
    geometric_work = -pressure * change
    discrepancy = abs(work - geometric_work) / geometric_work
    assert math.isfinite(discrepancy) and discrepancy > 0.001, (discrepancy, error)
    outcome = {"phase": "failed", "error": error, "targetStep": "1"}
    assert failed == {**selected, **outcome}, (selected, failed)
    after = client.call("game_query", region)
    assert after == {**before, **outcome}, (before, after)
    repeated = client.call("game_get_planet_diagnostics", {"previous": initial["cursor"]})
    assert repeated == {**initial, "continuity": {"status": "unchanged"}}, (initial, repeated)


def verify_active_run(client, previous_run):
    # Same 64-bit step count, with the default S08 exchange. Keep a fixed site inside a selected owner.
    started = start_planet(client, {**START, "seed": "42", "stepCount": MAXIMUM})
    run = started["runIdentity"]
    assert run != previous_run
    state = paused(client, run, 0)
    assert state["seed"] == "42" and state["mixingAmplitude"] == 0.01 and state["stepCount"] == MAXIMUM, state
    surface = client.call("game_query", {"screen": [0.5, 0.5]})["reading"]
    position = [math.fsum(axis) / 4 for axis in zip(*surface["cornersMeters"])]
    selected = client.call("game_set_view", {"positionMeters": position, "inspectorVisible": True})
    initial = verify_initial_motion(client, selected)
    origin = client.call("game_query")["trackedMaterial"]
    assert origin["start"] == origin["end"] and origin["start"]["revision"] == state["revision"], origin
    jump = {**boundary(state), "steps": 1}
    pipeline(client, "game_advance", jump)
    later = paused(client, run, 1)
    client.call("game_advance", jump, expect_error=True)
    assert client.call("game_get_state") == later
    assert later["stepCount"] == MAXIMUM and later["revision"] != state["revision"]
    assert later["view"]["positionMeters"] == position, later
    report = verify_interval(client, selected, later, initial)
    query = client.call("game_query")
    assert all(query[key] == later[key] for key in IDENTITY), query
    assert query["reading"]["positionMeters"] == position, query
    verify_owner_work(client, query, report["lastInterval"])
    tracked = query["trackedMaterial"]
    assert tracked["availability"] == "available" and tracked["runIdentity"] == run, tracked
    assert tracked["point"] == surface["point"] == query["reading"]["point"], tracked
    assert tracked["start"] == origin["start"] and tracked["components"] == origin["components"], tracked
    assert tracked["end"]["revision"] == later["revision"], tracked
    displacement = [end - start for end, start in zip(tracked["end"]["centroidMeters"],
                                                      tracked["start"]["centroidMeters"])]
    assert tracked["displacementMeters"] == displacement and math.hypot(*displacement) > 0, tracked
    assert later["massKilograms"] == state["massKilograms"], (state, later)
    client.call("game_run_to", {"targetStep": MAXIMUM})
    client.call("game_advance", {**boundary(later), "steps": 1}, expect_error=True)
    client.call("game_run_to", {"targetStep": int(later["step"]) + 10_000_000}, expect_error=True)
    assert client.call("game_get_state")["targetStep"] == MAXIMUM
    client.call("game_pause")
    stopped = paused(client, run)
    assert stopped["targetStep"] == MAXIMUM and int(stopped["step"]) >= 1, stopped
    resumed = client.call("game_resume")
    assert resumed["phase"] == "running" and resumed["targetStep"] == MAXIMUM, resumed
    client.call("game_pause")
    final = paused(client, run)
    assert final["targetStep"] == MAXIMUM and int(final["step"]) >= int(stopped["step"]), final


def verify_precision(binary):
    environment = dict(os.environ, SDL_GPU_DRIVER="unavailable", SDL_VIDEO_DRIVER="unavailable")
    with game_process(binary, environment=environment) as (_, endpoint), connected(endpoint) as client:
        schemas = discover(client)
        assert set(schemas) == NATIVE_TOOLS and all(not schema["additionalProperties"] for schema in schemas.values())
        verify_local_schemas(schemas)
        verify_neighborhood_schemas(schemas)
        verify_sphere_schema(schemas)
        start_schema = schemas["game_start_planet"]
        assert set(start_schema["required"]) == set(START)
        amplitude = start_schema["properties"]["mixingAmplitude"]
        assert (amplitude["type"], amplitude["minimum"], amplitude["maximum"], amplitude["default"]) == (
            "number", 0, 1, 0.01)
        assert set(schemas["game_advance"]["required"]) == {"runIdentity", "revision", "steps"}
        assert set(schemas["game_advance_day_time"]["required"]) == {
            "runIdentity", "revision", "numerator", "denominator"}
        original = client.call("game_get_state")
        invalid_restarts(client, original)
        assert original["worldAvailable"] is False, original
        client.call("game_query", {"positionMeters": [0, 0, 0]}, expect_error=True)
        client.call("game_query", {"positionMeters": [0, 0, 0], "halfWidthMeters": 100_000}, expect_error=True)
        client.call("game_query", {"positionMeters": [0, 0, 0], "radiusMeters": 1}, expect_error=True)
        client.call("game_query_local", expect_error=True)
        client.call("game_set_local_view", {"enabled": True}, expect_error=True)
        previous_run = interrupt_run(client)
        replacement = start_planet(client, {**START, "stepCount": MAXIMUM, "mixingAmplitude": -0.0})
        assert math.copysign(1, replacement["mixingAmplitude"]) == 1, replacement
        run = replacement["runIdentity"]
        assert run != previous_run
        state = paused(client, run, 0)
        assert state["seed"] == "0" and state["stepCount"] == MAXIMUM
        assert state["pointCount"] == state["initialPointCount"] == 200 and state["mixingAmplitude"] == 0
        assert math.copysign(1, state["mixingAmplitude"]) == 1, state
        assert state["ageYears"] == state["elapsedSeconds"] == "0" and "presented" not in state
        client.call("game_screenshot", expect_error=True)
        verify_queries(client, state)
        verify_local_terrain(client)
        selected = client.call("game_get_state")
        jump = {**boundary(state), "steps": 1}
        for change in ({"steps": 0}, {"revision": MAXIMUM}, {"runIdentity": previous_run}):
            client.call("game_advance", {**jump, **change}, expect_error=True)
        client.call("game_advance", {"steps": 1}, expect_error=True)
        verify_day_time_refusals(client, selected)
        verify_unresolved_step(client, selected, jump)
        verify_active_run(client, run)
    print("Exact identifiers, run replacement, CPU queries, unresolved work refusal, motion, pause and resume passed")
