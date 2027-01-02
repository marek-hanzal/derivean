"""Verify the native MCP contract against the game without depending on worker timing."""

import math
import os

from mcp_client import connected, discover, game_process
from verify_planet_boundary import (
    IDENTITY,
    MAXIMUM,
    boundary,
    paused,
    pipeline,
    settled_any_mode,
    start_planet,
    verify_day_time_refusals,
    verify_deep_time,
)


NATIVE_TOOLS = {
    "game_get_state",
    "game_get_planet_diagnostics",
    "game_screenshot",
    "game_start_planet",
    "game_advance",
    "game_run_to",
    "game_save_planet",
    "game_load_planet",
    "game_pause",
    "game_resume",
    "game_enter_day_time",
    "game_return_to_deep_time",
    "game_advance_day_time",
    "game_set_view",
    "game_query",
    "game_enter_surface",
    "game_leave_surface",
    "game_move_surface",
    "game_inspect_surface_point",
}
# Use a 10 s interval for the socket checks with fast subdivision level 1 (42 Voronoi columns).
START = {"seed": "0", "surfaceRefinements": 1, "stepCount": "14415511680000000", "targetStep": "0"}


def vacuum_position(reading):
    radius = reading["surfaceRadiusMeters"]
    direction = reading["unitDirection"]
    return [component * (radius + 2.0e6) for component in direction]


def invalid_restarts(client, expected):
    for seed in (-1, 2**53, 1.5, True, None, [], {}, "", "01", "+1", " 2", "1\x00", str(2**64)):
        client.call("game_start_planet", {**START, "seed": seed}, expect_error=True)
    for change in (
        {"stepCount": 0},
        {"stepCount": 8, "targetStep": 9},
        {"surfaceRefinements": 0},
        {"surfaceRefinements": -1},
        {"surfaceRefinements": "1"},
        {"surfaceRefinements": 10},
        {"unknown": 1},
    ):
        client.call("game_start_planet", {**START, **change}, expect_error=True)
    for amplitude in (-0.01, 1.01, True, None, [], {}, "0"):
        client.call("game_start_planet", {**START, "mixingAmplitude": amplitude}, expect_error=True)
    client.call("game_start_planet", {"seed": 1}, expect_error=True)
    client.send({"method": "tools/call", "params": {"name": "game_start_planet", "arguments": START}})
    assert client.call("game_get_state") == expected


def verify_queries(client, state):
    client.call("game_query", expect_error=True)
    for arguments in (
        {"screen": [-1, 0]},
        {"screen": [1.01, 0]},
        {"positionMeters": [1, 2]},
        {"screen": [True, 1]},
        {"positionMeters": [0, 0, 0], "screen": [0, 0]},
    ):
        client.call("game_query", arguments, expect_error=True)
    site = {"screen": [0.5, 0.5]}
    result = client.call("game_query", site)
    assert all(result[field] == state[field] for field in IDENTITY)
    assert result["initializationVersion"] == state["initializationVersion"]
    reading = result["reading"]
    assert reading["occupied"] and abs(reading["depthMeters"]) <= 1.0e-3
    assert reading["heightZero"] == "equalVolumeSphere"
    components = reading["components"]
    assert [row["component"] for row in components] == [4], components
    assert abs(math.fsum(row["massKilograms"] for row in components) - reading["massKilograms"]) <= (
        4.0 * math.ulp(reading["massKilograms"])
    ), reading
    fractions = sum(row["massFraction"] for row in components)
    assert abs(fractions - 1.0) <= 3.0 * math.ulp(1.0), fractions
    for component in components:
        mass = component["massKilograms"]
        assert mass >= 0.0 and component["massFraction"] == mass / reading["massKilograms"], component
        phases = component["solidMassKilograms"] + component["liquidMassKilograms"]
        assert abs(phases - mass) <= 2.0 * math.ulp(max(mass, 1.0)), (phases, mass, "kg")

    # Central inner-core query at origin
    core = client.call("game_query", {"positionMeters": [0.0, 0.0, 0.0]})["reading"]
    assert core["occupied"] and core["isCentralCore"] and core["cellIndex"] == 0, core
    assert core["pressurePascals"] > reading["pressurePascals"], (core, reading)

    # Vacuum outside planet
    empty = client.call("game_query", {"positionMeters": vacuum_position(reading)})["reading"]
    assert not empty["occupied"] and empty["depthMeters"] is None and empty["gravityMetersPerSecondSquared"] > 0.0
    assert not {"components", "temperatureKelvin", "densityKilogramsPerCubicMeter"}.intersection(empty)

    # Sphere-BVH radial query
    sphere_result = client.call("game_query", {**site, "radiusMeters": 2.0e6})
    assert sphere_result["reading"] == reading
    assert len(sphere_result["sphereColumns"]) >= 1, sphere_result["sphereColumns"]

    assert state["view"]["layer"] == "natural" and state["view"]["showContours"] is True, state["view"]
    selected = client.call("game_set_view", {**site, "inspectorVisible": True, "daylight": True})
    assert selected["inspectorVisible"] and selected["view"]["daylight"]
    assert selected["view"]["layer"] == "natural" and selected["view"]["showContours"] is True
    assert client.call("game_query")["reading"] == reading
    selected_sphere = client.call("game_query", {"radiusMeters": 2.0e6})
    assert selected_sphere["reading"] == reading
    assert selected_sphere["sphereColumns"] == sphere_result["sphereColumns"]

    for change in (
        {},
        {"layer": "invalid"},
        {"screen": [0, 0]},
        {"zoom": 0},
        {"zoom": 5000},
        {"flatZoom": 0.5},
        {"flatZoom": 2048},
        {"showContours": 0},
        {"depthMeters": -1},
        {"daylight": 0},
        {"performanceOverlayVisible": 1},
        {"clayGeometryMode": 1},
    ):
        client.call("game_set_view", change, expect_error=True)
    client.call("game_set_view", {"zoom": 2, "inspectorVisible": False, "depthMeters": 1e15}, expect_error=True)
    assert client.call("game_get_state") == selected
    overlay_enabled = client.call("game_set_view", {"performanceOverlayVisible": True})
    assert overlay_enabled["performanceOverlayVisible"] is True, overlay_enabled
    overlay_disabled = client.call("game_set_view", {"performanceOverlayVisible": False})
    assert overlay_disabled["performanceOverlayVisible"] is False, overlay_disabled
    assert overlay_disabled == selected
    clay_enabled = client.call("game_set_view", {"clayGeometryMode": True})
    assert clay_enabled["clayGeometryMode"] is True, clay_enabled
    clay_disabled = client.call("game_set_view", {"clayGeometryMode": False})
    assert clay_disabled["clayGeometryMode"] is False, clay_disabled
    assert clay_disabled == selected
    invalid_restarts(client, selected)
    deep_view = client.call(
        "game_set_view",
        {
            "showContours": False,
            "zoom": 4096,
            "flatMap": True,
            "flatZoom": 1024,
            "flatCenterLongitudeRadians": 0.5,
            "flatCenterLatitudeRadians": 0.25,
        },
    )["view"]
    assert deep_view["showContours"] is False and deep_view["zoom"] == 4096, deep_view
    assert deep_view["flatMap"] is True and deep_view["flatZoom"] == 1024, deep_view
    assert abs(deep_view["flatCenterLongitudeRadians"] - 0.5) < 1.0e-5, deep_view
    assert abs(deep_view["flatCenterLatitudeRadians"] - 0.25) < 1.0e-5, deep_view
    restored_view = client.call(
        "game_set_view",
        {
            "showContours": True,
            "zoom": 1,
            "flatMap": False,
            "flatZoom": 1,
            "flatCenterLongitudeRadians": 0,
            "flatCenterLatitudeRadians": 0,
        },
    )["view"]
    assert restored_view["showContours"] is True and restored_view["zoom"] == 1 and not restored_view["flatMap"]
    assert client.call("game_query")["reading"] == reading


def interrupt_run(client):
    request = {"seed": MAXIMUM, "stepCount": MAXIMUM, "targetStep": MAXIMUM, "surfaceRefinements": 2}
    started = start_planet(client, request)
    position = [0, 0, 0]
    result = client.request("tools/call", {"name": "game_query", "arguments": {"positionMeters": position}})["result"]
    if result.get("isError"):
        assert not started["worldAvailable"] and "structuredContent" not in result, result
        assert "no planet" in result["content"][0]["text"].lower(), result
    else:
        query = result["structuredContent"]
        assert query["runIdentity"] == started["runIdentity"] and query["reading"]["positionMeters"] == position, query
        assert query["timeMode"] == "deepTime" and int(query["step"]) >= 0, query
    client.call("game_run_to", {"targetStep": str(int(MAXIMUM) - 1)}, expect_error=True)
    stopping = client.call("game_pause")
    assert stopping["runIdentity"] == started["runIdentity"] and stopping["targetStep"] == MAXIMUM, stopping
    assert stopping["phase"] in ("pauseRequested", "paused"), stopping
    verify_deep_time(stopping)
    client.call("game_run_to", {"targetStep": 0}, expect_error=True)
    return started["runIdentity"]


def verify_active_run(client, previous_run):
    started = start_planet(client, {**START, "seed": "42", "stepCount": MAXIMUM})
    run = started["runIdentity"]
    assert run != previous_run
    state = paused(client, run, 0)
    assert state["seed"] == "42" and state["mixingAmplitude"] == 0.05 and state["stepCount"] == MAXIMUM, state
    surface = client.call("game_query", {"screen": [0.5, 0.5]})["reading"]
    position = surface["positionMeters"]
    client.call("game_set_view", {"positionMeters": position, "inspectorVisible": True})
    initial = client.call("game_get_planet_diagnostics")
    assert initial["worldAvailable"] and initial["lastInterval"]["availability"] == "unavailable", initial
    thermo = initial["instant"]["inventory"]["thermodynamics"]
    assert thermo["temperatureKelvin"]["minimum"] <= thermo["temperatureKelvin"]["massWeightedMean"] <= (
        thermo["temperatureKelvin"]["maximum"]
    ), thermo
    assert thermo["pressurePascals"]["minimum"] <= thermo["pressurePascals"]["massWeightedMean"] <= (
        thermo["pressurePascals"]["maximum"]
    ), thermo

    jump = {**boundary(state), "steps": 1}
    pipeline(client, "game_advance", jump)
    later = paused(client, run, 1)
    client.call("game_advance", jump, expect_error=True)
    assert client.call("game_get_state") == later
    assert later["stepCount"] == MAXIMUM and later["revision"] != state["revision"]
    assert later["view"]["positionMeters"] == position, later
    report = client.call("game_get_planet_diagnostics", {"previous": initial["cursor"]})
    assert report["continuity"] == {"status": "adjacent"}, report
    interval = report["lastInterval"]
    assert interval["availability"] == "available" and "execution" not in interval, interval
    assert interval["start"] == {key: state[key] for key in IDENTITY}, interval
    assert interval["end"] == {key: later[key] for key in IDENTITY}, interval
    assert interval["endpointBalance"]["availability"] == "available", interval
    assert math.isfinite(interval["endpointBalance"]["internalEnergyJoules"]), interval
    assert "gravitationalPotentialEnergyChange" not in interval, interval
    assert {"resolvedMotion", "homogeneousMotion", "gravitationalPotentialEnergy"}.isdisjoint(
        report["instant"]["inventory"]
    ), report["instant"]["inventory"]
    query = client.call("game_query")
    assert all(query[key] == later[key] for key in IDENTITY), query
    assert query["reading"]["positionMeters"] == position, query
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

    # Regular planet before Deep Time completion (step < stepCount) must lock 3D surface landing cleanly.
    assert final["surfaceLandingUnlocked"] is False, final
    assert final["surfaceLandingLockReason"] == "deepTimeGenerationIncomplete", final
    assert "4.568 Gyr" in final["surfaceLandingLockedMessage"], final
    assert final["surface"]["landingUnlocked"] is False, final["surface"]
    assert final["surface"]["landingLockReason"] == "deepTimeGenerationIncomplete", final["surface"]
    locked_response = client.request(
        "tools/call",
        {"name": "game_enter_surface", "arguments": {"flying": False, "yawRadians": 0.5, "pitchRadians": -0.1}},
    )["result"]
    assert locked_response.get("isError") is True and "structuredContent" not in locked_response, locked_response
    assert "4.568 Gyr" in locked_response["content"][0]["text"], locked_response
    assert client.call("game_get_state")["surface"]["active"] is False
    return run


def verify_surface_landing_unlock_contract(client, previous_run):
    # 1. Main game (@app) is pure full-planet only: reject legacy `sandbox` argument cleanly.
    client.call(
        "game_start_planet",
        {"seed": "597", "surfaceRefinements": 2, "stepCount": "10", "targetStep": "10", "sandbox": True},
        expect_error=True,
    )

    # 2. Regular Deep Time planet stays locked at step 0 and mid-run (even paused at step == targetStep < stepCount),
    #    then immediately unlocks 3D landing once step == stepCount (4.568 Gyr).
    final_start = start_planet(
        client,
        {"seed": "42", "surfaceRefinements": 1, "stepCount": "2", "targetStep": "0"},
    )
    final_run = final_start["runIdentity"]
    assert final_run != previous_run
    step_zero = paused(client, final_run, 0)
    assert step_zero["surfaceLandingUnlocked"] is False, step_zero
    client.call("game_enter_surface", {"flying": False}, expect_error=True)

    client.call("game_advance", {**boundary(step_zero), "steps": 1})
    mid_step = paused(client, final_run, 1)
    assert mid_step["step"] == "1" and mid_step["targetStep"] == "1", mid_step
    assert mid_step["surfaceLandingUnlocked"] is False, mid_step
    client.call("game_enter_surface", {"flying": False}, expect_error=True)

    client.call("game_advance", {**boundary(mid_step), "steps": 1})
    completed = paused(client, final_run, 2)
    assert completed["step"] == "2" and completed["stepCount"] == "2", completed
    assert completed["surfaceLandingUnlocked"] is True, completed
    assert completed["surfaceLandingLockReason"] == "none", completed
    assert "surfaceLandingLockedMessage" not in completed, completed
    assert completed["surface"]["landingUnlocked"] is True, completed["surface"]

    entered = client.call("game_enter_surface", {"flying": False, "yawRadians": 0.5, "pitchRadians": -0.1})
    assert entered["surface"]["active"] is True and entered["surface"]["flying"] is False, entered["surface"]
    assert entered["surface"]["dayNightTimeScalePreset"] == "30x", entered["surface"]
    assert entered["surface"]["dayNightTimeScaleMultiplier"] == 30, entered["surface"]
    assert entered["surface"]["liveTimePlaying"] is True, entered["surface"]
    assert entered["surface"]["streamedChunkCount"] > 50, entered["surface"]
    sun_before = entered["surface"]["sunDirectionUnit"]
    timelapse = client.call(
        "game_move_surface",
        {"dayNightTimeScalePreset": "600x", "liveWallClockStepSeconds": 10.0},
    )
    assert timelapse["surface"]["dayNightTimeScalePreset"] == "600x", timelapse["surface"]
    assert timelapse["surface"]["dayNightTimeScaleMultiplier"] == 600, timelapse["surface"]
    assert abs(timelapse["surface"]["localElapsedSeconds"] - 6000.0) < 1.0e-6, timelapse["surface"]
    assert abs(timelapse["surface"]["localSurfacePhysicsElapsedSeconds"] - 10.0) < 1.0e-6, timelapse["surface"]
    sun_after = timelapse["surface"]["sunDirectionUnit"]
    sun_dot = max(-1.0, min(1.0, sum(a * b for a, b in zip(sun_before, sun_after))))
    assert math.degrees(math.acos(sun_dot)) > 20.0, (sun_before, sun_after)
    paused_surface = client.call(
        "game_move_surface",
        {"dayNightTimeScalePreset": "paused", "liveWallClockStepSeconds": 5.0},
    )
    assert paused_surface["surface"]["liveTimePlaying"] is False, paused_surface["surface"]
    assert abs(paused_surface["surface"]["localElapsedSeconds"] - 6000.0) < 1.0e-6, paused_surface["surface"]
    # Save while paused at +6000 s astronomical (remembered 600x preset), reload, and verify Day-Night clock,
    # fresh local physics clock (0.0 s), paused state, Sun direction, and remembered 600x resume preset survive!
    client.call("game_save_planet", {"slot": "day-night-roundtrip"})
    client.call("game_load_planet", {"slot": "day-night-roundtrip"})
    reloaded_state = client.call("game_get_state")
    assert reloaded_state["surface"]["active"] is True, reloaded_state["surface"]
    assert reloaded_state["surface"]["liveTimePlaying"] is False, reloaded_state["surface"]
    assert reloaded_state["surface"]["dayNightTimeScalePreset"] == "paused", reloaded_state["surface"]
    assert abs(reloaded_state["surface"]["localElapsedSeconds"] - 6000.0) < 1.0e-6, reloaded_state["surface"]
    assert abs(reloaded_state["surface"]["localSurfacePhysicsElapsedSeconds"]) < 1.0e-6, reloaded_state["surface"]
    sun_reloaded = reloaded_state["surface"]["sunDirectionUnit"]
    assert all(abs(a - b) < 1.0e-6 for a, b in zip(sun_after, sun_reloaded)), (sun_after, sun_reloaded)
    resumed_surface = client.call("game_move_surface", {"liveTimePlaying": True})
    assert resumed_surface["surface"]["dayNightTimeScalePreset"] == "600x", resumed_surface["surface"]
    client.call("game_move_surface", {"dayNightTimeScalePreset": "30x"})
    inspected = client.call("game_inspect_surface_point", {"showOverlay": True})
    assert inspected["hit"] is True and inspected["overlayVisible"] is True, inspected
    assert "locationAndMesh" in inspected and "geologyAndMeso" in inspected, inspected
    assert "materialAndState" in inspected and "isolationKeys" in inspected, inspected
    closed_overlay = client.call("game_inspect_surface_point", {"showOverlay": False})
    assert closed_overlay["overlayVisible"] is False, closed_overlay
    moved = client.call("game_move_surface", {"forward": 1.0, "durationSeconds": 0.5})
    assert moved["surface"]["active"] is True, moved["surface"]
    client.call("game_move_surface", {"forward": 1.0, "durationSeconds": 60.1}, expect_error=True)
    client.call("game_move_surface", {"forward": 1.0, "durationSeconds": -1.0}, expect_error=True)
    # Grounded walkers straddling a 1-voxel (0.25 m) stair edge sit up to maximumWalkingStepHeightMeters (0.375 m) above center support.
    assert moved["surface"]["altitudeMeters"] <= 0.375 + 1.0e-6, moved["surface"]
    flat = client.call("game_move_surface", {"flatMap": True})
    assert flat["surface"]["flatMap"] is True, flat["surface"]
    left = client.call("game_leave_surface")
    assert left["surface"]["active"] is False and left["surface"]["flatMap"] is False, left["surface"]
    client.call("game_inspect_surface_point", {}, expect_error=True)

    final_entered = client.call("game_enter_surface", {"flying": True, "altitudeMeters": 10.0})
    assert final_entered["surface"]["active"] is True and final_entered["surface"]["flying"] is True, final_entered["surface"]
    final_left = client.call("game_leave_surface")
    assert final_left["surface"]["active"] is False, final_left["surface"]


def verify_bidirectional_day_time(client, previous_run):
    started = start_planet(client, {"seed": "7", "surfaceRefinements": 1, "stepCount": "4568", "targetStep": "0"})
    run = started["runIdentity"]
    assert run != previous_run
    initial = paused(client, run, 0)
    assert initial["timeMode"] == "deepTime" and initial["elapsedSeconds"] == "0", initial

    client.call("game_enter_day_time")
    in_day_time = settled_any_mode(client, run)
    assert in_day_time["phase"] == "paused" and in_day_time["timeMode"] == "dayTime", in_day_time
    assert in_day_time["step"] == "0" and in_day_time["elapsedSeconds"] == "0", in_day_time
    assert in_day_time["revision"] == initial["revision"], in_day_time
    client.call("game_enter_day_time", expect_error=True)
    client.call("game_advance", {**boundary(in_day_time), "steps": 1}, expect_error=True)

    client.call("game_advance_day_time", {**boundary(in_day_time), "numerator": 3600, "denominator": 1})
    after_hour = settled_any_mode(client, run)
    assert after_hour["phase"] == "paused" and after_hour["timeMode"] == "dayTime", after_hour
    assert after_hour["step"] == "0" and after_hour["elapsedSeconds"] == "3600", after_hour
    assert int(after_hour["revision"]) == int(in_day_time["revision"]) + 1, after_hour

    client.call("game_return_to_deep_time")
    back_deep = settled_any_mode(client, run)
    assert back_deep["phase"] == "paused" and back_deep["timeMode"] == "deepTime", back_deep
    assert back_deep["step"] == "0" and back_deep["elapsedSeconds"] == "3600", back_deep
    assert back_deep["revision"] == after_hour["revision"], back_deep
    client.call("game_return_to_deep_time", expect_error=True)

    client.call("game_advance", {**boundary(back_deep), "steps": 1})
    step_one = settled_any_mode(client, run)
    assert step_one["phase"] == "paused" and step_one["timeMode"] == "deepTime", step_one
    assert step_one["step"] == "1" and step_one["elapsedSeconds"] == str(31_557_600 * 1_000_000), step_one
    assert int(step_one["revision"]) == int(back_deep["revision"]) + 1, step_one
    return run


def verify_precision(binary):
    environment = dict(os.environ, SDL_GPU_DRIVER="unavailable", SDL_VIDEO_DRIVER="unavailable")
    with game_process(binary, environment=environment) as (_, endpoint), connected(endpoint) as client:
        schemas = discover(client)
        assert set(schemas) == NATIVE_TOOLS and all(not schema["additionalProperties"] for schema in schemas.values())
        start_schema = schemas["game_start_planet"]
        assert set(start_schema["required"]) == set(START)
        amplitude = start_schema["properties"]["mixingAmplitude"]
        assert (amplitude["type"], amplitude["minimum"], amplitude["maximum"], amplitude["default"]) == (
            "number", 0, 1, 0.05)
        assert set(schemas["game_advance"]["required"]) == {"runIdentity", "revision", "steps"}
        assert set(schemas["game_advance_day_time"]["required"]) == {
            "runIdentity", "revision", "numerator", "denominator"}
        cruise_speed = schemas["game_move_surface"]["properties"]["cruiseMetersPerSecond"]
        assert (cruise_speed["type"], cruise_speed["minimum"], cruise_speed["maximum"]) == ("number", 4, 120)
        duration_seconds = schemas["game_move_surface"]["properties"]["durationSeconds"]
        assert (duration_seconds["type"], duration_seconds["minimum"], duration_seconds["maximum"]) == ("number", 0, 60)
        view_properties = schemas["game_set_view"]["properties"]
        assert view_properties["showContours"]["type"] == "boolean"
        assert view_properties["performanceOverlayVisible"]["type"] == "boolean"
        assert view_properties["clayGeometryMode"]["type"] == "boolean"
        assert (view_properties["zoom"]["type"], view_properties["zoom"]["exclusiveMinimum"],
                view_properties["zoom"]["maximum"]) == ("number", 0, 4096)
        assert (view_properties["flatZoom"]["type"], view_properties["flatZoom"]["minimum"],
                view_properties["flatZoom"]["maximum"]) == ("number", 1, 1024)
        assert view_properties["flatCenterLongitudeRadians"]["type"] == "number"
        assert view_properties["flatCenterLatitudeRadians"]["type"] == "number"
        original = client.call("game_get_state")
        invalid_restarts(client, original)
        assert original["worldAvailable"] is False, original
        client.call("game_query", {"positionMeters": [0, 0, 0]}, expect_error=True)
        client.call("game_query", {"positionMeters": [0, 0, 0], "radiusMeters": 1}, expect_error=True)
        previous_run = interrupt_run(client)
        replacement = start_planet(client, {**START, "stepCount": MAXIMUM, "mixingAmplitude": -0.0})
        assert math.copysign(1, replacement["mixingAmplitude"]) == 1, replacement
        run = replacement["runIdentity"]
        assert run != previous_run
        state = paused(client, run, 0)
        assert state["seed"] == "0" and state["stepCount"] == MAXIMUM
        assert state["voronoiColumnCount"] == 42 and state["cellCount"] == 43 and state["mixingAmplitude"] == 0
        assert math.copysign(1, state["mixingAmplitude"]) == 1, state
        assert state["ageYears"] == state["elapsedSeconds"] == "0" and "presented" not in state
        client.call("game_screenshot", expect_error=True)
        verify_queries(client, state)
        selected = client.call("game_get_state")
        jump = {**boundary(state), "steps": 1}
        for change in ({"steps": 0}, {"revision": MAXIMUM}, {"runIdentity": previous_run}):
            client.call("game_advance", {**jump, **change}, expect_error=True)
        client.call("game_advance", {"steps": 1}, expect_error=True)
        verify_day_time_refusals(client, selected)
        day_time_run = verify_bidirectional_day_time(client, run)
        active_run = verify_active_run(client, day_time_run)
        verify_surface_landing_unlock_contract(client, active_run)
    print("Exact identifiers, Voronoi queries, step advancement, pause and resume passed")
