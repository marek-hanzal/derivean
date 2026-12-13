"""Verify geographic landings on the running inspector's confirmed terrain, including across the antimeridian."""

import math
import sys
import time

from mcp_client import discover, open_game
from verify_checkpoint_mcp import identify
from verify_surface_mcp import verify_player_ground

TOOL = "game_visit_surface"
ANGLES = {"latitudeDegrees": 90, "longitudeDegrees": 180, "yawDegrees": 360, "pitchDegrees": 89}
SITE = dict(latitudeDegrees=-35, longitudeDegrees=179.99993412786216, yawDegrees=90, pitchDegrees=3)


def verify_visit_schema(client, tools, origin):
    schema = tools[TOOL]
    assert not schema["additionalProperties"]
    assert set(schema["required"]) == set(schema["properties"]) == set(ANGLES) | set(identify(origin))
    for name, limit in ANGLES.items():
        field = schema["properties"][name]
        assert field["type"] == "number" and field["minimum"] == -limit and field["maximum"] == limit
    for name in identify(origin):
        assert schema["properties"][name] == {"type": "integer", "minimum": 1}
    client.call(TOOL, {**identify(origin), **SITE}, expect_error=True)
    assert client.call("game_get_state") == origin


def verify_rejections(client, state):
    arguments = {**identify(state), **SITE}
    client.call(TOOL, dict(arguments, altitudeMeters=1), expect_error=True)
    for name, value in arguments.items():
        client.call(TOOL, {key: item for key, item in arguments.items() if key != name}, expect_error=True)
        invalid = [None, True, str(value)]
        if name in ANGLES:
            invalid.extend([-ANGLES[name] - 0.001, ANGLES[name] + 0.001])
        else:
            invalid.extend([-1, 0, float(value), value + 1])
        for replacement in invalid:
            client.call(TOOL, {**arguments, name: replacement}, expect_error=True)
    unchanged = client.call("game_get_state")
    # Reading an archived state can change cache counters.
    for name in state.keys() - {"checkpoint"}:
        assert unchanged[name] == state[name], name


def verify_direction(player, latitude, longitude, yaw, pitch):
    # Independent planet-fixed basis. The prime meridian defines north at the poles.
    latitude, longitude, yaw, pitch = map(math.radians, (latitude, 0 if abs(latitude) == 90 else longitude, yaw, pitch))
    up = (math.cos(latitude) * math.cos(longitude), math.sin(latitude), -math.cos(latitude) * math.sin(longitude))
    north = (-math.sin(latitude) * math.cos(longitude), math.cos(latitude), math.sin(latitude) * math.sin(longitude))
    east = (-math.sin(longitude), 0, -math.cos(longitude))
    expected = [math.cos(pitch) * (math.cos(yaw) * forward + math.sin(yaw) * right) + math.sin(pitch) * vertical
                for forward, right, vertical in zip(north, east, up, strict=True)]
    # Allow binary64 rotation roundoff, well below a voxel at the surface.
    assert math.dist(player["lookDirectionUnit"], expected) < 1e-12, (player["lookDirectionUnit"], expected)
    assert abs(player["pitchRadians"] - pitch) < 1e-12


def verify_surface_visits(client):
    client.call("game_set_view", {"projection": "flat", "layer": "surface-height", "depthMeters": 750,
                                  "grid": True, "probeCellIndex": 0})
    initial = client.call("game_get_state")
    assert initial["phase"] == "live" and initial["probedCell"]["gridCellIndex"] == 0
    verify_rejections(client, initial)
    identity = identify(initial)

    def visit(latitudeDegrees, longitudeDegrees, yawDegrees, pitchDegrees):
        location = dict(latitudeDegrees=latitudeDegrees, longitudeDegrees=longitudeDegrees)
        cell = client.call("game_get_planet_cell", location)
        result = client.call(TOOL, dict(identity, **location, yawDegrees=yawDegrees, pitchDegrees=pitchDegrees))
        assert not result["running"] and result["status"] == "ready" and result["sessionStage"] == "live_play"
        assert result["view"] == dict(initial["view"], projection="surface", mapProjection="flat")
        for field in (*identity, "elapsedClock", "targetClock", "acceptedTicks", "completedTicks", "thermalBudget"):
            assert result[field] == initial[field], field
        player = result["player"]
        assert player["stopped"] and not player["failed"] and player["altitudeMeters"] == 0
        assert player["elapsedClock"] == player["targetClock"] == initial["player"]["elapsedClock"]
        assert player["cellIndex"] == result["probedCell"]["gridCellIndex"] == cell["cellIndex"]
        for field, degrees in location.items():
            if field == "longitudeDegrees" and abs(latitudeDegrees) == 90:
                continue
            assert abs(math.remainder(player[field] - degrees, 360)) < 1e-10, (field, player[field], degrees)
        verify_direction(player, latitudeDegrees, longitudeDegrees, yawDegrees, pitchDegrees)
        verify_player_ground(client, result)
        assert client.call("game_get_state")["player"] == player
        return player

    # Six metres either side of the same edge. Retain the chart and use the new ground column.
    west = visit(**SITE)
    east = visit(-35, -SITE["longitudeDegrees"], -90, -15)
    assert west["groundCellIndex"] == west["cellIndex"] != east["cellIndex"] == east["groundCellIndex"]
    assert abs(math.dist(west["chartMeters"], east["chartMeters"]) - 12) < 1e-6
    visit(90, -180, -360, 89)
    visit(-90, 180, 360, -89)
    visit(0, 0, 0, 0)
    assert client.call("game_set_view", initial["view"]) == initial["view"]
    assert client.call("game_get_state")["probedCell"]["gridCellIndex"] != 0

    running = client.call("game_set_running", {"running": True})
    client.call(TOOL, {**identify(running), **SITE}, expect_error=True)
    client.call("game_set_running", {"running": False})
    paused = client.await_step()
    deadline = time.monotonic() + 10
    while not paused["player"]["stopped"]:
        assert time.monotonic() < deadline
        paused = client.call("game_get_state")
    assert paused["view"] == initial["view"]
    pending = client.call("game_step", {"seconds": paused["sun"]["meanSolarDaySeconds"]})
    assert pending["status"] == "computing"
    client.call(TOOL, {**identify(pending), **SITE}, expect_error=True)
    reset = client.call("game_reset")
    client.call(TOOL, {**identity, **SITE}, expect_error=True)
    client.call(TOOL, {**identify(reset), **SITE}, expect_error=True)
    assert client.call("game_get_state") == reset
    print("Surface visits passed across a 12 m transect, both poles, invalid inputs, live time, tick and reset")


def verify_early_visit(client, state):
    assert state["seed"] == "47" and state["generationProgressFraction"] == .5
    # The previously open cut is buried. The same depth is still free in a second joint.
    sites = ((4968, 59.26803137844041, 30.38783223258439, True),
             (5764, -62.30512992072141, 47.767954250975755, False))
    for marker, latitude, longitude, occupied in sites:
        location = dict(latitudeDegrees=latitude, longitudeDegrees=longitude)
        reading = client.call("game_get_planet_cell", dict(location, depthMeters=80))
        terrain = reading["volume"]["terrain"]
        assert terrain["faultMarkerIndex"] == marker and terrain["containsPoint"] is occupied
        if occupied:
            assert any(deposit["markerIndex"] == marker and deposit["pulseCount"] > 0
                       for deposit in reading["volume"]["lava"]["deposits"])
        verify_paused_landing(client, state, location, reading, terrain)
    print("Paused visits to buried joint 4968 and open joint 5764 preserve the unfinished world")


def verify_paused_landing(client, state, location, reading, terrain):
    identity = identify(state)
    visited = client.call(TOOL, dict(identity, **location, yawDegrees=-138, pitchDegrees=37))
    assert visited["view"]["projection"] == "surface" and visited["player"]["stopped"]
    assert visited["player"]["groundCellIndex"] == reading["cellIndex"]
    assert abs(visited["player"]["groundElevationMeters"] - terrain["surfaceHeightMeters"]) < .0625
    verify_player_ground(client, visited)
    client.call("game_control_player", dict(identity, seconds=.125, forward=1), expect_error=True)
    client.call("game_set_view", state["view"])
    returned = client.call("game_get_state")
    for field in (*identity, "elapsedClock", "targetClock", "acceptedTicks", "completedTicks", "phase",
                  "generationProgressFraction", "thermalBudget", "running"):
        assert state[field] == visited[field] == returned[field], field
    assert returned["sessionStage"] == state["sessionStage"] == "generation_inspector"


if __name__ == "__main__":
    with open_game(sys.argv[1], "--generation-inspector", "--load-checkpoint", sys.argv[2]) as game:
        discover(game)
        current = game.call("game_get_state")
        if current["phase"] == "generation":
            verify_early_visit(game, current)
        else:
            verify_surface_visits(game)
