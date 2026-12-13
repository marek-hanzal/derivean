"""Check the real player and both clocks on a live checkpoint with the game's socket and motion worker."""

import json
import math
import sys
import time

from mcp_client import connected, discover, game_process
from verify_checkpoint_mcp import identify
from verify_surface_visit_mcp import verify_direction

TOOL = "game_control_player"
RELEASED = {"forward": 0, "lateral": 0, "vertical": 0}


def wait_for_player(client):
    state = client.await_step()
    deadline = time.monotonic() + 30
    while not state["player"]["stopped"]:
        assert time.monotonic() < deadline, state["player"]
        state = client.call("game_get_state")
    player = state["player"]
    assert state["status"] == "ready" and not state["running"] and not player["failed"]
    assert player["elapsedClock"] == player["targetClock"]
    assert not player["controlPending"] and player["input"] == RELEASED, player
    return state


def elapsed_seconds(before, after):
    return math.fsum((after["epochSeconds"], after["localSeconds"], -before["epochSeconds"], -before["localSeconds"]))


def control(client, before, seconds=0, **controls):
    reply = client.call(TOOL, {**identify(before), "seconds": seconds, **controls})
    assert not reply["running"] and reply["view"] == before["view"]
    assert identify(reply) == identify(before)
    if seconds:
        assert reply["status"] == "computing" and reply["player"]["controlPending"]
        assert not reply["player"]["stopped"]
        for field in ("elapsedClock", "targetClock", "input", "flying", "chartMeters", "lookDirectionUnit"):
            assert reply["player"][field] == before["player"][field], field
    after = wait_for_player(client)
    assert after["worldRunIdentifier"] == before["worldRunIdentifier"]
    assert after["snapshotRevision"] == before["snapshotRevision"] + int(seconds > 0)
    assert after["completedTicks"] == after["acceptedTicks"] == before["completedTicks"] + int(seconds > 0)
    assert after["elapsedClock"] == reply["targetClock"]
    for start, finish in ((before, after), (before["player"], after["player"])):
        elapsed = elapsed_seconds(start["elapsedClock"], finish["elapsedClock"])
        # One rounding on the local lane of each split clock before and after the operation.
        assert abs(elapsed - seconds) <= 2 * math.ulp(86400.0), (elapsed, seconds, "s")
    return after


def verify_rejections(client, state):
    identity = identify(state)
    for field in identity:
        client.call(TOOL, {name: value for name, value in identity.items() if name != field}, expect_error=True)
        for invalid in (None, True, float(identity[field]), 0, identity[field] + 1):
            client.call(TOOL, {**identity, field: invalid}, expect_error=True)
    for field, limit in {**dict.fromkeys(RELEASED, 1), "yawDegrees": 360, "pitchDegrees": 89}.items():
        for invalid in (True, None, "0", limit + 0.001, -limit - 0.001):
            client.call(TOOL, {**identity, "flying": True, "seconds": 0.125, field: invalid}, expect_error=True)
    for invalid in (True, None, "1", -1, 1 / 256, 8.001):
        client.call(TOOL, {**identity, "seconds": invalid}, expect_error=True)
    for invalid in ({"flying": 1}, {"unknown": False}, {"lateral": 1}, {"forward": 1, "seconds": 0},
                    {"flying": False, "vertical": 1, "seconds": 1}, {"altitudeMeters": -1}):
        client.call(TOOL, {**identity, "yawDegrees": 42, **invalid}, expect_error=True)
    after = client.call("game_get_state")
    for field in state.keys() - {"checkpoint"}:
        assert after[field] == state[field], field


def verify_walking(client, state):
    turned = control(client, state, yawDegrees=90, pitchDegrees=-30)
    player = turned["player"]
    assert player["chartMeters"] == state["player"]["chartMeters"]
    verify_direction(player, player["latitudeDegrees"], player["longitudeDegrees"], 90, -30)
    level = control(client, turned, pitchDegrees=0)
    assert level["player"]["yawRadians"] == player["yawRadians"]
    assert not player["flying"] and player["walkMetersPerSecond"] == 4.6
    assert player["heightMeters"] > 1.5 and player["radiusMeters"] > 0.25
    assert player["groundElevationMeters"] == player["voxelColumn"]["topLayer"] / 8

    # Start near the center of the planetary cell on open ground. East is forward and south is right.
    previous = level
    for forward, lateral, seconds in ((1, 0, 1), (-0.5, 0, 0.25), (0, 1, 0.25), (0, -1, 0.25),
                                      (1, 1, 0.125), (0, 0, 1 / 128)):
        current = control(client, previous, seconds, forward=forward, lateral=lateral)
        start, finish = previous["player"], current["player"]
        assert not finish["flying"]
        radius = current["planetRadiusMeters"] + start["groundElevationMeters"]
        east = math.radians(math.remainder(finish["longitudeDegrees"] - start["longitudeDegrees"], 360))
        north = math.radians(finish["latitudeDegrees"] - start["latitudeDegrees"])
        measured = (radius * east * math.cos(math.radians(start["latitudeDegrees"])), radius * north)
        distance = 4.6 * seconds / max(1, math.hypot(forward, lateral))
        expected = (forward * distance, -lateral * distance)
        # One 15 mm character skin plus 1 mm Jolt contact tolerance, well below a voxel.
        assert math.dist(measured, expected) < 0.016, (measured, expected, "m", finish)
        previous = current
    client.call(TOOL, identify(level), expect_error=True)
    assert client.call(TOOL, identify(previous))["player"] == previous["player"]
    return previous


def verify_flight(client, state):
    airborne = control(client, state, 0.5, vertical=1, flying=True)
    player = airborne["player"]
    assert player["flying"] and player["flightMetersPerSecond"] == 12
    assert abs(player["altitudeMeters"] - 6) < 0.016, player
    descent = control(client, airborne, 0.25, vertical=-0.5)
    assert abs(descent["player"]["altitudeMeters"] - 4.5) < 0.016, descent["player"]
    released = control(client, descent, flying=False)
    assert released["player"]["altitudeMeters"] == descent["player"]["altitudeMeters"]
    assert not released["player"]["flying"]
    falling = control(client, released, 0.125)
    assert falling["player"]["radialVelocityMetersPerSecond"] < 0
    assert 0 < falling["player"]["altitudeMeters"] < released["player"]["altitudeMeters"]
    jumped = client.step(0.125)
    assert jumped["player"]["elapsedClock"] == falling["player"]["elapsedClock"]
    grounded = control(client, jumped, 2)
    assert grounded["player"]["radialVelocityMetersPerSecond"] == 0
    assert abs(grounded["player"]["altitudeMeters"]) < 0.016, grounded["player"]
    return grounded


def start_exclusive_step(client, state):
    # Pipeline the competing requests in one write. Eight seconds require at least sixteen worker wakes.
    requests = [(TOOL, {**identify(state), "seconds": 8, "forward": 0.125}),
                ("game_set_running", {"running": True}), ("game_step", {"seconds": 1}),
                (TOOL, identify(state)), ("game_set_running", {"running": False})]
    client.send_raw("".join(json.dumps({"jsonrpc": "2.0", "id": name + str(index), "method": "tools/call",
                                       "params": {"name": name, "arguments": arguments}}) + "\n"
                            for index, (name, arguments) in enumerate(requests)))
    for index, (name, _) in enumerate(requests):
        reply = client.receive()
        assert reply["id"] == name + str(index)
        result = reply["result"]
        if index in (0, len(requests) - 1):
            assert result["structuredContent"]["player"]["controlPending"]
        else:
            assert result["isError"], result


def verify_controls(client):
    schema = discover(client)[TOOL]
    state = client.call("game_get_state")
    assert state["phase"] == "live" and not state["running"]
    assert not schema["additionalProperties"] and set(schema["required"]) == set(identify(state))
    assert set(schema["properties"]) == set(identify(state)) | set(RELEASED) | {
        "yawDegrees", "pitchDegrees", "flying", "seconds"}
    properties = schema["properties"]
    assert properties["seconds"]["anyOf"] == [{"const": 0}, {"minimum": 1 / 128, "maximum": 8}]
    assert properties["flying"]["type"] == "boolean"
    for axis in RELEASED:
        assert properties[axis]["minimum"] == -1 and properties[axis]["maximum"] == 1
        assert properties[axis]["default"] == 0
    client.call(TOOL, identify(state), expect_error=True)
    site = client.call("game_get_planet_cell", {"cellIndex": 2681})
    placed = client.call("game_visit_surface", dict(identify(state), latitudeDegrees=site["latitudeDegrees"],
                         longitudeDegrees=site["longitudeDegrees"], yawDegrees=5, pitchDegrees=2))
    verify_rejections(client, placed)
    walked = verify_walking(client, placed)
    return verify_flight(client, walked)


def verify_reconnect(client, before):
    discover(client)
    after = wait_for_player(client)
    assert after["snapshotRevision"] == before["snapshotRevision"] + 1
    elapsed = elapsed_seconds(before["player"]["elapsedClock"], after["player"]["elapsedClock"])
    assert abs(elapsed - 8) <= 2 * math.ulp(86400.0), (elapsed, 8, "s")
    distance = math.dist(before["player"]["chartMeters"], after["player"]["chartMeters"])
    assert abs(distance - 4.6) < 0.016, (distance, 4.6, "m")
    running = client.call("game_set_running", {"running": True})
    client.call(TOOL, identify(running), expect_error=True)
    client.call("game_set_running", {"running": False})
    paused = wait_for_player(client)
    assert paused["player"]["chartMeters"] == after["player"]["chartMeters"]
    start_exclusive_step(client, paused)
    reset = client.call("game_reset")
    assert reset["worldRunIdentifier"] != after["worldRunIdentifier"]
    client.call(TOOL, identify(reset), expect_error=True)
    assert wait_for_player(client)["player"] == reset["player"]


if __name__ == "__main__":
    with game_process(sys.argv[1], "--generation-inspector", "--load-checkpoint", sys.argv[2]) as (_, endpoint):
        with connected(endpoint) as game:
            before_disconnect = verify_controls(game)
            start_exclusive_step(game, before_disconnect)
        with connected(endpoint) as game:
            verify_reconnect(game, before_disconnect)
    print("Paused movement, flight, release, input ownership, reconnect and reset passed")
