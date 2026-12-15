"""Confirm the submitted crosshair, native arrival and continued flight on a private MCP instance."""

import math
import sys
import time

from mcp_client import connected, discover, game_process
from verify_planet_boundary import IDENTITY, paused, start_planet
from verify_planet_control import START


def wait_for(client, boundary, field, target):
    deadline = time.monotonic() + 60
    while time.monotonic() < deadline:
        state = client.call("game_get_state")
        assert all(state[key] == boundary[key] for key in IDENTITY), state
        status = state[field]
        assert "error" not in status, status
        if status["phase"] == target:
            return state
        time.sleep(0.01)
    raise TimeoutError((field, target, status))


def verify_surface_flight(client):
    run = start_planet(client, {**START, "seed": 42})
    boundary = paused(client, run["runIdentity"], 0)
    edit = "game_set_local_view"
    request = {"flyToSurface": "crosshair"}
    client.call("game_set_view", {"screen": [0.5, 0.5]})
    client.call(edit, {"flight": True})
    client.call(edit, {"lookRadians": [0, -math.pi]})
    client.call(edit, {"speedDoublings": 20})
    client.call(edit, {"flySeconds": [0, 0, 8]})
    wait_for(client, boundary, "localTerrain", "ready")
    client.call(edit, request, expect_error=True)
    source = client.call("game_screenshot")
    probe = client.call("game_query_local")
    assert probe["matter"]["distanceMeters"] > 8_000_000 and "regions" not in source["localTerrain"], probe
    client.call(edit, {"lookRadians": [0, math.pi]})
    started = time.monotonic()
    receipt = client.call(edit, request)["surfaceFlight"]
    admitted = time.monotonic()
    assert receipt["frameNumber"] == source["frameNumber"] and receipt["phase"] == "pending", receipt
    assert receipt["positionMeters"] == probe["matter"]["positionMeters"], receipt
    assert all(receipt[key] == probe["ray"][key] for key in ("originMeters", "direction")), receipt
    pending = wait_for(client, boundary, "surfaceFlight", "prepared")
    prepared = time.monotonic()
    assert pending["localTerrain"]["camera"] == source["localTerrain"]["camera"], pending
    arrival = client.call("game_screenshot")
    state = client.call("game_get_state")
    assert state["surfaceFlight"] == dict(receipt, phase="presented"), state
    assert all(arrival[key] == boundary[key] for key in IDENTITY), arrival
    local = arrival["localTerrain"]
    eye = local["camera"]["eyeMeters"]
    assert eye == receipt["eyeMeters"] and local["camera"]["speedMetersPerSecond"] == 2**20, local
    observation = client.call("game_query_local")
    collision = observation["collision"]
    assert collision["status"] == observation["selection"]["status"] == observation["matter"]["status"] == "hit"
    assert not collision["hasVerifiedSupport"] and observation["support"]["status"] != "hit", observation
    physical = observation["matter"]["positionMeters"]
    assert math.dist(physical, receipt["positionMeters"]) <= 2**-18, observation
    client.call(edit, {"speedDoublings": -20})
    moved = client.call(edit, {"flySeconds": [0, 0, 0.25]})
    assert abs(math.dist(moved["localTerrain"]["camera"]["eyeMeters"], eye) - 0.25) < 1e-8, moved
    print("Surface flight", dict(sourceFrame=source["frameNumber"], destinationFrame=arrival["frameNumber"],
          requestMilliseconds=(admitted-started)*1000, preparationMilliseconds=(prepared-admitted)*1000,
          frameMilliseconds=local["frameMilliseconds"], eyeMeters=eye, physicalMeters=physical,
          collisionMeters=collision["positionMeters"], offsetMeters=math.dist(physical, collision["positionMeters"])))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    with game_process(sys.argv[1]) as (_, endpoint), connected(endpoint) as client:
        discover(client)
        verify_surface_flight(client)
