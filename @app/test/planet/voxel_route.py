"""Exercise and time the same local camera route on entry and return."""

import math
import time

from boundaries import sample
from voxel_observation import REGION_VOXELS_PER_EDGE, VOXEL_EDGE_METERS, inspect_local_frame

CENTER = [0.5, 0.5]
REGION_EDGE_METERS = REGION_VOXELS_PER_EDGE * VOXEL_EDGE_METERS
READY_TIMEOUT_SECONDS = 30
POLL_SECONDS = 0.02


def same_boundary(expected, observed, day_seconds, label):
    assert sample(observed, day_seconds=day_seconds) == sample(expected, day_seconds=day_seconds), (label, observed)
    for field in ("phase", "targetStep"):
        assert observed[field] == expected[field], (label, field, expected[field], observed[field])


def same_view(expected, observed, day_seconds, label):
    same_boundary(expected, observed, day_seconds, label)
    assert observed["view"] == expected["view"], (label, expected["view"], observed["view"])


def pixel(frame, color, screen):
    viewport = frame["viewport"]
    column = viewport["x"] + int(viewport["width"] * screen[0])
    row = viewport["y"] + int(viewport["height"] * screen[1])
    return color(column, row)


def ready_frame(game, state, label, day_seconds, action, *, fixed_matter=None):
    started = time.monotonic()
    accepted = game.call("game_set_local_view", **action)
    acknowledged = game.last_reply
    same_view(state, accepted, day_seconds, label)
    state_round_trips = []
    while True:
        sent = time.monotonic()
        current = game.call("game_get_state")
        observed = game.last_reply
        same_view(state, current, day_seconds, label)
        local = current["localTerrain"]
        assert local["phase"] in ("pending", "stale", "ready"), (label, local)
        assert local["requestedRevision"] == state["revision"], (label, local)
        state_round_trips.append({"phase": local["phase"], "seconds": observed - sent})
        presented_local = current.get("presented", {}).get("localTerrain")
        if local["phase"] == "ready" and (current["headless"] or presented_local == local):
            break
        if observed - started >= READY_TIMEOUT_SECONDS:
            raise TimeoutError((label, action, local))
        time.sleep(POLL_SECONDS)

    requested = time.monotonic()
    frame, color, captured = game.capture(label)
    same_view(state, frame, day_seconds, label)
    presented = game.call("game_get_state")["presented"]
    same_view(state, presented, day_seconds, label)
    evidence, native_metrics = inspect_local_frame(
        game, current, frame, presented, pixel(frame, color, CENTER), day_seconds, require_hit=bool(fixed_matter)
    )
    if fixed_matter:
        measured = game.call("game_query", positionMeters=fixed_matter["positionMeters"])
        same_view(state, measured, day_seconds, label)
        assert measured["reading"] == fixed_matter, (label, measured["reading"], fixed_matter)
    timing = {
        "acceptSeconds": acknowledged - started,
        "observedReadySeconds": observed - started,
        "observedImageSeconds": captured - started,
        "stateRoundTrips": state_round_trips,
        "screenshotRoundTripSeconds": captured - requested,
        **native_metrics,
    }
    game.metrics.setdefault("localRoute", {})[label] = timing
    game.record(localFrame=label, evidence=evidence, timing=timing)
    return evidence


def region_of(position):
    # Floor matches the half-open planet-aligned regions, including negative positions.
    return tuple(math.floor(coordinate / REGION_EDGE_METERS) for coordinate in position)


def route_pass(game, state, site, label, day_seconds, fixed_matter):
    entry = ready_frame(game, state, f"{label}-entry", day_seconds, {"enabled": True}, fixed_matter=fixed_matter)
    surface = state["view"]["positionMeters"]
    # Projecting a retained physical site back to depth zero may round in planet XYZ.
    tolerance = 8 * math.ulp(max(map(abs, surface)))
    assert math.dist(surface, entry["focusMeters"]) <= tolerance, (label, surface, entry["focusMeters"])
    if site == "unlit":
        assert not entry["daylight"] and any(entry["centralColor"]), (label, entry)
        radial = [value - origin for value, origin in zip(surface, fixed_matter["centerOfMassMeters"])]
        assert math.fsum(component * light for component, light in zip(radial, entry["towardLight"])) < 0, (label, entry)
    if site == "pole":
        return {"entry": entry}

    nearer = ready_frame(game, state, f"{label}-zoom", day_seconds, {"zoomFactor": 1.25})
    assert nearer["spanMeters"] < entry["spanMeters"], (label, entry, nearer)
    sweep = [
        ready_frame(game, state, f"{label}-orbit-{index}", day_seconds, {"orbitRadians": [0.15, -0.30]})
        for index in range(1, 4)
    ]
    assert len({tuple(evidence["camera"]["towardCamera"]) for evidence in (nearer, *sweep)}) == 4, (label, sweep)
    moved = ready_frame(game, state, f"{label}-pan", day_seconds, {"panMeters": [3.5, 0]})
    assert region_of(sweep[-1]["focusMeters"]) != region_of(moved["focusMeters"]), (label, sweep[-1], moved)
    return {"entry": entry, "zoom": nearer, "orbit": sweep, "moved": moved}


def leave(game, state, label, day_seconds):
    restored = game.call("game_set_local_view", enabled=False)
    same_view(state, restored, day_seconds, label)
    assert "localTerrain" not in restored and restored["inspectorVisible"] == state["inspectorVisible"], restored


def exercise_local_route(game, state, site, label, day_seconds, fixed_matter):
    first = route_pass(game, state, site, f"{label}-first", day_seconds, fixed_matter)
    leave(game, state, label, day_seconds)
    returned = route_pass(game, state, site, f"{label}-return", day_seconds, fixed_matter)
    leave(game, state, label, day_seconds)
    assert returned == first, (label, first, returned)
    coordinates = first["entry"]["voxel"]["coordinates"]
    inactive = game.call("game_query_local", voxelCoordinates=coordinates)
    same_view(state, inactive, day_seconds, label)
    assert inactive["localTerrain"]["phase"] == "inactive", inactive
    assert inactive["voxel"] == {"status": "unavailable", "coordinates": coordinates}, inactive
    return first
