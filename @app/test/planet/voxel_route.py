"""Exercise and time the same local camera route on entry and return."""

import math
import time

from boundaries import sample
from voxel_observation import inspect_local_frame
from voxel_surface import exterior_plane, region_of

CENTER = [0.5, 0.5]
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


def ready_frame(game, state, label, day_seconds, action, *, fixed_matter=None, surface=None):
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
        game, current, frame, presented, pixel(frame, color, CENTER), day_seconds,
        initial_probe=fixed_matter is not None, surface=surface,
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


def route_pass(game, state, site, label, day_seconds, fixed_matter):
    position = state["view"]["positionMeters"]
    surface = exterior_plane(position, fixed_matter["cornersMeters"]) if site == "unlit" else None
    entry = ready_frame(
        game, state, f"{label}-entry", day_seconds, {"enabled": True}, fixed_matter=fixed_matter, surface=surface
    )
    # Projecting a retained physical site back to depth zero may round in planet XYZ.
    tolerance = 8 * math.ulp(max(map(abs, position)))
    assert math.dist(position, entry["focusMeters"]) <= tolerance, (label, position, entry["focusMeters"])
    if site == "unlit":
        assert not entry["daylight"] and any(entry["centralColor"]), (label, entry)
        radial = [value - origin for value, origin in zip(position, fixed_matter["centerOfMassMeters"])]
        assert math.fsum(component * light for component, light in zip(radial, entry["towardLight"])) < 0, (label, entry)
    if site == "pole":
        return {"entry": entry}

    nearer = ready_frame(game, state, f"{label}-zoom", day_seconds, {"zoomFactor": 1.25}, surface=surface)
    assert nearer["spanMeters"] < entry["spanMeters"], (label, entry, nearer)
    sweep = [
        ready_frame(game, state, f"{label}-orbit-{index}", day_seconds, {"orbitRadians": [0.15, -0.30]}, surface=surface)
        for index in range(1, 4)
    ]
    assert len({tuple(evidence["camera"]["towardCamera"]) for evidence in (nearer, *sweep)}) == 4, (label, sweep)
    moved = ready_frame(game, state, f"{label}-pan", day_seconds, {"panMeters": [3.5, 0]}, surface=surface)
    assert region_of(sweep[-1]["focusMeters"]) != region_of(moved["focusMeters"]), (label, sweep[-1], moved)
    # Raise the camera at the new focus so the ray crosses a known patch beyond the streamed edge.
    across = ready_frame(game, state, f"{label}-across", day_seconds, {"orbitRadians": [0, 0.90]}, surface=surface)
    expected = across["planarCheck"]
    assert expected["expectedStatus"] == {"matter": "hit", "collision": "hit"}, (label, across)
    lower, upper = expected["possibleRegionRange"]
    assert lower == upper, (label, across)
    region = across["voxel"]["regionCoordinates"]
    assert region == list(map(str, lower)) and region != sweep[-1]["voxel"]["regionCoordinates"], (label, sweep[-1], across)
    assert across["focusMeters"] == moved["focusMeters"], (label, moved, across)
    return {"entry": entry, "zoom": nearer, "orbit": sweep, "moved": moved, "across": across}


def leave(game, state, label, day_seconds):
    restored = game.call("game_set_local_view", enabled=False)
    same_view(state, restored, day_seconds, label)
    assert "localTerrain" not in restored and restored["inspectorVisible"] == state["inspectorVisible"], restored


def verify_submitted_query_scope(game, state, camera, label):
    width, height = camera["widthPixels"], camera["heightPixels"]
    screen = [(width // 2 + 0.5) / width, (height // 2 + 0.5) / height]
    picked = game.call("game_set_local_view", screen=screen)["localTerrain"]
    coordinates = picked["selection"]["voxelCoordinates"]
    selected_position = picked["reading"]["positionMeters"]
    deadline = time.monotonic() + READY_TIMEOUT_SECONDS
    while True:
        presented = game.call("game_get_state").get("presented", {})
        if presented.get("localTerrain") == picked:
            break
        if time.monotonic() >= deadline:
            raise TimeoutError((label, picked, presented))
        time.sleep(POLL_SECONDS)
    assert len(presented["neighborhoods"]) == 2, (label, presented)

    ray = game.call("game_query_local", screen=[0.6, screen[1]])
    voxel = game.call("game_query_local", voxelCoordinates=coordinates)
    for query in (ray, voxel):
        same_view(state, query, None, label)
        assert query["frameNumber"] == presented["frameNumber"], (label, query, presented)
        assert query["localTerrain"]["reading"]["positionMeters"] == selected_position, (label, query)
        assert "neighborhoods" not in query and "neighborhoodError" not in query, (label, query)
    if ray["matter"]["status"] == "hit":
        assert ray["reading"]["positionMeters"] != selected_position, (label, ray)
    else:
        assert ray["matter"]["status"] == "miss" and "reading" not in ray, (label, ray)
    assert voxel["voxel"]["status"] == "occupied" and "reading" not in voxel, (label, voxel)


def exercise_local_route(game, state, site, label, day_seconds, fixed_matter):
    first = route_pass(game, state, site, f"{label}-first", day_seconds, fixed_matter)
    leave(game, state, label, day_seconds)
    returned = route_pass(game, state, site, f"{label}-return", day_seconds, fixed_matter)
    if not state["headless"] and site == "unlit" and day_seconds is None:
        verify_submitted_query_scope(game, state, returned["across"]["camera"], label)
    leave(game, state, label, day_seconds)
    assert returned == first, (label, first, returned)
    coordinates = first["entry"]["voxel"]["coordinates"]
    inactive = game.call("game_query_local", voxelCoordinates=coordinates)
    same_view(state, inactive, day_seconds, label)
    assert inactive["localTerrain"]["phase"] == "inactive", inactive
    assert inactive["voxel"] == {"status": "unavailable", "coordinates": coordinates}, inactive
    return first
