"""Read the submitted image and check the same committed sample through MCP."""

import math
import time

from boundaries import advance, complete, query, sample, start
from readings import FIRST, check_height, probes, vacuum

LONGITUDE = math.atan2(-4, -3)


def edit(game, state, **changes):
    updated = game.call("game_set_view", **changes)
    assert sample(updated) == sample(state), updated
    assert (updated["phase"], updated["targetStep"]) == (state["phase"], state["targetStep"]), updated
    for key in ("daylight", "longitudeRadians", "latitudeRadians", "zoom", "layer", "section"):
        if key in changes:
            assert updated["view"][key] == changes[key], (changes, updated["view"])
    if "inspectorVisible" in changes:
        assert updated["inspectorVisible"] == changes["inspectorVisible"], updated
    return updated


def capture(game, state, label):
    frame, color, captured = game.capture(label)
    latest = game.call("game_get_state")
    for result in (frame, latest, latest["presented"]):
        assert sample(result) == sample(state), (label, result, state)
        assert result["view"] == state["view"], (label, result["view"], state["view"])
        assert result["inspectorVisible"] == state["inspectorVisible"], label
    if "reading" in frame:
        assert frame["reading"] == query(game, state), label
        assert latest["presented"]["reading"] == frame["reading"], label
    return frame, color, captured


def iron_color(percent):
    # S08 fixed mass-percent palette, docs/seeded-display.md.
    endpoint = (28, 91, 188) if percent < 30 else (202, 47, 27)
    weight = math.sqrt(min(1, abs(percent - 30) / 0.25))
    return tuple(round(middle + weight * (end - middle)) for middle, end in zip((242, 240, 224), endpoint))


def pressure_color(pascals):
    weight = min(1, abs(pascals - 80e9) / 80e9)
    endpoint = (43, 27, 85) if pascals < 80e9 else (242, 242, 136)
    return tuple(round(middle + weight * (end - middle)) for middle, end in zip((39, 154, 165), endpoint))


def check_pixels(game, frame, color, layer):
    viewport = frame["viewport"]
    width, height = viewport["width"], viewport["height"]
    colors = []
    for horizontal, vertical in ((-0.177, -0.121), (0.157, 0.134)):
        column = int(width / 2 + min(width, height) * horizontal)
        row = int(height / 2 + min(width, height) * vertical)
        pixel = [column + viewport["x"], row + viewport["y"]]
        reading = query(game, frame, screen=[(column + 0.5) / width, (row + 0.5) / height])
        assert reading["occupied"], reading
        check_height(reading)
        if layer == "globe":
            assert reading["depthMeters"] == 0 and len(reading["crossings"]) == 2, reading
            expected = (168, 124, 78)
        else:
            assert reading["depthMeters"] > 0, reading
            expected = (
                iron_color(reading["ironMassPercent"])
                if layer == "iron"
                else pressure_color(reading["pressurePascals"])
            )
        actual = color(*pixel)
        game.record(pixel=pixel, point=reading["point"], actual=actual, expected=expected)
        assert all(abs(first - second) <= 1 for first, second in zip(actual, expected)), (pixel, actual, expected)
        colors.append(actual)
    return colors


def pair(game, state, began=None):
    label = f"{state['seed']}-{state['step']}"
    globe = edit(
        game,
        state,
        daylight=False,
        longitudeRadians=LONGITUDE,
        latitudeRadians=0,
        zoom=1,
        inspectorVisible=False,
        section=False,
        layer="iron",
    )
    frame, color, captured = capture(game, globe, label + "-globe")
    if began is not None:
        game.metrics[f"startToGlobeSeconds-{label}"] = captured - began
    surface = check_pixels(game, frame, color, "globe")
    unseen = probes(game, globe)
    empty = vacuum(game, globe, unseen[0])
    selected = edit(game, globe, positionMeters=FIRST, inspectorVisible=True)
    cut = edit(game, selected, section=True, sectionAngleRadians=0, sectionZoom=1)
    frame, color, _ = capture(game, cut, label + "-iron")
    assert frame["reading"] == unseen[0], frame
    iron = check_pixels(game, frame, color, "iron")
    assert probes(game, cut) == unseen, label
    return {"readings": unseen, "empty": empty, "surface": surface, "iron": iron}


def far_side(game, state):
    back = edit(game, state, section=False, longitudeRadians=LONGITUDE + math.pi, latitudeRadians=0.2, zoom=1.4)
    back = edit(game, back, screen=[0.5, 0.5])
    surface, _, _ = capture(game, back, "42-2-far")
    reading = surface["reading"]
    assert reading["depthMeters"] == 0 and reading["occupied"], reading
    assert reading == query(game, back, screen=[0.5, 0.5]), reading
    below = edit(game, back, depthMeters=1_000_000)
    section = edit(game, below, section=True, sectionAngleRadians=0.36, layer="pressure")
    first = query(game, section)
    assert abs(first["depthMeters"] - 1_000_000) < 1e-6, first
    return section


def player_path(game):
    began = time.monotonic()
    state = start(game)
    initial = pair(game, state, began)
    initial_sample = sample(state)
    section = far_side(game, advance(game, state, 2))
    checkpoints = {}
    state = section
    for step, jump in ((2, 0), (3, 1), (5, 2)):
        if jump:
            state = advance(game, state, jump, replay=True)
        assert state["view"] == section["view"] and state["inspectorVisible"], state
        frame, color, _ = capture(game, state, f"42-{step}-pressure")
        check_pixels(game, frame, color, "pressure")
        fixed = query(game, state, positionMeters=frame["reading"]["positionMeters"])
        # A depth selection retains its original surface ray. An XYZ query has no ray history.
        for key in fixed.keys() - {"crossings"}:
            assert fixed[key] == frame["reading"][key], (step, key, fixed, frame)
        assert int(frame["step"]) == step, frame
        checkpoints[str(step)] = {"sample": sample(frame), "reading": fixed}
    assert checkpoints["2"]["reading"] == checkpoints["3"]["reading"] == checkpoints["5"]["reading"]
    selected = query(game, state)
    closed = edit(game, state, inspectorVisible=False)
    reopened = edit(game, closed, inspectorVisible=True)
    assert query(game, reopened) == selected
    assert pair(game, state) == initial
    began = time.monotonic()
    state = complete(game, began, game.call("game_run_to", targetStep=6), 6)
    continuation = probes(game, state)
    assert continuation == initial["readings"]
    state = advance(game, state, 1)
    state = advance(game, state, 5)
    globe = edit(game, state, section=False, inspectorVisible=False)
    capture(game, globe, "42-8-globe")
    assert probes(game, globe) == continuation
    return {"initial": initial, "start": initial_sample, "checkpoints": checkpoints, "end": sample(state)}


def other_seed(game, previous):
    began = time.monotonic()
    state = start(game, seed=43)
    assert state["runIdentity"] != previous["end"]["runIdentity"]
    initial = pair(game, state, began)
    assert pair(game, advance(game, state, 5)) == initial
    assert initial["surface"] == previous["initial"]["surface"]
    assert any(
        abs(left - right) > 2
        for first, second in zip(initial["iron"], previous["initial"]["iron"])
        for left, right in zip(first, second)
    ), initial
    return initial
