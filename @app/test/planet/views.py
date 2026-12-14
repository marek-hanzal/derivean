"""Read the submitted image and check the same committed sample through MCP."""

import math
import time

from boundaries import advance, complete, query, sample, start
from readings import FIRST, check_height, probes, vacuum
from surface_color import display_color, globe_emission

LONGITUDE = math.atan2(-4, -3)


def edit(game, state, *, day_seconds=None, **changes):
    updated = game.call("game_set_view", **changes)
    assert sample(updated, day_seconds=day_seconds) == sample(state, day_seconds=day_seconds), updated
    assert (updated["phase"], updated["targetStep"]) == (state["phase"], state["targetStep"]), updated
    for key in (
        "daylight",
        "longitudeRadians",
        "latitudeRadians",
        "zoom",
        "layer",
        "section",
        "sectionAngleRadians",
        "sectionZoom",
        "positionMeters",
    ):
        if key in changes:
            assert updated["view"][key] == changes[key], (changes, updated["view"])
    if "inspectorVisible" in changes:
        assert updated["inspectorVisible"] == changes["inspectorVisible"], updated
    return updated


def section_maximum(frame):
    scales = {
        "iron": (29.75, 30.25, "%"), "pressure": (0, 160e9, "Pa"), "speed": (0, 1000, "m/s"),
        "pressureAcceleration": (0, 10, "m/s²"), "gravityAcceleration": (0, 10, "m/s²"),
        "resultantAcceleration": (0, 10, "m/s²"),
    }
    layer = frame["view"]["layer"]
    assert frame["view"]["section"] and layer in scales, frame["view"]
    minimum, maximum, unit = scales[layer]
    assert frame["scale"] == {"minimum": minimum, "maximum": maximum, "unit": unit}, frame["scale"]
    return maximum


def capture(game, state, label, *, day_seconds=None):
    frame, color, captured = game.capture(label)
    latest = game.call("game_get_state")
    for result in (frame, latest, latest["presented"]):
        assert sample(result, day_seconds=day_seconds) == sample(state, day_seconds=day_seconds), (label, result, state)
        assert result["view"] == state["view"], (label, result["view"], state["view"])
        assert result["inspectorVisible"] == state["inspectorVisible"], label
        assert result["phase"] == state["phase"] and result["targetStep"] == state["targetStep"], label
    viewport = frame["viewport"]
    assert frame["aspectRatio"] == viewport["width"] / viewport["height"], label
    if state["view"]["section"]:
        section_maximum(frame)
        assert all(0 <= coordinate <= 1 for coordinate in frame["marker"]), frame
    if "reading" in frame:
        assert frame["reading"] == query(game, state, day_seconds=day_seconds), label
        assert latest["presented"]["reading"] == frame["reading"], label
    return frame, color, captured


def iron_color(percent):
    # S08 fixed mass-percent palette, docs/seeded-display.md.
    endpoint = (28, 91, 188) if percent < 30 else (202, 47, 27)
    weight = math.sqrt(min(1, abs(percent - 30) / 0.25))
    return tuple(round(middle + weight * (end - middle)) for middle, end in zip((242, 240, 224), endpoint))


def section_color(value, maximum):
    # docs/seeded-display.md linear pressure palette, also used by all four motion layers.
    weight = min(1, abs(2 * value / maximum - 1))
    endpoint = (43, 27, 85) if value < maximum / 2 else (242, 242, 136)
    return tuple(round(middle + weight * (end - middle)) for middle, end in zip((39, 154, 165), endpoint))


def check_pixels(game, frame, color, layer, *, day_seconds=None):
    assert layer in ("globe", "iron", "pressure"), layer
    assert layer == (frame["view"]["layer"] if frame["view"]["section"] else "globe"), frame["view"]
    viewport = frame["viewport"]
    width, height = viewport["width"], viewport["height"]
    colors = []
    for horizontal, vertical in ((-0.177, -0.121), (0.157, 0.134)):
        column = int(width / 2 + min(width, height) * horizontal)
        row = int(height / 2 + min(width, height) * vertical)
        pixel = [column + viewport["x"], row + viewport["y"]]
        reading = query(game, frame, screen=[(column + 0.5) / width, (row + 0.5) / height], day_seconds=day_seconds)
        assert reading["occupied"], reading
        check_height(reading)
        if layer == "globe":
            assert reading["depthMeters"] == 0 and len(reading["crossings"]) == 2, reading
            entry, exit_crossing = reading["crossings"]
            assert entry["entering"] and not exit_crossing["entering"], reading
            assert entry["distanceMeters"] < exit_crossing["distanceMeters"], reading
            assert entry["positionMeters"] == reading["positionMeters"] and entry["point"] == reading["point"], reading
            assert not frame["view"]["daylight"], frame["view"]
            expected = display_color(globe_emission(reading["temperatureKelvin"]))
        else:
            assert reading["depthMeters"] > 0, reading
            expected = (iron_color(reading["ironMassPercent"]) if layer == "iron"
                        else section_color(reading["pressurePascals"], section_maximum(frame)))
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


def horizontal_span(game, state):
    # Differences remove any translation used to keep the selected point anchored during zoom.
    left = query(game, state, screen=[0.39, 0.5])
    right = query(game, state, screen=[0.61, 0.5])
    return [end - start for start, end in zip(left["positionMeters"], right["positionMeters"])]


def check_rotation(first, second):
    product = math.fsum(left * right for left, right in zip(first, second))
    cosine = product / (math.hypot(*first) * math.hypot(*second))
    ratio = math.hypot(*second) / math.hypot(*first)
    # Allow binary64 normalization and dot-product roundoff, well below a pixel of movement.
    assert abs(ratio - 1.125) <= 64 * math.ulp(1.0), ratio
    assert abs(cosine - math.cos(0.36)) <= 64 * math.ulp(1.0), cosine
    # At the viewport center a positive turn tilts east toward north, whose Z component is cos(latitude).
    vertical = second[2] / math.hypot(*second)
    assert abs(vertical - math.sin(0.36) * math.cos(0.2)) <= 64 * math.ulp(1.0), vertical


def far_side(game, state):
    back = edit(game, state, section=False, longitudeRadians=LONGITUDE + math.pi, latitudeRadians=0.2, zoom=1.4)
    back = edit(game, back, screen=[0.5, 0.5])
    surface, _, _ = capture(game, back, "42-2-far")
    reading = surface["reading"]
    assert reading["depthMeters"] == 0 and reading["occupied"], reading
    assert reading == query(game, back, screen=[0.5, 0.5]), reading
    below = edit(game, back, depthMeters=1_000_000)
    # docs/planet-view.md. The same horizontal offset rotates around the chosen radius and scales as 1/zoom.
    cut = edit(game, below, section=True, sectionAngleRadians=0, sectionZoom=1, layer="pressure")
    selected = query(game, cut)
    assert abs(selected["depthMeters"] - 1_000_000) < 1e-6, selected
    enlarged = edit(game, cut, sectionZoom=1.125)
    frame, color, _ = capture(game, enlarged, "42-2-zoom")
    check_pixels(game, frame, color, "pressure")
    before = horizontal_span(game, enlarged)
    anchored = query(game, enlarged, screen=frame["marker"])
    restored = edit(game, enlarged, sectionZoom=1)
    assert restored["view"] == cut["view"], (restored["view"], cut["view"])
    assert restored["view"]["sectionOffsetMeters"] == [0, 0], restored["view"]
    centered = query(game, restored, screen=frame["marker"])
    section = edit(game, restored, sectionAngleRadians=0.36)
    check_rotation(before, horizontal_span(game, section))
    assert frame["reading"] == selected == query(game, section)
    # Back-project one marker through zoom and rotation. Allow roundoff of basis and camera arithmetic.
    for hit in anchored, centered, query(game, section, screen=frame["marker"]):
        distance = math.dist(hit["positionMeters"], selected["positionMeters"])
        assert distance <= 64 * math.ulp(selected["referenceRadiusMeters"]), (distance, frame["marker"])
        assert hit["point"] == selected["point"] and hit["pressurePascals"] == selected["pressurePascals"], hit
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
    for earlier, later in (("2", "3"), ("3", "5")):
        before, after = checkpoints[earlier]["reading"], checkpoints[later]["reading"]
        assert before["positionMeters"] == after["positionMeters"] and before["cornersMeters"] != after["cornersMeters"]
    selected = query(game, state)
    closed = edit(game, state, inspectorVisible=False)
    reopened = edit(game, closed, inspectorVisible=True)
    assert query(game, reopened) == selected
    refined = pair(game, state)
    began = time.monotonic()
    state = complete(game, began, game.call("game_run_to", targetStep=6), 6)
    continuation = probes(game, state)
    globe = edit(game, state, section=False, inspectorVisible=False)
    capture(game, globe, "42-6-globe")
    assert probes(game, globe) == continuation
    return {"initial": initial, "refined": refined, "start": initial_sample, "checkpoints": checkpoints,
            "continuation": continuation, "end": sample(state)}


def other_seed(game, previous):
    began = time.monotonic()
    state = start(game, seed=43)
    assert state["runIdentity"] != previous["end"]["runIdentity"]
    initial = pair(game, state, began)
    later = advance(game, state, 5)
    pair(game, later)
    edit(game, later, inspectorVisible=False)
    # S08 preserves the point masses and geometry. Local temperature and emission can change.
    for before, after in zip(previous["initial"]["readings"], initial["readings"], strict=True):
        for field in ("point", "cornersMeters", "massKilograms", "densityKilogramsPerCubicMeter", "depthMeters"):
            assert before[field] == after[field], (field, before, after)
    assert any(
        abs(left - right) > 2
        for first, second in zip(initial["iron"], previous["initial"]["iron"])
        for left, right in zip(first, second)
    ), initial
    return {"start": sample(state), **initial}
