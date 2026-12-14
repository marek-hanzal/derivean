"""Relate the globe, local production view, section and fixed physical query."""

import math
import time

from readings import check_height
from voxel_route import CENTER, POLL_SECONDS, READY_TIMEOUT_SECONDS, exercise_local_route, pixel, same_boundary, same_view

SITES = ("unlit", "pole")
CAMERAS = {"unlit": (0.63, 0.31), "pole": (0.63, math.pi / 2)}


def capture_projection(game, state, label, day_seconds):
    if not state["headless"]:
        deadline = time.monotonic() + READY_TIMEOUT_SECONDS
        while True:
            presented = game.call("game_get_state").get("presented", {})
            if (presented.get("revision") == state["revision"] and presented.get("view") == state["view"]
                    and "localTerrain" not in presented):
                break
            if time.monotonic() >= deadline:
                raise TimeoutError((label, presented))
            time.sleep(POLL_SECONDS)
    frame, color, _ = game.capture(label)
    current = game.call("game_get_state")
    for observed in (frame, current, current["presented"]):
        same_view(state, observed, day_seconds, label)
        assert observed["inspectorVisible"] == state["inspectorVisible"], (label, observed)
    assert frame["view"] == current["presented"]["view"], label
    result = {key: frame[key] for key in ("view", "viewport", "reading")}
    result["centralColors"] = [pixel(frame, color, point) for point in (CENTER, (0.45, 0.43), (0.55, 0.57))]
    if state["view"]["section"]:
        assert frame["scale"] == {"minimum": 29.75, "maximum": 30.25, "unit": "%"}, frame["scale"]
        result["scale"] = frame["scale"]
    return result


def matter(game, state, position, day_seconds):
    observed = game.call("game_query", positionMeters=position)
    same_view(state, observed, day_seconds, "fixed matter query")
    reading = observed["reading"]
    assert reading["positionMeters"] == position, reading
    check_height(reading)
    return reading


def visit_site(game, state, site, day_seconds):
    label = f"{state['timeMode']}-{site}"
    longitude, latitude = CAMERAS[site]
    globe = game.call(
        "game_set_view", longitudeRadians=longitude, latitudeRadians=latitude, zoom=1,
        daylight=False, section=False, inspectorVisible=True, layer="iron",
    )
    same_boundary(state, globe, day_seconds, label)
    globe = game.call("game_set_view", screen=CENTER)
    globe_evidence = capture_projection(game, globe, f"{label}-globe", day_seconds)
    surface = game.call("game_query", screen=CENTER)
    same_view(globe, surface, day_seconds, label)
    surface = surface["reading"]
    check_height(surface)
    position = surface["positionMeters"]
    assert surface["occupied"] and surface["depthMeters"] == 0, (label, surface)
    assert globe["view"]["positionMeters"] == position, (label, globe["view"], position)
    center = surface["centerOfMassMeters"]
    radius = math.dist(center, position)
    # A half-voxel inward samples real matter away from rounded position ownership at the surface.
    inside = [value + (origin - value) * 0.0625 / radius for value, origin in zip(position, center)]
    original = matter(game, globe, inside, day_seconds)
    assert original["occupied"] and original["depthMeters"] > 0, (label, original)

    # The unlit site enters through the globe. The polar site enters through an open cut.
    section = {"section": True, "sectionAngleRadians": 0.23, "sectionZoom": 1.25}
    previous = game.call("game_set_view", **section) if site == "pole" else globe
    same_boundary(state, previous, day_seconds, label)
    if previous["view"]["section"]:
        before_cut = capture_projection(game, previous, f"{label}-section-before", day_seconds)
    local = exercise_local_route(game, previous, site, label, day_seconds, original)
    restored = game.call("game_get_state")
    same_view(previous, restored, day_seconds, label)
    assert matter(game, restored, inside, day_seconds) == original, (label, original)
    cut = restored if site == "pole" else game.call("game_set_view", **section)
    same_boundary(state, cut, day_seconds, label)
    cut_evidence = capture_projection(game, cut, f"{label}-section", day_seconds)
    if previous["view"]["section"]:
        assert cut_evidence == before_cut, (label, before_cut, cut_evidence)
    assert cut["view"]["positionMeters"] == position, (label, cut["view"], position)
    assert matter(game, cut, inside, day_seconds) == original, (label, original)
    return {"surface": surface, "fixedMatter": original, "globe": globe_evidence, "local": local, "section": cut_evidence}


def visit_sites(game, state, sites, *, day_seconds=None):
    return {site: visit_site(game, state, site, day_seconds) for site in sites}
