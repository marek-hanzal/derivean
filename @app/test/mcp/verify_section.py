"""Verify the plane, screen coordinates and fixed-site behavior of the submitted cut."""

import math
from pathlib import Path


def verify_section(client):
    reading = client.call("game_query", {"screen": [0.5, 0.5]})["reading"]
    offset = reading["referenceRadiusMeters"] / 2
    first = reading["centerOfMassMeters"].copy()
    first[0] += offset
    client.call("game_set_view", {"positionMeters": first, "section": True, "sectionAngleRadians": 0.3})
    position = reading["centerOfMassMeters"].copy()
    position[1] += offset
    client.call("game_set_view", {"positionMeters": position})
    image = client.call("game_screenshot")
    assert Path(image["path"]).read_bytes().startswith(b"\x89PNG")
    assert image["reading"]["positionMeters"] == position
    assert "marker" in image, f"Selected XYZ {position} outside its own section"
    assert image["view"]["sectionAngleRadians"] == 0.3
    screen = [0.55, 0.45]
    client.call("game_set_view", {"screen": screen})
    image = client.call("game_screenshot")
    assert Path(image["path"]).read_bytes().startswith(b"\x89PNG")
    # Allow for two basis transformations and normalization of the unit viewport.
    assert math.dist(image["marker"], screen) <= 8 * math.ulp(1.0), (image["marker"], screen)
    client.call("game_set_view", {"section": False})


def observe(client, **changes):
    updated = client.call("game_set_view", changes)
    image = client.call("game_screenshot")
    assert Path(image["path"]).read_bytes().startswith(b"\x89PNG")
    state = client.call("game_get_state")
    probe = client.call("game_query", {"screen": [0.59, 0.48]})
    for other in (updated, state, state["presented"], probe):
        assert image["view"] == other["view"] and image["revision"] == other["revision"]
    return image, probe["reading"]


def verify_axes(client, image):
    # Reconstruct each reported direction from a separate projection query.
    # Camera orthogonalization admits 64 binary64 ulps on the unit basis.
    view = image["view"]
    horizontal, vertical = view["sectionOffsetMeters"]
    origin = image["reading"]["centerOfMassMeters"]
    expected = [value + horizontal * right + vertical * up
                for value, right, up in zip(origin, view["sectionRight"], view["sectionUp"])]
    center = client.call("game_query", {"screen": [0.5, 0.5]})["reading"]["positionMeters"]
    tolerance = 64 * math.ulp(1.0) * image["reading"]["referenceRadiusMeters"]
    assert math.dist(center, expected) <= tolerance, (center, expected, tolerance, "m")
    for axis, screen in (("sectionRight", [0.6, 0.5]), ("sectionUp", [0.5, 0.4])):
        reading = client.call("game_query", {"screen": screen})["reading"]
        displacement = [value - origin for value, origin in zip(reading["positionMeters"], center)]
        length = math.hypot(*displacement)
        direction = [value / length for value in displacement]
        basis = view[axis]
        assert math.dist(basis, direction) <= 64 * math.ulp(1.0), (axis, basis, direction)


def verify_orientation(client):
    client.call("game_set_view", {"longitudeRadians": 0, "latitudeRadians": 0, "inspectorVisible": True})
    client.call("game_set_view", {"screen": [0.5, 0.5], "section": True, "sectionAngleRadians": 0})
    selected, probe = observe(client, screen=[0.645, 0.379])
    repeated, repeated_probe = observe(client, sectionAngleRadians=0)
    assert selected["marker"] == repeated["marker"], (selected["marker"], repeated.get("marker"))
    assert repeated["view"] == selected["view"] and repeated_probe == probe
    verify_axes(client, selected)
    turned, _ = observe(client, sectionAngleRadians=math.pi / 12)
    verify_axes(client, turned)
    assert any(turned["view"][axis] != selected["view"][axis] for axis in ("sectionRight", "sectionUp"))
    assert turned["reading"] == selected["reading"] and "marker" in turned
    assert math.dist(turned["marker"], selected["marker"]) <= 64 * math.ulp(1.0)
    restored, restored_probe = observe(client, sectionAngleRadians=0)
    assert restored["reading"] == selected["reading"] and restored_probe["point"] == probe["point"]
    # Allow for unit-basis roundoff scaled by the measured length of the scene.
    tolerance = 64 * math.ulp(1.0)
    for axis in ("sectionRight", "sectionUp"):
        assert math.dist(selected["view"][axis], restored["view"][axis]) <= tolerance, axis
    assert math.dist(selected["marker"], restored["marker"]) <= tolerance
    distance = math.dist(probe["positionMeters"], restored_probe["positionMeters"])
    assert distance <= tolerance * probe["referenceRadiusMeters"], (distance, "m")
    same_site, same_probe = observe(client, positionMeters=restored["reading"]["positionMeters"])
    assert same_site["view"] == restored["view"] and same_probe == restored_probe
    zoomed, _ = observe(client, sectionZoom=4)
    assert zoomed["view"]["sectionOffsetMeters"] != [0, 0]
    assert math.dist(zoomed["marker"], selected["marker"]) <= tolerance
    verify_axes(client, zoomed)
    reset, reset_probe = observe(client, sectionZoom=1)
    assert reset["view"]["sectionOffsetMeters"] == [0, 0]
    assert reset["view"] == same_site["view"] and reset_probe == same_probe
    print("Off-center pick, repeated angle, 15-degree round trip and fourfold zoom preserve probe", probe["point"])
