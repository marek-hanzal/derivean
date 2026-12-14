"""One fixed planetary direction, two buried sites and the corresponding native surface."""

import math

from boundaries import query, query_reply
from motion_material import GRAVITY, MEAN, MOMENTUM, PRESSURE, RESULTANT, VELOCITY, check_work
from neighborhoods import read_neighborhoods
from readings import FIRST, SECOND, check_height, site
from views import capture, check_pixels, edit, section_color, section_maximum
from surface_color import display_color, globe_emission
from voxel_route import CENTER, leave, pixel, ready_frame
from voxel_sites import CAMERAS, capture_projection
from voxel_surface import VOXEL_EDGE_METERS, coordinate_tolerance, difference, exterior_plane


MOTION_LAYERS = {
    "pressureAcceleration": PRESSURE, "gravityAcceleration": GRAVITY,
    "resultantAcceleration": RESULTANT, "speed": MEAN,
}


def surface_probe(game, state, label, interval, work):
    longitude, latitude = CAMERAS["unlit"]
    globe = edit(
        game, state, longitudeRadians=longitude, latitudeRadians=latitude, zoom=1, daylight=False,
        section=False, inspectorVisible=True, layer="iron",
    )
    globe = edit(game, globe, screen=CENTER)
    projection = capture_projection(game, globe, f"{label}-globe", None)
    surface = projection["reading"]
    reply = query_reply(game, globe, screen=CENTER)
    check_work(reply, interval, work)
    assert surface == reply["reading"], surface
    check_height(surface)
    position = surface["positionMeters"]
    assert surface["occupied"] and surface["depthMeters"] == 0, surface
    entry = surface["crossings"][0]
    assert entry["entering"] and entry["positionMeters"] == position and entry["point"] == surface["point"], entry
    radial = difference(position, surface["centerOfMassMeters"])
    radius = math.hypot(*radial)
    half_edge = VOXEL_EDGE_METERS / 2
    displacement = [value * half_edge / radius for value in radial]
    inside = site(game, globe, difference(position, displacement))
    outside = query(game, globe, positionMeters=[value + delta for value, delta in zip(position, displacement)])
    assert not outside["occupied"] and outside["depthMeters"] is None, outside
    assert all(outside.get(field) is None for field in (GRAVITY, MEAN, MOMENTUM, PRESSURE, RESULTANT, VELOCITY)), outside
    assert inside["point"] == surface["point"] and inside["cornersMeters"] == surface["cornersMeters"], inside
    assert abs(inside["depthMeters"] - half_edge) <= coordinate_tolerance(position), inside
    plane = exterior_plane(position, inside["cornersMeters"])
    local = ready_frame(game, globe, f"{label}-local", None, {"enabled": True}, fixed_matter=inside, surface=plane)
    assert math.dist(local["focusMeters"], position) <= coordinate_tolerance(position), local
    assert not local["daylight"] and local["matter"]["reading"]["point"] == inside["point"], local
    texture = local["voxel"]["texture"]
    assert texture["sourcePoint"] == inside["point"] and texture["temperatureKelvin"] == inside["temperatureKelvin"], texture
    # Forsterite has the same 0.5 emissivity as the unlit globe (docs/voxel-material.md and docs/globe-render.md).
    assert texture["component"] == next(item["component"] for item in inside["components"] if item["name"] == "forsterite")
    actual = projection["centralColors"][0]
    expected = display_color(globe_emission(surface["temperatureKelvin"]))
    projected = display_color(texture["emissionAndGloss"][:3])
    for measured in (actual, projected):
        assert all(abs(value - reference) <= 1 for value, reference in zip(measured, expected)), (measured, expected)
    leave(game, globe, label, None)
    return globe, {"globe": projection, "radiusMeters": radius, "inside": inside, "outside": outside, "local": local}


def inspect_motion(game, state, label, interval, work):
    globe, evidence = surface_probe(game, state, label, interval, work)
    selected = edit(game, globe, positionMeters=FIRST)
    cut = edit(game, selected, section=True, sectionAngleRadians=0, sectionZoom=1, layer="pressure")
    frame, color, _ = capture(game, cut, f"{label}-cut")
    evidence["pressurePixels"] = check_pixels(game, frame, color, "pressure")
    evidence["cut"] = {key: frame[key] for key in ("view", "marker", "scale", "viewport")}
    for name, position in (("near", FIRST), ("far", SECOND)):
        reading = site(game, cut, position)
        evidence[name] = reading
        sphere = query_reply(game, cut, positionMeters=position, radiusMeters=VOXEL_EDGE_METERS / 2)
        check_work(sphere, interval, work)
        assert sphere["reading"] == reading, sphere
        assert {"point": reading["point"], "positiveVolume": True} in sphere["sphere"]["hits"], sphere
    assert frame["reading"] == evidence["near"], frame
    evidence["neighborhoods"] = read_neighborhoods(game, cut, FIRST)
    assert frame["neighborhoods"] == evidence["neighborhoods"], frame
    evidence["layers"] = {}
    for layer, field in MOTION_LAYERS.items():
        cut = edit(game, cut, layer=layer)
        projected, color, _ = capture(game, cut, f"{label}-{layer}")
        assert projected["reading"] == frame["reading"] and projected["marker"] == frame["marker"], layer
        assert projected["viewport"] == frame["viewport"] and projected["neighborhoods"] == evidence["neighborhoods"]
        evidence["layers"][layer] = check_layer_pixel(projected, color, field)
    game.record(checkpoint=label, views=evidence)
    return evidence


def check_layer_pixel(frame, color, field):
    # The open ring leaves its centre unpainted. Speed colors represent the material mean.
    assert MOTION_LAYERS.get(frame["view"]["layer"]) == field, (field, frame["view"])
    value = math.hypot(*frame["reading"][field])
    expected = section_color(value, section_maximum(frame))
    actual = pixel(frame, color, frame["marker"])
    assert all(abs(channel - reference) <= 1 for channel, reference in zip(actual, expected)), (field, actual, expected)
    return {"scale": frame["scale"], "value": value, "markerColor": actual}
