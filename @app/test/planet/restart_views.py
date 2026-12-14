"""Compare committed sample identities, local measurements and submitted planet pixels."""

import hashlib

from boundaries import query, sample
from neighborhoods import read_neighborhoods
from readings import FIRST, site
from views import LONGITUDE, capture, check_pixels, edit


def physical_sample(state, day_seconds=None):
    identity = sample(state, day_seconds=day_seconds)
    del identity["runIdentity"]  # Scoped to one instance, never compared across socket processes.
    return {
        **identity,
        "massKilograms": state["massKilograms"],
        "internalEnergyJoules": state["internalEnergyJoules"],
    }


def location_readings(game, state, day_seconds=None, *, near=FIRST, reverse=False):
    positions = {"near": near, "far": [-value for value in near]}
    order = ("far", "near") if reverse else ("near", "far")
    readings = {label: site(game, state, positions[label], day_seconds=day_seconds) for label in order}
    neighborhoods = {
        label: read_neighborhoods(game, state, positions[label], day_seconds=day_seconds) for label in order
    }
    return {"sample": physical_sample(state, day_seconds), "readings": readings, "neighborhoods": neighborhoods}


def projection(game, state, label, layer, day_seconds):
    frame, color, _ = capture(game, state, label, day_seconds=day_seconds)
    assert (frame["width"], frame["height"]) == (1440, 900), frame
    pixels = check_pixels(game, frame, color, layer, day_seconds=day_seconds)
    viewport = frame["viewport"]
    width, height = viewport["width"], viewport["height"]
    radius = min(width, height) // 4
    middle_column = viewport["x"] + width // 2
    middle_row = viewport["y"] + height // 2
    # Compare the center of the planet viewport without toolbars or storage messages.
    region = bytes(
        component
        for row in range(middle_row - radius, middle_row + radius)
        for column in range(middle_column - radius, middle_column + radius)
        for component in color(column, row)
    )
    result = {
        "view": frame["view"],
        "viewport": viewport,
        "scale": frame.get("scale"),
        "marker": frame.get("marker"),
        "reading": frame.get("reading"),
        "neighborhoods": frame.get("neighborhoods"),
        "probes": pixels,
        "centralSquarePixels": 2 * radius,
        "centralSquareSha256": hashlib.sha256(region).hexdigest(),
    }
    if layer == "globe":
        crossing = query(game, frame, day_seconds=day_seconds, screen=[0.5, 0.5])
        assert len(crossing["crossings"]) == 2, crossing
        result["surfaceCrossingsMeters"] = [item["positionMeters"] for item in crossing["crossings"]]
    return result


def inspect(game, state, label, *, day_seconds=None, near=FIRST, reverse=False):
    far_position = [-value for value in near]
    if reverse:
        far = edit(game, state, positionMeters=far_position, section=False, inspectorVisible=True, day_seconds=day_seconds)
        assert query(game, far, day_seconds=day_seconds) == site(game, far, far_position, day_seconds=day_seconds), far
    globe = edit(
        game,
        state,
        daylight=False,
        longitudeRadians=LONGITUDE,
        latitudeRadians=0,
        zoom=1,
        inspectorVisible=True,
        section=False,
        layer="iron",
        positionMeters=near,
        day_seconds=day_seconds,
    )
    measured = location_readings(game, globe, day_seconds, near=near, reverse=reverse)
    measured["globe"] = projection(game, globe, label + "-globe", "globe", day_seconds)
    cut = edit(game, globe, section=True, sectionAngleRadians=0, sectionZoom=1, day_seconds=day_seconds)
    measured["section"] = projection(game, cut, label + "-iron", "iron", day_seconds)
    for key in ("globe", "section"):
        assert measured[key]["reading"] == measured["readings"]["near"], measured[key]
        assert measured[key]["neighborhoods"] == measured["neighborhoods"]["near"], measured[key]
    assert query(game, cut, positionMeters=near, day_seconds=day_seconds) == measured["readings"]["near"], cut
    game.record(checkpoint=label, measurement=measured)
    return measured


def match(label, actual, expected):
    assert actual.keys() == expected.keys(), (label, actual.keys(), expected.keys())
    for key in expected:
        if isinstance(expected[key], dict):
            match(f"{label}.{key}", actual[key], expected[key])
        else:
            assert actual[key] == expected[key], (label, key, actual[key], expected[key])
