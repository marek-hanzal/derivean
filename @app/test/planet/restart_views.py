"""Compare committed sample identities, local measurements and submitted planet pixels."""

import hashlib

from boundaries import query, sample
from readings import FIRST, SECOND, site
from views import LONGITUDE, capture, check_pixels, edit


def physical_sample(state, day_seconds=None):
    identity = sample(state, day_seconds=day_seconds)
    del identity["runIdentity"]  # Scoped to one instance, never compared across socket processes.
    return {
        **identity,
        "massKilograms": state["massKilograms"],
        "internalEnergyJoules": state["internalEnergyJoules"],
    }


def location_readings(game, state, day_seconds=None):
    readings = []
    for position in (FIRST, SECOND):
        if day_seconds is None:
            reading = site(game, state, position)
        else:
            result = game.call("game_query", positionMeters=position)
            assert sample(result, day_seconds=day_seconds) == sample(state, day_seconds=day_seconds), result
            assert result["view"] == state["view"] and result["targetStep"] == state["targetStep"], result
            reading = result["reading"]
            assert reading["occupied"] and reading["positionMeters"] == position, reading
        readings.append(reading)
    return {"sample": physical_sample(state, day_seconds), "readings": readings}


def projection(game, state, label, layer):
    frame, color, _ = capture(game, state, label)
    assert (frame["width"], frame["height"]) == (1440, 900), frame
    pixels = check_pixels(game, frame, color, layer)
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
    return {
        "view": frame["view"],
        "viewport": viewport,
        "scale": frame.get("scale"),
        "marker": frame.get("marker"),
        "reading": frame.get("reading"),
        "probes": pixels,
        "centralSquarePixels": 2 * radius,
        "centralSquareSha256": hashlib.sha256(region).hexdigest(),
    }


def inspect(game, state, label):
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
        positionMeters=FIRST,
    )
    measured = location_readings(game, globe)
    measured["globe"] = projection(game, globe, label + "-globe", "globe")
    cut = edit(game, globe, section=True, sectionAngleRadians=0, sectionZoom=1)
    measured["section"] = projection(game, cut, label + "-iron", "iron")
    for key in ("globe", "section"):
        assert measured[key]["reading"] == measured["readings"][0], measured[key]
    assert query(game, cut, positionMeters=FIRST) == measured["readings"][0], cut
    game.record(checkpoint=label, measurement=measured)
    return measured


def match(label, actual, expected):
    assert actual.keys() == expected.keys(), (label, actual.keys(), expected.keys())
    for key in expected:
        if isinstance(expected[key], dict):
            match(f"{label}.{key}", actual[key], expected[key])
        else:
            assert actual[key] == expected[key], (label, key, actual[key], expected[key])
