"""Measure production window readiness from a fresh globe through orbit and back on macOS."""

import math
import sys
import tempfile
import time
from argparse import ArgumentParser
from pathlib import Path

from boundaries import start
from flight_window import capture, observe_distance, resized, sample_image, set_fullscreen, transition
from restart_archives import Archives
from session import observe
from verify_flight import CENTER, ROOT, SETTINGS, check_screen, ready


def change(game, state, name, *motions):
    started = time.monotonic()
    for motion in motions:
        game.call("game_set_local_view", **motion)
    accepted = time.monotonic()
    view = ready(game, state)
    shown = time.monotonic()
    print(name, "requested", accepted - started, "s, submitted", shown - started, "s", flush=True)
    if name in ("above", "orbital"):
        observe_distance(game, name, view)
    elif name == "return":
        capture(game, name, view)
    game.record(stage=name, requestSeconds=accepted - started, toPresentationSeconds=shown - started,
                readbackSeconds=time.monotonic() - shown, eyeMeters=view["eyeMeters"], viewport=view["viewport"])
    return view


def travel(game, state, initial):
    above = change(game, state, "above", {"flySeconds": [0.125, 0, 0]}, {"lookRadians": [0, -math.pi / 2]},
                   {"flySeconds": [0, 0, 8]})
    high = change(game, state, "orbital", {"speedDoublings": 20}, {"flySeconds": [0, 0, 8 - 8 / 2**20]})
    returned = change(game, state, "return", {"flySeconds": [0, 0, -8]}, {"speedDoublings": -20},
                      {"lookRadians": [0, initial["pitchRadians"] + math.pi / 2]})
    assert abs(math.dist(high["eyeMeters"], above["eyeMeters"]) - (2**23 - 8)) < 1e-8, high
    assert abs(math.dist(returned["eyeMeters"], initial["eyeMeters"]) - 0.125) < 1e-8, returned
    assert returned["speedMetersPerSecond"] == initial["speedMetersPerSecond"] == 1
    assert all(game.metrics["surfaceVisible"].values()), game.metrics
    return returned


def fullscreen_travel(game, state, initial):
    returned = None
    try:
        transition(game, initial, True)
        expanded = resized(game, initial, True)
        check_screen(game, expanded)
        returned = travel(game, state, expanded)
        assert expanded["viewport"] == returned["viewport"]
    finally:
        if returned is None:
            set_fullscreen(game, False)
        else:
            transition(game, returned, False)
    restored = resized(game, dict(returned, viewport=initial["viewport"]), False)
    check_screen(game, restored)
    capture(game, "restored", restored)
    return restored


def inspect_return(game, state, returned):
    # Revisit the same location with a narrower stage and select the center of the actual drawable pixel.
    game.call("game_set_local_view", flight=False)
    game.call("game_set_view", inspectorVisible=True)
    view = change(game, state, "inspection", {"flight": True}, {"flySeconds": [0.125, 0, 0]})
    assert view["viewport"]["width"] < returned["viewport"]["width"]
    assert math.dist(view["eyeMeters"], returned["eyeMeters"]) < 1e-8
    assert math.dist(view["forward"], returned["forward"]) < 1e-14
    area = view["viewport"]
    screen = [(area[key] // 2 + 0.5) / area[key] for key in ("width", "height")]
    before = game.call("game_query_local", screen=screen)
    assert before["selection"]["status"] == "hit" and before["matter"]["status"] == "hit", before
    game.call("game_set_local_view", screen=screen)
    assert ready(game, state) == view
    local, _, samples = sample_image(game, "inspector", view, (0.5,))
    _, _, observed, pixel = samples[0]
    assert observed["inspectorVisible"] and observed["selection"] == before["selection"], observed
    assert local["selection"]["voxelCoordinates"] == observed["selection"]["voxelCoordinates"], local
    assert local["reading"]["positionMeters"] == observed["matter"]["positionMeters"], local
    game.record(inspectorPixel=pixel, selected=local["selection"], positionMeters=local["reading"]["positionMeters"])


def check_daylight(game, state):
    original = ready(game, state)
    view = change(game, state, "daylight", {"daylight": True}, {"lookRadians": [0, -original["pitchRadians"]]})
    assert view["eyeMeters"] == original["eyeMeters"] and abs(view["pitchRadians"]) < 1e-14
    local, _, samples = sample_image(game, "daylight", view, (0.1, 0.5, 0.94), daylight=True)
    assert local["irradianceWattsPerSquareMeter"] > 0 and local["starDistanceMeters"] > 0, local
    assert samples[0][2]["matter"]["status"] == "miss" and samples[-1][2]["matter"]["status"] == "hit"
    assert samples[0][3] != samples[-1][3], samples
    game.record(daylightHorizon=[dict(screen=screen, matter=probe["matter"], pixel=pixel)
                                for _, screen, probe, pixel in samples])


def visit(game, fullscreen, inspector, daylight):
    print("startup", game.metrics["startupToImageSeconds"], "s", flush=True)
    state = start(game, **SETTINGS)
    game.call("game_set_view", longitudeRadians=0, latitudeRadians=0, screen=CENTER, daylight=False)
    initial = change(game, state, "flight", {"flight": True})
    returned = fullscreen_travel(game, state, initial) if fullscreen else travel(game, state, initial)
    if inspector:
        inspect_return(game, state, returned)
    if daylight:
        check_daylight(game, state)


if __name__ == "__main__":
    if not __debug__ or sys.platform != "darwin":
        raise SystemExit("Use macOS Python without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / ".out/app/derivean")
    parser.add_argument("--fullscreen", action="store_true")
    parser.add_argument("--inspector", action="store_true")
    parser.add_argument("--daylight", action="store_true")
    options = parser.parse_args()
    binary = options.binary.resolve(strict=True)
    output = Path(tempfile.mkdtemp(prefix="flight-", dir=ROOT / ".out"))
    print(output, flush=True)
    with tempfile.TemporaryDirectory(dir=output) as home:
        profile = Archives(Path(home) / "flight")
        with observe(binary, output / "visit", window=True, environment=profile.environment) as desktop:
            visit(desktop, options.fullscreen, options.inspector, options.daylight)
        print("Window ascent and descent passed", desktop.metrics, flush=True)
