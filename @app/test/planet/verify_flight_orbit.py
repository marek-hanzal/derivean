"""Measure production window readiness from a fresh globe through orbit and back on macOS."""

import math
import sys
import tempfile
import time
from argparse import ArgumentParser
from pathlib import Path

from boundaries import start
from flight_window import capture, observe_distance
from restart_archives import Archives
from session import observe
from verify_flight import CENTER, ROOT, SETTINGS, ready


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


def visit(game):
    print("startup", game.metrics["startupToImageSeconds"], "s", flush=True)
    state = start(game, **SETTINGS)
    game.call("game_set_view", longitudeRadians=0, latitudeRadians=0, screen=CENTER, daylight=False)
    initial = change(game, state, "flight", {"flight": True})
    above = change(game, state, "above", {"flySeconds": [0.125, 0, 0]}, {"lookRadians": [0, -math.pi / 2]},
                   {"flySeconds": [0, 0, 8]})
    high = change(game, state, "orbital", {"speedDoublings": 20}, {"flySeconds": [0, 0, 8 - 8 / 2**20]})
    returned = change(game, state, "return", {"flySeconds": [0, 0, -8]}, {"speedDoublings": -20},
                      {"lookRadians": [0, initial["pitchRadians"] + math.pi / 2]})
    assert abs(math.dist(high["eyeMeters"], above["eyeMeters"]) - (2**23 - 8)) < 1e-8, high
    assert abs(math.dist(returned["eyeMeters"], initial["eyeMeters"]) - 0.125) < 1e-8, returned
    assert returned["speedMetersPerSecond"] == initial["speedMetersPerSecond"] == 1
    assert all(game.metrics["surfaceVisible"].values()), game.metrics


if __name__ == "__main__":
    if not __debug__ or sys.platform != "darwin":
        raise SystemExit("Use macOS Python without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / ".out/app/derivean")
    binary = parser.parse_args().binary.resolve(strict=True)
    output = Path(tempfile.mkdtemp(prefix="flight-", dir=ROOT / ".out"))
    print(output, flush=True)
    with tempfile.TemporaryDirectory(dir=output) as home:
        profile = Archives(Path(home) / "flight")
        with observe(binary, output / "visit", window=True, environment=profile.environment) as desktop:
            visit(desktop)
        print("Window ascent and descent passed", desktop.metrics, flush=True)
