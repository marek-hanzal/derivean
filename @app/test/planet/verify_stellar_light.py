"""Measure the stellar source in production captures and compare a matching no-display history on macOS."""

import argparse
import json
import math
import statistics
import subprocess
import time
from pathlib import Path

from boundaries import advance, sample, start
from restart_archives import Archives
from restart_storage import load
from session import observe
from voxel_archives import compare, retain
from voxel_route import CENTER, leave, pixel, ready_frame
from voxel_sites import capture_projection

# Independent Cartesian reference at 5/16. See @engine/test/planetary-light/ReferenceLight.cpp.
DIRECTION = (0.03790083149418011, -0.9312261432627316, 0.36246571848392556)
FLUX = 1015.0211987620887
LONGITUDE = math.atan2(DIRECTION[1], DIRECTION[0])
LATITUDE = math.asin(DIRECTION[2])


def fullscreen(game):
    # The game exposes no window mode over MCP. Only address the native window owned by this private child.
    identifier = game.metrics["processIdentifier"]
    command = f'''tell application "System Events"
        tell first process whose unix id is {identifier}
            set value of attribute "AXFullScreen" of first window to true
        end tell
    end tell'''
    subprocess.run(["/usr/bin/osascript", "-e", command], check=True, timeout=12)
    time.sleep(1.5)
    frame, _, _ = game.capture("fullscreen")
    assert game.metrics["dimensions"] != [frame["width"], frame["height"]], frame
    game.metrics["dimensions"] = [frame["width"], frame["height"]]


def globe(game, label, longitude, latitude, daylight):
    state = game.call("game_set_view", latitudeRadians=latitude, longitudeRadians=longitude,
                      daylight=daylight, zoom=1, section=False, inspectorVisible=False, screen=CENTER)
    projection = capture_projection(game, state, label, None)
    return state, projection["centralColors"][0]


def check_route(game, state, label, baseline):
    result = {}
    for site, longitude, latitude in (("lit", LONGITUDE, LATITUDE), ("night", LONGITUDE + math.pi, -LATITUDE),
                                      ("north", 0, math.pi / 2)):
        name = f"{label}-{site}"
        _, unlit = globe(game, name + "-emission", longitude, latitude, False)
        globe_state, lit = globe(game, name, longitude, latitude, True)
        assert sample(globe_state) == sample(state)
        entry = ready_frame(game, globe_state, name + "-local", None, {"enabled": True})
        if not baseline:
            assert math.dist(DIRECTION, entry["towardLight"]) <= 2e-12, entry
            assert abs(FLUX - entry["irradianceWattsPerSquareMeter"]) <= 5e-10, entry
        dark = ready_frame(game, globe_state, name + "-diagnostic", None, {"daylight": False})
        assert dark["irradianceWattsPerSquareMeter"] == 0
        if not baseline and site == "night":
            assert lit == unlit and entry["centralColor"] == dark["centralColor"], (lit, unlit, entry, dark)
        leave(game, globe_state, name, None)
        result[site] = {"globe": lit, "globeEmission": unlit, "voxel": entry["centralColor"],
                        "voxelEmission": dark["centralColor"], "positionMeters": entry["focusMeters"],
                        "direction": entry["towardLight"], "flux": entry["irradianceWattsPerSquareMeter"]}
    return result


def observe_star(game, label):
    # At zoom 1, an observer 33 degrees from anti-stellar sees the star off the limb.
    longitude = LONGITUDE + math.pi + math.radians(33)
    state, _ = globe(game, label + "-limb", longitude, -LATITUDE, True)
    frame, color, _ = game.capture(label + "-disc")
    camera = (math.cos(longitude) * math.cos(LATITUDE), math.sin(longitude) * math.cos(LATITUDE), -math.sin(LATITUDE))
    right = (-math.sin(longitude), math.cos(longitude), 0)
    up = (math.cos(longitude) * math.sin(LATITUDE), math.sin(longitude) * math.sin(LATITUDE), math.cos(LATITUDE))
    def component(axis):
        return math.fsum(first * second for first, second in zip(axis, DIRECTION))
    viewport = frame["viewport"]
    width, height = viewport["width"], viewport["height"]
    focal_pixels = min(width, height) / 1.1
    point = (0.5 - component(right) * focal_pixels / (component(camera) * width),
             0.5 + component(up) * focal_pixels / (component(camera) * height))
    assert all(0 < value < 1 for value in point), point
    assert pixel(frame, color, point) == (255, 255, 255), point
    assert sample(state) == sample(frame)
    game.metrics[label + "-projectedStar"] = point


def run(arguments):
    root = arguments.output.resolve()
    root.mkdir(parents=True)
    archives = Archives(root / "home")
    settings = {"environment": archives.environment}
    binary = arguments.binary.resolve()
    with observe(binary, root / "display", window=not arguments.headless, **settings) as game:
        state = start(game, count=16, target=5)
        before = retain(game, archives, "before", state)
        frame, _, _ = game.capture("initial")
        game.metrics["dimensions"] = [frame["width"], frame["height"]]
        for label in (("window", "fullscreen") if arguments.fullscreen else ("default",)):
            if label == "fullscreen":
                fullscreen(game)
            result = check_route(game, state, label, arguments.baseline)
            if not arguments.baseline:
                observe_star(game, label)
            game.metrics[label] = result
            print(label, game.metrics["dimensions"], json.dumps(result), flush=True)
        compare("visit", before, retain(game, archives, "after", state))
        later = advance(game, state, 1)
        continuation = retain(game, archives, "continuation", later)
        restored, _ = load(game, archives.slots["before"], state)
        compare("restore", before, retain(game, archives, "restored", restored))
        if not arguments.baseline:
            observe_star(game, "restored")
        compare("restart", continuation, retain(game, archives, "replayed", advance(game, restored, 1)))
    with observe(binary, root / "control", render=False, **settings) as control:
        initial = start(control, count=16, target=2)
        paused = advance(control, initial, 3)
        compare("no-display", before, retain(control, archives, "control", paused))
        compare("no-display continuation", continuation, retain(control, archives, "next", advance(control, paused, 1)))
    times = [entry["frameMilliseconds"] for entry in game.metrics["localRoute"].values()]
    print("local frame milliseconds", statistics.median(times), "peak bytes", game.metrics["peakResidentBytes"],
          control.metrics["peakResidentBytes"])
    (root / "metrics.json").write_text(json.dumps({"display": game.metrics, "control": control.metrics}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--baseline", action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--fullscreen", action="store_true")
    mode.add_argument("--headless", action="store_true")
    run(parser.parse_args())
