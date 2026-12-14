"""Verify perspective pixels and switch only the private observation window on macOS."""

import math
import subprocess
import time

from voxel_observation import BACKGROUND_COLOR, night_pixels


def set_fullscreen(game, enabled):
    # The observer discovered this exact process on its own socket. Never act on the frontmost window.
    script = """
    ObjC.import('Foundation')
    ObjC.import('ApplicationServices')
    if (!$.AXIsProcessTrusted()) throw Error("Fullscreen verification needs Accessibility access")
    const application = $.AXUIElementCreateApplication(%d)
    const window = Ref()
    function checked(result) {
        if (result !== 0) throw Error("Window accessibility error " + result)
    }
    checked($.AXUIElementCopyAttributeValue(application, $("AXMainWindow"), window))
    const wanted = %s
    checked($.AXUIElementSetAttributeValue(window[0], $("AXFullScreen"), wanted ? $.kCFBooleanTrue : $.kCFBooleanFalse))
    const actual = Ref()
    const deadline = Date.now() + 5000
    do {
        $.NSThread.sleepForTimeInterval(0.1)
        checked($.AXUIElementCopyAttributeValue(window[0], $("AXFullScreen"), actual))
    } while (Boolean($.CFBooleanGetValue(actual[0])) !== wanted && Date.now() < deadline)
    if (Boolean($.CFBooleanGetValue(actual[0])) !== wanted) throw Error("Fullscreen transition timed out")
    """ % (game.metrics["processIdentifier"], "true" if enabled else "false")
    subprocess.run(["/usr/bin/osascript", "-l", "JavaScript", "-e", script], check=True, timeout=10)
    game.record(fullscreen=enabled)


def resized(game, original, fullscreen):
    deadline = time.monotonic() + 15
    while time.monotonic() < deadline:
        current = game.call("game_get_state")
        local = current.get("presented", {}).get("localTerrain")
        if local and local == current["localTerrain"] and local["phase"] == "ready":
            view = local["camera"]
            if (view["viewport"] != original["viewport"]) == fullscreen:
                assert {**view, "viewport": original["viewport"]} == original, view
                return view
        time.sleep(0.02)
    raise TimeoutError(("flight viewport", current))


def capture(game, name, camera, *, horizon=False):
    frame, color, _ = game.capture(name)
    local = frame["localTerrain"]
    assert camera == local["camera"] and frame["viewport"] == camera["viewport"], frame
    assert not local["daylight"] and local["frameMilliseconds"] > 0, local
    area = frame["viewport"]
    width, height = area["width"], area["height"]
    observations = []
    for fraction in (0.5, 0.1, 0.94) if horizon else (0.5,):
        column, row = width // 2, int(height * fraction)
        screen = [(column + 0.5) / width, (row + 0.5) / height]
        probe = game.call("game_query_local", screen=screen)
        assert probe["localTerrain"]["camera"] == camera and probe["revision"] == frame["revision"], probe
        if "frameNumber" in probe:
            assert probe["frameNumber"] == frame["frameNumber"], (probe, frame)
        if probe["selection"]["status"] == "hit":
            expected = night_pixels(probe["voxel"]["texture"], local["halfResponseWattsPerSquareMeterSteradian"])
        else:
            assert horizon and fraction <= 0.5, (name, probe)
            expected = BACKGROUND_COLOR
        pixel = color(area["x"] + column, area["y"] + row)
        assert math.dist(pixel, expected) <= math.sqrt(3), (name, pixel, expected, probe)
        observations.append({"screen": screen, "pixel": pixel, "expected": expected})
    if horizon:
        assert observations[1]["pixel"] == BACKGROUND_COLOR != observations[2]["pixel"], observations
    game.record(capture=name, pixels=observations, frameMilliseconds=local["frameMilliseconds"])


def check_fullscreen(game, initial, check_screen):
    try:
        set_fullscreen(game, True)
        expanded = resized(game, initial, True)
        check_screen(game, expanded)
        capture(game, "fullscreen", expanded)
    finally:
        set_fullscreen(game, False)
    restored = resized(game, initial, False)
    check_screen(game, restored)
    capture(game, "restored", restored)

def observe_distance(game, name, camera):
    frame, color, _ = game.capture(name)
    local = frame["localTerrain"]
    area = frame["viewport"]
    assert camera == local["camera"] and area == camera["viewport"], frame
    probe = game.call("game_query_local")
    assert probe["localTerrain"]["camera"] == camera and probe["matter"]["status"] == "hit", probe
    # Compare the central half of the 3D viewport with the empty target colour, away from the interface.
    colors = [color(area["x"] + column, area["y"] + row)
              for column in range(area["width"] // 4, area["width"] * 3 // 4, 8)
              for row in range(area["height"] // 4, area["height"] * 3 // 4, 8)]
    visible = sum(pixel != BACKGROUND_COLOR for pixel in colors)
    game.record(capture=name, matterDistanceMeters=probe["matter"]["distanceMeters"],
                visibleSamples=visible, samples=len(colors), frameMilliseconds=local["frameMilliseconds"])
    print(name, "surface distance", probe["matter"]["distanceMeters"], "m, covered", visible, "/", len(colors), flush=True)
