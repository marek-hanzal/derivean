"""Verify perspective pixels and switch only the private observation window on macOS."""

import math
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

from voxel_observation import BACKGROUND_COLOR, night_pixels


def set_fullscreen(game, enabled):
    # The observer discovered this exact process on its own socket. Never act on the frontmost window.
    script = """
    import ApplicationServices
    import Foundation

    func checked(_ result: AXError) {
        guard result == .success else { print("Accessibility error", result.rawValue); exit(1) }
    }
    guard AXIsProcessTrusted() else { print("Fullscreen needs Accessibility access"); exit(1) }
    let application = AXUIElementCreateApplication(%d)
    var value: CFTypeRef?
    checked(AXUIElementCopyAttributeValue(application, kAXMainWindowAttribute as CFString, &value))
    let window = value as! AXUIElement
    let attribute = "AXFullScreen" as CFString
    let wanted = %s
    checked(AXUIElementSetAttributeValue(window, attribute, wanted ? kCFBooleanTrue : kCFBooleanFalse))
    for _ in 0..<50 {
        Thread.sleep(forTimeInterval: 0.1)
        checked(AXUIElementCopyAttributeValue(window, attribute, &value))
        if (value as? Bool) == wanted { exit(0) }
    }
    print("Fullscreen transition timed out")
    exit(1)
    """ % (game.metrics["processIdentifier"], "true" if enabled else "false")
    subprocess.run(["/usr/bin/swift", "-"], input=script, text=True, check=True, timeout=30)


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


def check_stale(game, headless):
    deadline = time.monotonic() + 5
    while time.monotonic() < deadline:
        reply = game.call("game_query_local")
        local = reply["localTerrain"]
        assert reply["phase"] == "running", reply
        if local["phase"] != "stale" or local["revision"] == local["requestedRevision"]:
            time.sleep(0.01)
            continue
        assert int(local["revision"]) < int(local["requestedRevision"]), reply
        assert local["runIdentity"] == reply["runIdentity"] and local["revision"] == reply["revision"], reply
        assert headless or int(reply["frameNumber"]) > 0, reply
        assert math.dist(local["camera"]["forward"], reply["ray"]["direction"]) < 1e-14, reply
        assert int(reply["step"]) + 1 == int(reply["revision"]), reply
        game.record(staleRevision=reply["revision"], requestedRevision=local["requestedRevision"],
                    frameNumber=reply.get("frameNumber"), elapsedSeconds=reply["elapsedSeconds"])
        return
    raise TimeoutError(("No retained image during the active run", reply))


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


def transition(game, initial, enabled):
    # Read submitted images, never a requested camera that is still waiting for its coverage.
    label = "expand" if enabled else "shrink"
    with ThreadPoolExecutor(max_workers=1) as tasks:
        change = tasks.submit(set_fullscreen, game, enabled)
        count = 0
        while not change.done():
            try:
                frame, color, _ = game.capture(f"{label}-{count}")
            except AssertionError as failure:
                if "No complete image available." not in str(failure):
                    raise
                time.sleep(0.01)
                continue
            local = frame["localTerrain"]
            view = local["camera"]
            area = frame["viewport"]
            assert view["viewport"] == area and local["phase"] in ("ready", "stale"), frame
            for key in ("eyeMeters", "forward", "up", "right", "outward", "speedMetersPerSecond"):
                assert view[key] == initial[key], (key, view, initial)
            pixel = color(area["x"] + area["width"] // 2, area["y"] + area["height"] // 2)
            assert pixel != BACKGROUND_COLOR, (label, frame, pixel)
            game.record(transition=label, centerColor=pixel, frame=frame["frameNumber"], viewport=area)
            count += 1
        change.result()
    game.record(fullscreen=enabled, sampledFrames=count)


def check_fullscreen(game, initial, check_screen):
    try:
        transition(game, initial, True)
        expanded = resized(game, initial, True)
        check_screen(game, expanded)
        capture(game, "fullscreen", expanded)
    finally:
        transition(game, initial, False)
    restored = resized(game, initial, False)
    check_screen(game, restored)
    capture(game, "restored", restored)


def observe_distance(game, name, camera):
    frame, color, _ = game.capture(name)
    local = frame["localTerrain"]
    area = frame["viewport"]
    assert camera == local["camera"] and area == camera["viewport"], frame
    column, row = area["width"] // 2, area["height"] // 2
    screen = [(column + 0.5) / area["width"], (row + 0.5) / area["height"]]
    probe = game.call("game_query_local", screen=screen)
    assert probe["localTerrain"]["camera"] == camera and probe["matter"]["status"] == "hit", probe
    # Compare the central half of the 3D viewport with the empty target colour, away from the interface.
    colors = [color(area["x"] + column, area["y"] + row)
              for column in range(area["width"] // 4, area["width"] * 3 // 4, 8)
              for row in range(area["height"] // 4, area["height"] * 3 // 4, 8)]
    visible = sum(pixel != BACKGROUND_COLOR for pixel in colors)
    pixel = color(area["x"] + column, area["y"] + row)
    game.metrics.setdefault("surfaceVisible", {})[name] = pixel != BACKGROUND_COLOR
    game.record(capture=name, centerColor=pixel, matterDistanceMeters=probe["matter"]["distanceMeters"],
                visibleSamples=visible, samples=len(colors), frameMilliseconds=local["frameMilliseconds"])
    print(name, "surface distance", probe["matter"]["distanceMeters"], "m, covered", visible, "/", len(colors), flush=True)
