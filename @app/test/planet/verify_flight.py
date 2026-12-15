"""Exercise the production flight camera and compare continuation with an unvisited run on macOS."""

import hashlib
import math
import sys
import tempfile
import time
from argparse import ArgumentParser
from pathlib import Path

from boundaries import advance, origin, sample, start, wait_for
from flight_poles import check_poles
from flight_window import capture, check_fullscreen, check_stale, observe_distance
from restart_archives import Archives
from restart_storage import load, save
from session import observe
from voxel_archives import compare, physical_bytes

ROOT = Path(__file__).resolve().parents[3]
SETTINGS = dict(seed=42, refinement=1, count=16, target=5)
CENTER = [0.5, 0.5]


def archive(game, archives, name, state):
    archives.slots[name] = "flight-" + name
    save(game, archives.slots[name], state)
    payload = physical_bytes(archives.path(name).read_bytes(), state["runIdentity"])
    game.record(checkpoint=name, physicalArchiveSha256=hashlib.sha256(payload).hexdigest())
    return payload


def ready(game, boundary):
    deadline = time.monotonic() + 60
    while time.monotonic() < deadline:
        state = game.call("game_get_state")
        assert sample(state) == sample(boundary), state
        local = state["localTerrain"]
        assert local["phase"] != "failed", local
        if local["phase"] == "ready":
            assert (local["runIdentity"], local["revision"]) == (state["runIdentity"], state["revision"]), local
            if not state["headless"] and state.get("presented", {}).get("localTerrain") != local:
                time.sleep(0.01)
                continue
            return local["camera"]
        time.sleep(0.01)
    raise TimeoutError(("flight publication", local))


def check_screen(game, camera):
    area = camera["viewport"]
    width, height = area["width"], area["height"]
    for column, row in ((width // 2, height // 2), (0, 0), (width - 1, height - 1)):
        screen = [(column + 0.5) / width, (row + 0.5) / height]
        result = game.call("game_query_local", screen=screen)
        assert result["localTerrain"]["camera"] == camera, result
        direction = result["ray"]["direction"]
        focal = height / (2 * camera["tangentHalfVertical"])
        depth = math.fsum(a * b for a, b in zip(camera["forward"], direction))
        right = math.fsum(a * b for a, b in zip(camera["right"], direction))
        up = math.fsum(a * b for a, b in zip(camera["up"], direction))
        pixel = [width / 2 + focal * right / depth, height / 2 - focal * up / depth]
        assert math.dist(pixel, [column + 0.5, row + 0.5]) <= 1e-8, (pixel, column, row)
    central = game.call("game_query_local")
    assert math.dist(central["ray"]["direction"], camera["forward"]) < 1e-14, central
    return central


def orbit(game, state, center, initial, render):
    # Start on the +X meridian, face north, climb clear of the actual geometry and cross both Z poles.
    pitch = math.asin(math.fsum(a * b for a, b in zip(initial["forward"], initial["outward"])))
    game.call("game_set_local_view", lookRadians=[0, -pitch])
    if render:
        capture(game, "horizon", ready(game, state), horizon=True)
    game.call("game_set_local_view", lookRadians=[0, -math.pi / 2])
    game.call("game_set_local_view", flySeconds=[0, 0, 8])
    above = ready(game, state)
    if render:
        observe_distance(game, "above", above)
    game.call("game_set_local_view", speedDoublings=20)
    game.call("game_set_local_view", flySeconds=[0, 0, 8 - 8 / 2**20])
    high = ready(game, state)
    distant = check_screen(game, high)
    assert distant["matter"]["status"] == "hit" and "regions" not in distant["localTerrain"], distant
    for field in ("selection", "collision", "support"):
        assert distant[field]["status"] == "unavailable", (field, distant)
    game.reject("game_set_local_view", screen=CENTER)
    if render:
        observe_distance(game, "orbital", high)
    game.call("game_set_local_view", lookRadians=[0, math.pi / 2])
    start_view = ready(game, state)
    radius = math.dist(start_view["eyeMeters"], center)
    speed = start_view["speedMetersPerSecond"]
    assert speed == 2**20, start_view
    origins = set()
    positions, directions = [], []
    for step in range(1, 9):
        angle = step * math.pi / 4
        game.call("game_set_local_view", flySeconds=[radius * math.pi / (4 * speed), 0, 0])
        view = ready(game, state)
        origins.add(tuple(view["originMeters"]))
        axes = list(zip(start_view["outward"], start_view["forward"]))
        point = [base + radius * (a * math.cos(angle) + b * math.sin(angle)) for base, (a, b) in zip(center, axes)]
        direction = [b * math.cos(angle) - a * math.sin(angle) for a, b in axes]
        positions.append(math.dist(view["eyeMeters"], point))
        directions.append(math.dist(view["forward"], direction))
        if step in (2, 6):
            assert abs(view["outward"][2]) > 0.999999, view
        check_screen(game, view)
    assert len(origins) == 8 and max(positions) < 1e-5 and max(directions) < 1e-12, (origins, positions, directions)
    game.record(maximumPositionErrorMeters=max(positions), maximumDirectionError=max(directions), origins=len(origins))
    game.call("game_set_local_view", flySeconds=[0, 0, -8])
    game.call("game_set_local_view", speedDoublings=-20)
    game.call("game_set_local_view", lookRadians=[0, pitch])
    returned = ready(game, state)
    assert math.dist(returned["eyeMeters"], initial["eyeMeters"]) < 1e-5, returned
    return returned


def visit(game, state, render, fullscreen, poles):
    game.reject("game_set_local_view", flight=True)
    globe = game.call("game_set_view", longitudeRadians=0, latitudeRadians=0, screen=CENTER, daylight=False)
    site = game.call("game_query", screen=CENTER)["reading"]
    assert site["occupied"] and site["depthMeters"] == 0, site
    game.call("game_set_local_view", enabled=True)
    previous = ready(game, state)
    assert "metersPerPixel" in previous, previous
    if render:
        game.capture("orthographic")
    game.call("game_set_local_view", enabled=False)
    game.call("game_set_local_view", flight=True)
    initial = ready(game, state)
    assert initial["projection"] == "perspective" and initial["speedMetersPerSecond"] == 1, initial
    central = check_screen(game, initial)
    assert central["matter"]["status"] == central["selection"]["status"] == "hit", central
    assert central["nativeRayMaximumDistanceMeters"] < central["ray"]["maximumDistanceMeters"]
    selected = game.call("game_set_local_view", screen=CENTER)["localTerrain"]["selection"]
    assert selected["voxelCoordinates"] == central["selection"]["voxelCoordinates"], (selected, central)
    assert math.dist(central["matter"]["positionMeters"], site["positionMeters"]) < 1e-7, central
    if render:
        assert ready(game, state) == initial
        capture(game, "entry", initial)
    for invalid in ({"lookRadians": [1]}, {"flySeconds": [0, 0, 0]}, {"speedDoublings": False},
                    {"flight": True, "enabled": False}, {"panMeters": [1, 1]}):
        game.reject("game_set_local_view", **invalid)
    game.call("game_set_local_view", flySeconds=[0.125, 0, 0])
    close = ready(game, state)
    assert abs(math.dist(initial["eyeMeters"], close["eyeMeters"]) - 0.125) < 1e-8, close
    if render:
        capture(game, "descent", close)
    returned = orbit(game, state, site["centerOfMassMeters"], close, render)
    if render:
        capture(game, "return", returned)
    if fullscreen:
        check_fullscreen(game, returned, check_screen)
    restored = game.call("game_set_local_view", flight=False)
    assert restored["view"] == globe["view"] and "localTerrain" not in restored, restored
    cut = game.call("game_set_view", section=True, sectionAngleRadians=0.3)
    game.call("game_set_local_view", flight=True)
    ready(game, state)
    assert game.call("game_set_local_view", flight=False)["view"] == cut["view"]
    if poles:
        check_poles(game, state, render, ready, check_screen)
    game.call("game_set_local_view", flight=True)
    ready(game, state)


def check_loaded_flight(game, restored, render):
    game.reject("game_set_local_view", flySeconds=[0, 0, 1])
    game.call("game_set_view", longitudeRadians=0, latitudeRadians=0, screen=CENTER, daylight=False)
    game.call("game_set_local_view", flight=True)
    view = ready(game, restored)
    assert view["speedMetersPerSecond"] == 1
    game.call("game_set_local_view", lookRadians=[0, -math.pi / 2])
    game.call("game_set_local_view", flySeconds=[0, 0, 8])
    high = ready(game, restored)
    assert abs(math.dist(view["eyeMeters"], high["eyeMeters"]) - 8) < 1e-8, (view, high)
    if render:
        observe_distance(game, "loaded-above", high)
    game.call("game_set_local_view", flySeconds=[0, 0, -8])
    game.call("game_set_local_view", lookRadians=[0, view["pitchRadians"] + math.pi / 2])
    returned = ready(game, restored)
    assert math.dist(view["eyeMeters"], returned["eyeMeters"]) < 1e-8, (view, returned)
    assert math.dist(view["forward"], returned["forward"]) < 1e-14, (view, returned)
    check_screen(game, returned)
    if render:
        capture(game, "loaded-return", returned)


def check_running_flight(game):
    # A short jump can complete between two socket calls. Use the resting control from controls.running.
    maximum = 2**64 - 1
    replaced = start(game, seed=maximum, refinement=0, count=maximum, target=0, mixing_amplitude=0)
    assert "localTerrain" not in replaced and "positionMeters" not in replaced["view"]
    game.call("game_set_view", screen=CENTER)
    game.call("game_set_local_view", flight=True)
    before = ready(game, replaced)
    running = game.call("game_run_to", targetStep=str(maximum - 1))
    turned = game.call("game_set_local_view", lookRadians=[0.1, 0.1])
    moved = game.call("game_set_local_view", flySeconds=[0, 0, 0.125])
    assert running["phase"] == turned["phase"] == moved["phase"] == "running", (running, turned, moved)
    check_stale(game, replaced["headless"])
    stopped = wait_for(game, game.call("game_pause"))
    final = ready(game, stopped)
    assert stopped["revision"] != replaced["revision"] and final["forward"] != before["forward"], stopped
    assert abs(math.dist(before["eyeMeters"], final["eyeMeters"]) - 0.125) < 1e-8, (before, final)
    game.record(turnPhase=turned["phase"], turnRevision=turned["revision"], finalRevision=stopped["revision"])


def verify(binary, directory, settings, render, window, fullscreen, poles):
    with tempfile.TemporaryDirectory(dir=directory) as home:
        archives = Archives(Path(home) / "flight")
        with observe(binary, directory / "control", render=False, environment=archives.environment) as control:
            state = start(control, **settings)
            before = archive(control, archives, "control", state)
            after = archive(control, archives, "control-next", advance(control, state, 1))
        with observe(binary, directory / "visit", render=render, window=window, environment=archives.environment) as game:
            state = start(game, **settings)
            visit(game, state, render, fullscreen, poles)
            compare("flight", before, archive(game, archives, "visited", state))
            advancing = game.call("game_advance", steps=1, **origin(state))
            game.call("game_set_local_view", lookRadians=[0.25, 0.1])
            later = wait_for(game, advancing)
            assert later["revision"] != state["revision"]
            ready(game, later)
            compare("continuation", after, archive(game, archives, "visited-next", later))
            restored, _ = load(game, archives.slots["visited"], state)
            check_loaded_flight(game, restored, render)
            check_running_flight(game)
        if render:
            assert all(game.metrics["surfaceVisible"].values()), ("Missing committed terrain", game.metrics)
        print("Flight and continuation passed", game.metrics, flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.platform != "darwin":
        raise SystemExit("Use macOS Python without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / ".out/app/derivean")
    parser.add_argument("--window", action="store_true")
    parser.add_argument("--render", action="store_true")
    parser.add_argument("--fullscreen", action="store_true", help="Also test a native window fullscreen and back")
    parser.add_argument("--poles", action="store_true", help="Also cross both poles with native voxel coverage")
    options = parser.parse_args()
    output = Path(tempfile.mkdtemp(prefix="flight-", dir=ROOT / ".out"))
    print(output, flush=True)
    window = options.window or options.fullscreen
    verify(options.binary.resolve(strict=True), output, SETTINGS, options.render or window, window,
           options.fullscreen, options.poles)
