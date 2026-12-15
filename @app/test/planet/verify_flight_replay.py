"""Replay two S10 flights against an unvisited headless game on Windows."""

import hashlib
import os
import platform
import secrets
import sys
import tempfile
import time
from argparse import ArgumentParser
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

from boundaries import advance, sample, start
from diagnostic_archives import archived_points, inventory
from flight_replay_site import SITES, capture, check_saved_sites, visit
from restart_storage import STORAGE_TOOLS, load, save
from restart_views import match
from session import Session, connected, discover, game_process, invoke
from verify_restart import write_report
from voxel_archives import compare, read_saved

TOOLS = {*STORAGE_TOOLS, "game_get_state", "game_start_planet", "game_advance", "game_set_view", "game_query",
         "game_set_local_view", "game_query_local", "game_screenshot"}


@contextmanager
def observe(binary, directory, *, render=True):
    directory.mkdir()
    started = time.monotonic()
    environment = os.environ if render else dict(os.environ, SDL_VIDEO_DRIVER="invalid", SDL_GPU_DRIVER="invalid")
    with game_process(binary, environment=environment) as (process, endpoint), connected(endpoint) as client:
        instances = invoke({"name": "game_instances"})["structuredContent"]["instances"]
        assert {"instance": endpoint.parent.name, "pid": process.pid} in instances
        assert len(str(endpoint).encode("utf-8")) < 107, endpoint
        tools = discover(client)
        assert not TOOLS - tools.keys(), tools.keys()
        game = Session(client, endpoint, directory, started, False)
        game.record(instance=endpoint.parent.name, processIdentifier=process.pid, rendering=render)
        if render:
            frame, _ = capture(game, "startup")
            assert not frame.get("worldAvailable"), frame
        state = game.call("game_get_state")
        assert state["headless"] and not state["worldAvailable"], state
        yield game


@contextmanager
def private_slots():
    # SDL obtains its real roaming directory independently of the MCP socket root.
    storage = Path(os.environ["APPDATA"]) / "Marek Hanzal" / "DeRivean" / "mcp-planets"
    prefix = "s10h-" + secrets.token_hex(6)
    owned = []

    def reserve(label):
        slot = f"{prefix}-{label}"
        path = storage / f"slot-{slot}.drvplanet"
        lock = Path(str(path) + ".write-lock")
        assert len(slot) <= 32 and not any(os.path.lexists(item) for item in (path, lock)), path
        owned.extend((path, lock))
        return slot, path

    try:
        yield reserve
    finally:
        for path in owned:
            path.unlink(missing_ok=True)


def checkpoint(game, reserve, state, expected, visits=None):
    step = int(state["step"])
    assert state["phase"] == "paused" and state["targetStep"] == state["step"], state
    label = f"{game.directory.name}-{state['elapsedSeconds']}"
    slot, path = reserve(label)
    timing = save(game, slot, state)
    payload = read_saved(game, path, label, state, timing)
    raw = path.read_bytes()
    assert inventory(raw)["elapsedSeconds"] == state["elapsedSeconds"], label
    (game.directory / f"{state['elapsedSeconds']}.drvplanet").write_bytes(raw)
    if step in expected:
        compare(label, expected[step], payload)
    else:
        expected[step] = payload
    if visits:
        check_saved_sites(list(archived_points(raw)), visits)
        write_report(game.directory, f"{state['elapsedSeconds']}.json", {"sample": sample(state), "visits": visits})
    print(game.directory, state["elapsedSeconds"], "s", hashlib.sha256(payload).hexdigest(), flush=True)
    return slot


def verify(binary, directory, seed, reserve):
    settings = dict(seed=seed, refinement=0, mixing_amplitude=0.01)
    expected = {}
    with observe(binary, directory / "control", render=False) as game:
        zero = start(game, **settings)
        checkpoint(game, reserve, zero, expected)
        five = advance(game, zero, 5)
        checkpoint(game, reserve, five, expected)
        checkpoint(game, reserve, advance(game, five, 1), expected)

    reference = {}
    for route, sites in (("forward", tuple(SITES)), ("reverse", tuple(reversed(SITES)))):
        with observe(binary, directory / route) as game:
            state = start(game, **settings)
            for step in range(6):
                if step:
                    state = advance(game, state, 1)
                if step not in (0, 1, 5):
                    continue
                initial = reference.get(0, {}) if step else {}
                visits = {name: visit(game, state, name, initial.get(name)) for name in sites}
                slot = checkpoint(game, reserve, state, expected, visits)
                if route == "forward":
                    reference[step] = visits
                else:
                    match(f"{route}/{step}", visits, reference[step])
            if route == "forward":
                writer, saved = state, slot
            checkpoint(game, reserve, advance(game, state, 1), expected)

    with observe(binary, directory / "restored") as game:
        restored, _ = load(game, saved, writer)
        visits = {name: visit(game, restored, name, reference[0][name]) for name in SITES}
        checkpoint(game, reserve, restored, expected, visits)
        match("restored/5", visits, reference[5])
        checkpoint(game, reserve, advance(game, restored, 1), expected)
    return {step: hashlib.sha256(payload).hexdigest() for step, payload in expected.items()}


def main():
    if not __debug__ or sys.platform != "win32":
        raise SystemExit("Use Windows Python without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True, help="new directory for archives, observations and PNGs")
    parser.add_argument("--revision", required=True, help="source commit of the supplied game")
    options = parser.parse_args()
    binary = options.binary.resolve(strict=True)
    with binary.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    options.output.mkdir(parents=True)
    build = {"revision": options.revision, "gameSha256": digest, "platform": platform.platform()}
    write_report(options.output, "build.json", build)
    results = {}
    # Both the child and mcp_bridge discover sockets under this short, process-private directory.
    with tempfile.TemporaryDirectory(dir=Path.home(), prefix="s10h-") as root, patch.dict(os.environ, LOCALAPPDATA=root):
        for seed in (42, 43):
            directory = options.output / str(seed)
            directory.mkdir()
            with private_slots() as reserve:
                results[seed] = verify(binary, directory, seed, reserve)
    write_report(options.output, "results.json", {**build, "physicalArchiveSha256": results})


if __name__ == "__main__":
    main()
