"""Restart the same snapshot with a different cache limit and compare independent continuations."""

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

from mcp_client import discover, open_game
from verify_planet_material_mcp import (CORE_DEPTH_METERS, PARTIAL_MELT_DEPTH_METERS, RADIUS_METERS, SHELL_DEPTH_METERS,
                                        verify_volume_profiles)

SITES = (dict(cellIndex=2681, depthMeters=750),
         dict(latitudeDegrees=13, longitudeDegrees=45, depthMeters=0, voxelEdgeMeters=0.25,
              voxelYawDegrees=13, voxelPitchDegrees=-21, voxelRollDegrees=40),
         dict(latitudeDegrees=13, longitudeDegrees=45, depthMeters=750, horizontalRefinements=3, depthRefinements=2),
         dict(cellIndex=2681, depthMeters=-RADIUS_METERS / 4),
         dict(cellIndex=2681, depthMeters=-0.125),
         dict(cellIndex=2681, depthMeters=0),
         dict(cellIndex=2681, depthMeters=0.125),
         dict(cellIndex=2681, depthMeters=PARTIAL_MELT_DEPTH_METERS),
         dict(cellIndex=2681, depthMeters=SHELL_DEPTH_METERS),
         dict(cellIndex=2681, depthMeters=2_000_000),
         dict(cellIndex=2681, depthMeters=CORE_DEPTH_METERS - 0.125),
         dict(cellIndex=2681, depthMeters=CORE_DEPTH_METERS),
         # Consecutive binary64 radii on either side of the projection allowance at the core.
         dict(cellIndex=2681, depthMeters=CORE_DEPTH_METERS + 28e-9),
         dict(cellIndex=2681, depthMeters=CORE_DEPTH_METERS + 28.4e-9),
         dict(cellIndex=2681, depthMeters=CORE_DEPTH_METERS + 0.125),
         dict(cellIndex=2681, depthMeters=RADIUS_METERS))


def identify(state):
    return {name: state[name] for name in ("worldRunIdentifier", "snapshotRevision")}


def compare(first, second):
    for name in ("seed", "elapsedClock", "targetClock", "acceptedTicks", "completedTicks", "snapshotRevision",
                 "generationProgressFraction", "phase", "calendar", "planetRadiusMeters", "outerRadiusMeters",
                 "solarEnergyIntervalSeconds", "sun", "probedCell"):
        assert first[name] == second[name], name
    # The globe camera can differ after a cold start.
    assert first["moon"]["earthCenteredPositionMeters"] == second["moon"]["earthCenteredPositionMeters"]


def save(client, state):
    assert state["checkpoint"]["canSave"]
    identity = identify(state)
    for field in identity:
        client.call("game_save_checkpoint", {**identity, field: identity[field] + 1}, expect_error=True)
    result = client.call("game_save_checkpoint", identity)
    deadline = time.monotonic() + 60
    while result["checkpoint"]["writing"]:
        assert time.monotonic() < deadline
        time.sleep(0.01)
        result = client.call("game_get_state")
    checkpoint = result["checkpoint"]
    assert not checkpoint["error"] and identify(checkpoint) == identity, checkpoint
    previous = state["checkpoint"]
    assert checkpoint["memoryOnlyBlocks"] == 0
    assert checkpoint["storedBlocks"] == previous["memoryOnlyBlocks"] + previous["storedBlocks"]
    assert 0 < checkpoint["cachedBlocks"] <= checkpoint["residentLimit"] < checkpoint["storedBlocks"]
    compare(state, result)


def probe(client, site):
    volume = client.call("game_get_planet_cell", site)["volume"]
    verify_volume_profiles(volume, site["depthMeters"])
    return volume


def verify_read_failure(client, path, state):
    # Corrupt only the private test file. Restore the same inode so the pinned reader can retry.
    backup = path.with_suffix(".backup")
    shutil.copyfile(path, backup)
    try:
        with path.open("r+b") as checkpoint:
            checkpoint.truncate(1024)
        depth = CORE_DEPTH_METERS + 0.125
        client.call("game_get_planet_cell", {"cellIndex": 0, "depthMeters": depth}, expect_error=True)
        client.call("game_set_view", {"layer": "density", "depthMeters": depth}, expect_error=True)
        current = client.call("game_get_state")
        assert current["probeError"] and "probedCell" not in current
        assert identify(current) == identify(state) and current["elapsedClock"] == state["elapsedClock"]
        assert current["view"] == state["view"] and current["checkpoint"]["memoryOnlyBlocks"] == 0
    finally:
        shutil.copyfile(backup, path)
        backup.unlink()
    compare(state, client.call("game_get_state"))
    probe(client, {"cellIndex": 0, "depthMeters": depth})


def verify_restart(binary, path, seed, duration):
    with open_game(binary, "--generation-inspector", "--seed", seed, "--save-checkpoint", path,
                   "--resident-blocks", "6") as client:
        assert "game_save_checkpoint" in discover(client)
        halfway = client.step(duration)
        assert halfway["seed"] == seed
        readings = [probe(client, site) for site in SITES]
        save(client, halfway)
        assert [probe(client, site) for site in SITES] == readings
        expected = client.step(duration)
        assert [probe(client, site) for site in SITES] == readings

    with open_game(binary, "--generation-inspector", "--load-checkpoint", path, "--resident-blocks", "1",
                   "--save-checkpoint", path) as restored:
        discover(restored)
        state = restored.call("game_get_state")
        compare(halfway, state)
        assert not state["running"] and state["checkpoint"]["residentLimit"] == 1
        for site, reading in reversed(list(zip(SITES, readings, strict=True))):
            assert probe(restored, site) == reading
        for layer, depth in (("gravity", -RADIUS_METERS / 4), ("gravity", 0), ("density", 0.125),
                             ("energy-deviation", 750), ("temperature", 750), ("melt-fraction", PARTIAL_MELT_DEPTH_METERS),
                             ("pressure", SHELL_DEPTH_METERS), ("gravity", CORE_DEPTH_METERS),
                             ("temperature", CORE_DEPTH_METERS), ("melt-fraction", CORE_DEPTH_METERS + 0.125),
                             ("density", CORE_DEPTH_METERS + 0.125), ("pressure", RADIUS_METERS)):
            restored.call("game_set_view", {"layer": layer, "depthMeters": depth})
            current = restored.call("game_get_state")
            assert identify(current) == identify(state) and current["elapsedClock"] == state["elapsedClock"]
            sample = current["probedCell"]
            assert current["view"]["layer"] == layer
            cell = restored.call("game_get_planet_cell", {"cellIndex": sample["gridCellIndex"]})
            assert identify(cell) == identify(state) and cell["observedClock"] == state["elapsedClock"]
            verify_volume_profiles(cell["volume"], depth, sample)
        restored.call("game_set_view", state["view"])
        cache = restored.call("game_get_state")["checkpoint"]
        assert cache["cachedBlocks"] == 1 and cache["blockReads"] > state["checkpoint"]["blockReads"]
        assert cache["evictions"] > state["checkpoint"]["evictions"]
        actual = restored.step(duration)
        compare(expected, actual)
        save(restored, actual)
        save(restored, restored.call("game_get_state"))

    with open_game(binary, "--load-checkpoint", path, "--generation-inspector", "--resident-blocks", "1") as reopened:
        discover(reopened)
        state = reopened.call("game_get_state")
        compare(expected, state)
        assert [probe(reopened, site) for site in SITES] == readings
        assert not state["checkpoint"]["canSave"]
        reopened.call("game_save_checkpoint", identify(state), expect_error=True)

        if sys.platform != "win32":  # Windows prevents writes to an open checkpoint.
            verify_read_failure(reopened, path, state)

    # Truncate just the footer after closing the reader, without buffering a planet in Python.
    with path.open("r+b") as checkpoint:
        checkpoint.truncate(path.stat().st_size - 1)
    failure = subprocess.run([binary, "--mcp", "--headless", "--load-checkpoint", path],
                             capture_output=True, timeout=60)
    assert failure.returncode == 1 and b"checkpoint" in failure.stderr.lower(), failure
    print(f"Seed {seed}, save at {duration} s, cold restart and continuation to {2 * duration} s agree")


def verify_checkpoints(binary, *, generation=False):
    with tempfile.TemporaryDirectory(dir=Path(binary).resolve().parent) as directory:
        path = Path(directory) / "planet.world"
        verify_restart(binary, path, "47", 2)
        if generation:
            verify_restart(binary, path, "42", 4_568_000_000 * 31_557_600 // 2)


if __name__ == "__main__":
    verify_checkpoints(sys.argv[1])
