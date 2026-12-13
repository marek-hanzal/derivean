"""Restart the same snapshot with a different cache limit and compare independent continuations."""

from pathlib import Path
import subprocess
import sys
import tempfile
import time

from mcp_client import discover, open_game

SITES = (dict(cellIndex=2681, depthMeters=750),
         dict(latitudeDegrees=13, longitudeDegrees=45, depthMeters=0, voxelEdgeMeters=0.25,
              voxelYawDegrees=13, voxelPitchDegrees=-21, voxelRollDegrees=40))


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
    deadline = time.monotonic() + 15
    while result["checkpoint"]["writing"]:
        assert time.monotonic() < deadline
        time.sleep(0.01)
        result = client.call("game_get_state")
    checkpoint = result["checkpoint"]
    assert not checkpoint["error"] and identify(checkpoint) == identity, checkpoint
    # An unassigned world has geometry and a continuation, without any planes of stock.
    assert checkpoint["memoryOnlyBlocks"] == checkpoint["storedBlocks"] == checkpoint["cachedBlocks"] == 0
    compare(state, result)


def probe(client, site):
    volume = client.call("game_get_planet_cell", site)["volume"]
    assert volume["materialProfile"] == {"state": "unavailable"}
    return volume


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

    # Reject damage at load even when the file contains no material planes to read later.
    damaged = path.with_suffix(".truncated")
    damaged.write_bytes(path.read_bytes()[:-1])
    failure = subprocess.run([binary, "--mcp", "--headless", "--load-checkpoint", damaged],
                             capture_output=True, timeout=15)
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
