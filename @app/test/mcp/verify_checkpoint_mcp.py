"""Restart the real planet with a different cache limit and compare independent continuations."""

from pathlib import Path
import sys
import tempfile
import time

from mcp_client import discover, open_game
from verify_material_transfer_mcp import probe


def identify(state):
    return {name: state[name] for name in ("worldRunIdentifier", "snapshotRevision")}


def compare(first, second):
    for name in ("elapsedClock", "targetClock", "acceptedTicks", "completedTicks", "snapshotRevision",
                 "materialTransfers", "chemistry", "magmaOcean", "atmosphere", "liquidCore", "solarEnergyIntervalSeconds"):
        assert first[name] == second[name], name


def exchange(client, state, sites):
    client.call("game_transfer_material", dict(identify(state), durationSeconds=1e-10,
                                               transfer=dict(first=sites[0], second=sites[1])))
    result = client.await_step()
    assert result["status"] == "ready" and result["completedTicks"] == state["completedTicks"] + 1
    return result


def save(client, state):
    client.call("game_save_checkpoint", dict(identify(state), snapshotRevision=0), expect_error=True)
    result = client.call("game_save_checkpoint", identify(state))
    deadline = time.monotonic() + 15
    while result["checkpoint"]["writing"]:
        assert time.monotonic() < deadline
        time.sleep(0.01)
        result = client.call("game_get_state")
    checkpoint = result["checkpoint"]
    assert not checkpoint["error"] and checkpoint["snapshotRevision"] == state["snapshotRevision"], checkpoint
    assert checkpoint["memoryOnlyBlocks"] == 0 and checkpoint["storedBlocks"] > checkpoint["residentLimit"]
    compare(state, result)
    depth = result["view"]["depthMeters"]
    if 0 < depth < result["planetRadiusMeters"] - result["liquidCore"]["radiusMeters"]:
        ranked = client.call("game_query_planet_cells", {"field": "pressurePascals", "limit": 1})
        assert ranked["depthMeters"] == depth and ranked["snapshotRevision"] == state["snapshotRevision"]


def verify_read_failure(client, path, state):
    # A subsequent pulse would write all evolving blocks into memory.
    assert state["checkpoint"]["memoryOnlyBlocks"] == 0
    original = path.read_bytes()
    try:
        # Force an uncached read to fail after a cold restart.
        path.write_bytes(original[:1024])
        client.call("game_get_planet_cell", {"cellIndex": 0, "depthMeters": 750}, expect_error=True)
        client.call("game_set_view", {"layer": "specific-internal-energy", "depthMeters": 750}, expect_error=True)
        current = client.call("game_get_state")
        assert identify(current) == identify(state) and current["elapsedClock"] == state["elapsedClock"]
        assert current["view"] == state["view"]
        assert current["checkpoint"]["memoryOnlyBlocks"] == state["checkpoint"]["memoryOnlyBlocks"]
    finally:
        path.write_bytes(original)
    compare(state, client.call("game_get_state"))
    assert probe(client, {"cellIndex": 0, "depthMeters": 750})["materialProfile"]


def verify_checkpoints(binary):
    parent = Path(binary).resolve().parent
    with tempfile.TemporaryDirectory(dir=parent) as directory:
        path = str(Path(directory) / "planet")
        cell = 2681
        sites = (dict(cellIndex=cell, depthMeters=1500, yawDegrees=13, pitchDegrees=21, rollDegrees=37),
                 dict(cellIndex=cell, depthMeters=1500.25))
        with open_game(binary, "--generation-inspector", "--save-checkpoint", path, "--resident-blocks", "6") as client:
            assert "game_save_checkpoint" in discover(client)
            current = exchange(client, client.call("game_get_state"), sites)
            readings = [probe(client, site) for site in sites]
            assert readings[1]["voxel"]["contacts"]
            save(client, current)
            assert [probe(client, site) for site in sites] == readings

        with open_game(binary, "--generation-inspector") as control, open_game(
                binary, "--generation-inspector", "--load-checkpoint", path, "--resident-blocks", "1",
                "--save-checkpoint", path) as restored:
            discover(control)
            discover(restored)
            untouched = exchange(control, control.call("game_get_state"), sites)
            state = restored.call("game_get_state")
            compare(untouched, state)
            assert not state["running"] and state["checkpoint"]["residentLimit"] == 1
            for index in (1, 0):
                restored.call("game_set_view", {"layer": "specific-internal-energy", "depthMeters": sites[index]["depthMeters"]})
                assert probe(restored, sites[index]) == readings[index]
            assert restored.call("game_get_state")["checkpoint"]["evictions"] > 0
            # Motion changes the first pair's cuts. A second whole-voxel exchange
            # requires a fresh pair with known geometry.
            next_sites = tuple(dict(site, cellIndex=cell + 1) for site in sites)
            expected = exchange(control, untouched, next_sites)
            actual = exchange(restored, state, next_sites)
            compare(expected, actual)
            for site in sites + next_sites:
                assert probe(restored, site) == probe(control, site)
            save(restored, actual)
            save(restored, restored.call("game_get_state"))

        with open_game(binary, "--load-checkpoint", path, "--generation-inspector",
                       "--resident-blocks", "1") as reopened:
            discover(reopened)
            state = reopened.call("game_get_state")
            compare(expected, state)
            if sys.platform != "win32":  # Windows denies external writes to the open generation.
                verify_read_failure(reopened, Path(path), state)
        print("Paused save, cold restart, reversed probes and later transfer agree")


if __name__ == "__main__":
    verify_checkpoints(sys.argv[1])
