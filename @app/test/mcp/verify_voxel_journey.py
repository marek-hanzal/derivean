"""Compare the CLI and the local game at identical indexed and rotated probes across a cold restart."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile

from mcp_client import discover, open_game
from verify_checkpoint_mcp import SITES, compare, save
from verify_planet_geometry_mcp import verify_intersection

OPTIONS = {"cellIndex": "--cell", "latitudeDegrees": "--latitude", "longitudeDegrees": "--longitude",
           "depthMeters": "--depth", "voxelEdgeMeters": "--voxel-edge", "voxelYawDegrees": "--voxel-yaw",
           "voxelPitchDegrees": "--voxel-pitch", "voxelRollDegrees": "--voxel-roll",
           "horizontalRefinements": "--horizontal-refinements", "depthRefinements": "--depth-refinements"}


def observe(client, state, site):
    cell = client.call("game_get_planet_cell", site)
    assert cell["worldRunIdentifier"] == state["worldRunIdentifier"]
    assert cell["snapshotRevision"] == state["snapshotRevision"] and cell["observedClock"] == state["elapsedClock"]
    assert cell["seed"] == state["seed"] and cell["totalCellCount"] == state["cellCount"]
    assert cell["solarEnergyIntervalSeconds"] == state["solarEnergyIntervalSeconds"]
    assert cell["volume"]["materialProfile"] == {"state": "unavailable"}
    verify_intersection(cell["volume"]["voxel"], site.get("voxelEdgeMeters", 0.125))
    # Run identifiers belong to one process. Compare the saved revision across restarts.
    return {field: value for field, value in cell.items() if field != "worldRunIdentifier"}


def compare_query(simulation, arguments, site, expected):
    options = [item for key, value in site.items() for item in (OPTIONS[key], str(value))]
    output = subprocess.check_output([simulation, *arguments, *options], timeout=60, text=True)
    for record, cell in zip(output.splitlines(), expected, strict=True):
        snapshot = json.loads(record)
        for field in ("seed", "observedClock", "snapshotRevision", "totalCellCount", "cellIndex", "areaSquareMeters",
                      "incidentSolarIrradianceWattsPerSquareMeter", "incidentSolarEnergyJoulesPerSquareMeter",
                      "solarEnergyIntervalSeconds", "volume"):
            assert snapshot[field] == cell[field], (field, site, cell["observedClock"])


def verify_case(game, simulation, path, seed, site):
    with open_game(game, "--generation-inspector", "--seed", seed, "--save-checkpoint", path) as client:
        discover(client)
        start = client.call("game_get_state")
        end = int(start["generationEndSeconds"])
        initial = observe(client, start, site)
        seconds = 4 if seed == "42" else end // 2
        checkpoint = client.step(seconds)
        paused = observe(client, checkpoint, site)
        assert paused["volume"] == initial["volume"]
        save(client, checkpoint)
        # Ask for the full horizon and let generation clip the last tick. The duration
        # end - 4 cannot be expressed as a binary64 number of seconds.
        final = client.step(end)
        complete = observe(client, final, site)
        assert complete["volume"] == initial["volume"]

    compare_query(simulation, ["--seed", seed, "--at", "0s", "--at", f"{seconds}s"], site, [initial, paused])
    with open_game(game, "--generation-inspector", "--load-checkpoint", path) as client:
        discover(client)
        restored = client.call("game_get_state")
        compare(checkpoint, restored)
        assert observe(client, restored, site) == paused
        continued = client.step(end)
        compare(final, continued)
        assert observe(client, continued, site) == complete
        live = observe(client, client.step(0.25), site)
        assert live["observedClock"] == {"epochSeconds": end, "localSeconds": 0.25}
    compare_query(simulation, ["--load-checkpoint", path, "--at", f"{seconds}s", "--at", f"{end}s",
                               "--at", f"{end}.25s"], site, [paused, complete, live])
    print(f"Seed {seed}, cell {paused['cellIndex']}, depth {site['depthMeters']} m, CLI and MCP agree through live time")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path(sys.argv[1]).resolve().parent) as temporary:
        path = Path(temporary) / "planet.world"
        verify_case(sys.argv[1], sys.argv[2], path, "42", SITES[0])
        tilted = dict(SITES[1], horizontalRefinements=3, depthRefinements=2)
        verify_case(sys.argv[1], sys.argv[2], path, "47", tilted)
