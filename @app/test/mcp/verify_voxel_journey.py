"""Compare the CLI and the local game at identical indexed and rotated probes across a cold restart."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile

from mcp_client import connected, discover, game_process, open_game
from verify_checkpoint_mcp import SITES, compare, save
from verify_planet_geometry_mcp import verify_intersection
from verify_shell_mcp import verify_shell_views
from verify_surface_mcp import verify_player_ground, verify_relief
from verify_thermal_evolution import (verify_cell_profiles, verify_inventory_evolution, verify_surface_cooling,
                                      verify_thermal_budget)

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
    verify_cell_profiles(cell, site["depthMeters"])
    verify_relief(cell)
    verify_intersection(cell["volume"]["voxel"], site.get("voxelEdgeMeters", 0.125))
    # Run identifiers belong to one process. Compare the saved revision across restarts.
    return {**{field: value for field, value in cell.items() if field != "worldRunIdentifier"},
            "thermalBudget": state["thermalBudget"]}


def compare_query(simulation, arguments, site, expected):
    options = [item for key, value in site.items() for item in (OPTIONS[key], str(value))]
    output = subprocess.check_output([simulation, *arguments, *options], timeout=600, text=True)
    for record, cell in zip(output.splitlines(), expected, strict=True):
        snapshot = json.loads(record)
        verify_cell_profiles(snapshot, site["depthMeters"])
        for field in ("seed", "observedClock", "snapshotRevision", "totalCellCount", "cellIndex", "areaSquareMeters",
                      "incidentSolarIrradianceWattsPerSquareMeter", "incidentSolarEnergyJoulesPerSquareMeter",
                      "solarEnergyIntervalSeconds", "thermalBudget", "volume"):
            assert snapshot[field] == cell[field], (field, site, cell["observedClock"])


def verify_case(game, simulation, path, seed, sites):
    def observe_sites(client, state):
        verify_thermal_budget(state["thermalBudget"])
        verify_player_ground(client, state)
        cells = [observe(client, state, site) for site in sites]
        columns = {}
        for cell in cells:
            section = cell["volume"]["shellThicknessMeters"], cell["volume"]["relief"]
            expected = columns.setdefault(cell["cellIndex"], section)
            assert section == expected, (cell["cellIndex"], state["elapsedClock"], section, expected)
        return cells

    with (game_process(game, "--generation-inspector", "--seed", seed, "--save-checkpoint", path) as (_, endpoint),
          connected(endpoint) as client):
        discover(client)
        start = client.call("game_get_state")
        # Format exact decimal CLI arguments even when the game serializes the epoch as a double.
        end = 4_568_000_000 * 31_557_600
        assert start["generationEndSeconds"] == end and start["seed"] == seed
        assert start["elapsedClock"] == {"epochSeconds": 0, "localSeconds": 0}
        initial = observe_sites(client, start)
        seconds = 4 if seed == "42" else end // 2
        checkpoint = client.step(seconds)
        paused = observe_sites(client, checkpoint)
        save(client, checkpoint)
        # Request a full horizon and clip to the last generation tick. The duration
        # end - 4 cannot be expressed as a binary64 number of seconds.
        final = client.step(end)
        assert final["elapsedClock"] == {"epochSeconds": end, "localSeconds": 0}
        complete = observe_sites(client, final)
        for before, saved, after in zip(initial, paused, complete, strict=True):
            verify_inventory_evolution(before, saved)
            verify_inventory_evolution(saved, after)
        verify_surface_cooling(initial[0], complete[0])
        verify_shell_views(client, final, endpoint.parent)

    # Compute each long CLI trajectory once. Every subsequent probe reads its independently saved stocks,
    # including the final on-grid and sub-voxel observations of the uninterrupted CLI run.
    paused_path = path.with_name("paused.world")
    complete_path = path.with_name("complete.world")
    compare_query(simulation, ["--seed", seed, "--at", "0s", "--at", f"{seconds}s", "--at", f"{end}s",
                               "--save-checkpoint", complete_path], sites[0], [initial[0], paused[0], complete[0]])
    compare_query(simulation, ["--seed", seed, "--at", f"{seconds}s", "--save-checkpoint", paused_path],
                  sites[0], [paused[0]])
    for site, before, saved, after in zip(sites[1:], initial[1:], paused[1:], complete[1:], strict=True):
        compare_query(simulation, ["--seed", seed], site, [before])
        compare_query(simulation, ["--load-checkpoint", paused_path], site, [saved])
        compare_query(simulation, ["--load-checkpoint", complete_path], site, [after])
    with open_game(game, "--generation-inspector", "--load-checkpoint", path, "--resident-blocks", "1") as client:
        discover(client)
        restored = client.call("game_get_state")
        compare(checkpoint, restored)
        assert observe_sites(client, restored) == paused
        continued = client.step(end)
        compare(final, continued)
        assert observe_sites(client, continued) == complete
        first_live = client.step(0.25)
        assert first_live["elapsedClock"] == {"epochSeconds": end, "localSeconds": 0.25}
        live = observe_sites(client, first_live)
    compare_query(simulation, ["--load-checkpoint", path, "--at", f"{seconds}s", "--at", f"{end}s",
                               "--save-checkpoint", complete_path], sites[0], [paused[0], complete[0]])
    for site, saved, after, current in zip(sites, paused, complete, live, strict=True):
        verify_inventory_evolution(after, current)
        compare_query(simulation, ["--load-checkpoint", path], site, [saved])
        compare_query(simulation, ["--load-checkpoint", complete_path, "--at", f"{end}s", "--at", f"{end}.25s"],
                      site, [after, current])
    print(f"Seed {seed}, {len(sites)} probes through the center, CLI and MCP agree through live time")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path(sys.argv[1]).resolve().parent) as temporary:
        path = Path(temporary) / "planet.world"
        verify_case(sys.argv[1], sys.argv[2], path, "42", SITES)
        tilted = dict(SITES[1], horizontalRefinements=3, depthRefinements=2)
        verify_case(sys.argv[1], sys.argv[2], path, "47", (SITES[0], tilted, *SITES[2:]))
