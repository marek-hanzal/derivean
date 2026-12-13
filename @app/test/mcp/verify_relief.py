"""Cross-check mobile silicate stocks, displaced owners and pressure through the headless game and CLI."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import tempfile
import time

from mcp_client import discover, open_game
from relief_columns import BASE_RADIUS, COMPENSATION_RADIUS, COUNTS_PER_KILOGRAM, check, counts, verify_column
from verify_faults import GENERATION_SECONDS, seconds
from verify_planet_material_mcp import (OUTER_RADIUS_METERS, RADIUS_METERS, TOP_SILICATE_PLANE, sector_volume,
                                        signed_count)
from verify_surface_mcp import verify_snapshot

# Two sides of a panel join. The first interval lasts 2^20 s. The last starts at 2^57 s
# and is clipped at 4.568 billion Julian years. Observe its actual opening stocks as well.
CORNER, ACROSS_SEAM = 1763, 8819
SURFACE_DEPTH, BASAL_DEPTH = 750, 120_000
RAYS = ((CORNER, SURFACE_DEPTH), (ACROSS_SEAM, BASAL_DEPTH))
INTERVAL_STARTS = {0: None, 4: 0, 2**20: 0, 2**57: 2**57 - 2**48, GENERATION_SECONDS: 2**57}
TARGETS = tuple(INTERVAL_STARTS)


def query(binary, ray, targets, *arguments):
    index, depth = ray
    times = [argument for target in targets for argument in ("--at", f"{target}s")]
    command = [binary, "--cell", str(index), "--depth", str(depth), *times, *arguments]
    result = subprocess.run(command, capture_output=True, timeout=600)
    assert result.returncode == 0, (command, result.stderr.decode(errors="replace"))
    return [json.loads(line) for line in result.stdout.splitlines()]


def reference_history(binary, checkpoint, seed):
    # Evolve the long history just once. Read both rays from the independent CLI checkpoint
    # and advance its last interval, while the socket follows one uninterrupted game.
    first = query(binary, RAYS[0], TARGETS[:-1], "--seed", seed, "--save-checkpoint", checkpoint)
    second = query(binary, RAYS[1], TARGETS[:3], "--seed", seed)
    for history, ray in zip((first, second), RAYS, strict=True):
        history.extend(query(binary, ray, TARGETS[len(history):], "--load-checkpoint", checkpoint))
    return first, second


def compare_query(actual, expected):
    site = actual["cellIndex"], actual["observedClock"], actual["volume"]["depthMeters"]
    for field in ("seed", "snapshotRevision", "cellIndex", "totalCellCount", "areaSquareMeters"):
        assert actual[field] == expected[field], (site, field, actual[field], expected[field])
    assert seconds(actual["observedClock"]) == seconds(expected["observedClock"]), site
    for field in ("depthMeters", "address", "materialProfile", "relief", "mantleFlow", "magma", "lava"):
        assert actual["volume"].get(field) == expected["volume"].get(field), (site, field, "CLI mismatch")


def probe(client, state, index, depth):
    cell = client.call("game_get_planet_cell", dict(cellIndex=index, depthMeters=depth))
    verify_snapshot(cell, state)
    volume = cell["volume"]
    assert cell["cellIndex"] == index and cell["totalCellCount"] == state["cellCount"]
    assert volume["depthMeters"] == depth and volume["planetRadiusMeters"] == RADIUS_METERS
    return cell


def verify_boundaries(client, state, column):
    surface, basal = column
    index = surface["cellIndex"]
    relief = surface["volume"]["relief"]
    height = relief["surfaceHeightMeters"]
    shift = relief["basalDisplacementMeters"]
    edges = (COMPENSATION_RADIUS - RADIUS_METERS, BASE_RADIUS - RADIUS_METERS + shift, height,
             OUTER_RADIUS_METERS - RADIUS_METERS)
    owners = (basal["volume"], surface["volume"], None)
    local = surface["volume"].get("terrain", relief)["surfaceHeightMeters"]
    for boundary, distance in enumerate((RADIUS_METERS - (BASE_RADIUS + shift), -local), start=1):
        displaced = False
        # One micrometre clears radial projection roundoff at stationary cuts. The outer
        # material owns the exact boundary, even when the reference address is inside it.
        for offset in (-1e-6, 0, 1e-6):
            depth = distance - offset
            volume = probe(client, state, index, depth)["volume"]
            site = index, state["elapsedClock"], depth
            assert volume["relief"] == relief, site
            layer = boundary - int(offset < 0)
            profile = volume["materialProfile"]
            address = volume["address"]
            expected = dict(address, root=[*address["root"][:2], TOP_SILICATE_PLANE - 1 + layer])
            assert profile["ownerAddress"] == expected, (site, profile["ownerAddress"], expected)
            displaced |= address != expected
            if address != expected:
                assert profile["scope"] == ("displaced-base" if boundary == 1 else "displaced-surface"), site
            support = sector_volume(surface["areaSquareMeters"], edges[layer], edges[layer + 1])
            check(site, "owner m³", profile["ownerVolumeCubicMeters"], support, support)
            center = volume["voxel"]["centerMaterial"]
            if owners[layer] is None:
                assert profile["state"] == center["state"] == "empty" and not profile["portions"], site
                assert "mantleFlow" not in volume, site
            else:
                assert profile["state"] == center["state"] == "single", site
                stock = owners[layer]["materialProfile"]
                assert profile["portions"] == stock["portions"] and stock["ownerAddress"] == expected, site
                owner, = center["owners"]
                assert owner["volume"] == expected and owner["identifier"] == stock["portions"][0]["identifier"], site
                assert volume.get("mantleFlow") == owners[layer].get("mantleFlow"), site
        assert displaced == (seconds(state["elapsedClock"]) > 0), (index, boundary, edges, "displaced owner")


def verify_magma(column, opening):
    surface, basal = column
    site = surface["cellIndex"], surface["observedClock"]
    volume = surface["volume"]
    assert volume.get("magma") == basal["volume"].get("magma"), site
    assert volume.get("lava") == basal["volume"].get("lava"), site
    if "change" not in volume["relief"]:
        assert "paths" not in volume.get("magma", {}), site
        return
    change = volume["relief"]["change"]
    magma = volume["magma"]
    assert magma["start"] == volume["mantleFlow"]["start"] and magma["durationSeconds"] == change["durationSeconds"]
    # Both the stalled material and arrivals are already part of the upper gain.
    extracted = sum(signed_count(path["transfer"]["extracted"]["massCounts"]) for path in magma["paths"])
    assert signed_count(change["magmaMassGainCounts"]) == extracted >= 0, (site, extracted, "mass counts")
    assert change["magmaMassGainKilograms"] == extracted / COUNTS_PER_KILOGRAM, site
    if opening is not None:
        previous = opening[0]["volume"].get("magma")
        before = signed_count(previous["byCell"]["extracted"]["massCounts"]) if previous else 0
        after = signed_count(magma["byCell"]["extracted"]["massCounts"])
        assert after - before == extracted, (site, before, after, extracted, "mass counts")


def verify_transfers(columns):
    for position, field in enumerate(("outwardSurfaceMassCounts", "outwardBasalMassCounts")):
        cell = columns[CORNER][position]
        flow = cell["volume"]["mantleFlow"]
        lateral = counts(flow, field)
        assert min(lateral) < 0 < max(lateral), (field, lateral, "expected both directions")
        for side, neighbor in enumerate(cell["neighbors"]):
            index = neighbor["cellIndex"]
            other = columns[index][position]
            opposite, = (number for number, adjacent in enumerate(other["neighbors"])
                         if adjacent["cellIndex"] == CORNER)
            reverse = other["volume"]["mantleFlow"]
            site = CORNER, index, cell["observedClock"], field
            assert flow["faceNeighbors"][side] == dict(cellIndex=index, silicateLayer=3 - position), site
            assert reverse["faceNeighbors"][opposite] == dict(cellIndex=CORNER, silicateLayer=3 - position), site
            for key in (field, "outwardMassCounts"):
                assert counts(flow, key)[side] == -counts(reverse, key)[opposite], (site, key, side, opposite)
    for index, (surface, basal) in columns.items():
        upper = surface["volume"]["mantleFlow"]
        lower = basal["volume"]["mantleFlow"]
        assert upper["faceNeighbors"][4] == dict(cellIndex=index, silicateLayer=2)
        assert lower["faceNeighbors"][5] == dict(cellIndex=index, silicateLayer=3)
        assert counts(upper, "outwardMassCounts")[4:] == [-counts(lower, "outwardMassCounts")[5], 0], index


def survey(client, state, history, anchor):
    corner = probe(client, state, CORNER, SURFACE_DEPTH)
    indices = [neighbor["cellIndex"] for neighbor in corner["neighbors"]]
    assert ACROSS_SEAM in indices and CORNER // state["panelWidth"]**2 != ACROSS_SEAM // state["panelWidth"]**2
    columns = {CORNER: (corner, probe(client, state, CORNER, BASAL_DEPTH))}
    for index in indices:
        columns[index] = tuple(probe(client, state, index, depth) for depth in (SURFACE_DEPTH, BASAL_DEPTH))
    initial = history.get(0, columns)
    for index, column in columns.items():
        opening = history[anchor][index] if anchor in history else None
        verify_magma(column, opening)
        verify_column(column, initial[index], anchor, opening)
    for index in (CORNER, ACROSS_SEAM):
        verify_boundaries(client, state, columns[index])
    if anchor is not None:
        verify_transfers(columns)
    return columns


def verify_relief(game, simulation, checkpoint, seed):
    with open_game(game, "--generation-inspector", "--seed", seed) as client, ThreadPoolExecutor(1) as worker:
        discover(client)
        state = client.call("game_get_state")
        run = state["worldRunIdentifier"]
        reference = worker.submit(reference_history, simulation, checkpoint, seed)
        history = {}
        previous = 0
        for target, anchor in INTERVAL_STARTS.items():
            if target:
                state = client.step(target - previous)
            assert state["worldRunIdentifier"] == run and state["seed"] == seed and not state["running"]
            assert seconds(state["elapsedClock"]) == target, (state["elapsedClock"], target)
            history[target] = survey(client, state, history, anchor)
            previous = target
        for position, readings in enumerate(reference.result()):
            for target, expected in zip(TARGETS, readings, strict=True):
                compare_query(history[target][RAYS[position][0]][position], expected)
        print(f"Seed {seed}, {len(history[0])} columns, {len(TARGETS)} times through 4.568 Ga. "
              f"Both interfaces, mass, pressure and {len(RAYS) * len(TARGETS)} CLI probes agree.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("game", type=Path)
    parser.add_argument("simulation", type=Path)
    parser.add_argument("--seed", choices=("42", "47"), default="42")
    arguments = parser.parse_args()
    start = time.monotonic()
    with tempfile.TemporaryDirectory(dir=".out") as directory:
        checkpoint = Path(directory).resolve() / "last.world"
        verify_relief(arguments.game.resolve(), arguments.simulation.resolve(), checkpoint, arguments.seed)
    print(f"Relief verification passed in {time.monotonic() - start:.2f} s")
