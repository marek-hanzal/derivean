"""Cross-check a moving silicate column and its two-sided contacts through the game socket and CLI."""

from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import subprocess
import sys
import time

from mcp_client import discover, open_game
from plate_motion import verify_contact, verify_layer, verify_marker
from verify_faults import seconds
from verify_planet_material_mcp import (BASAL_DENSITY, CORE_DEPTH_METERS, PARTIAL_MELT_DEPTH_METERS, RADIUS_METERS,
                                        SILICATE_CUTS_METERS, balance_counts, signed_count)
from verify_surface_mcp import verify_snapshot
from verify_thermal_evolution import verify_cell_profiles

SEED = "42"
BASAL_DEPTH_METERS = 120_000
DEEP_LAYERS = {PARTIAL_MELT_DEPTH_METERS: 1, BASAL_DEPTH_METERS: 2}
# Stop at the thermal anchor before 100,000 Julian years to observe the marker before its last move.
OPENING_SECONDS = 3_023_656_976_384
TARGETS = (0, 4, OPENING_SECONDS, 100_000 * 31_557_600)


def verify_column(cell):
    volume = cell["volume"]
    plates, flow = volume["plates"], volume["mantleFlow"]
    assert plates["cellIndex"] == flow["cellIndex"] == cell["cellIndex"]
    duration = plates["durationSeconds"]
    assert plates["start"] == flow["start"] and duration == flow["durationSeconds"]
    assert plates["relativeVelocityConvention"] == "secondMinusFirst" and len(plates["interfaces"]) == 4
    assert len({face["interfaceIndex"] for face in plates["interfaces"]}) == 4
    assert 0 <= plates["fracturedThicknessFraction"] <= 1 and 0 <= plates["stressPascals"] < math.inf
    if seconds(cell["observedClock"]) == 4:
        assert seconds(plates["start"]) == 0 and duration == 4
        assert plates["connectedFraction"] == 0 and plates["region"] is None and plates["markers"] == []
    else:
        assert 0 < plates["connectedFraction"] <= 1 and plates["stressPascals"] > 0
    radius = volume["planetRadiusMeters"]
    assert radius == RADIUS_METERS
    assert plates["surface"]["silicateLayer"] == len(SILICATE_CUTS_METERS)
    uplift = volume["surfaceHeightMeters"] - flow["openingHeightMeters"]
    verify_layer(cell, plates["surface"], radius, uplift / duration)
    layer = plates["layer"]
    assert layer["silicateLayer"] == flow["silicateLayer"]
    depth = volume["depthMeters"]
    if depth not in DEEP_LAYERS:
        assert layer == plates["surface"]
        return
    # The survey uses reference sectors even while the base moves. Integrate continuity
    # to the radial midpoint, with the volume fraction measured from the inner face.
    site = cell["cellIndex"], cell["observedClock"], depth
    layer_index = DEEP_LAYERS[depth]
    assert layer["silicateLayer"] == layer_index, (site, layer["silicateLayer"], layer_index)
    inner, outer = (radius - cut for cut in SILICATE_CUTS_METERS[layer_index - 1:layer_index + 1])
    bounds = volume["innerRadiusOnRayMeters"], volume["outerRadiusOnRayMeters"]
    assert bounds == (inner, outer), (site, bounds, (inner, outer), "reference radii in m")
    middle = (inner + outer) / 2
    fraction = (middle**3 - inner**3) / (outer**3 - inner**3)
    # Springel (2010), equations 9–12. Face 4 points inward. Face 5 reports relative
    # exchange, so add the mass swept by the moving base before rounding to kilograms.
    lower_counts = -signed_count(flow["outwardMassCounts"][4])
    upper_counts = signed_count(flow["outwardMassCounts"][5]) + signed_count(flow["massGainCounts"])
    counts_per_kilogram = 1 << flow["massFractionBits"]
    mass = (1 - fraction) * (lower_counts / counts_per_kilogram) + fraction * (upper_counts / counts_per_kilogram)
    area = cell["areaSquareMeters"] * (middle / radius)**2
    assert layer["tangentVelocityMetersPerSecond"] != plates["surface"]["tangentVelocityMetersPerSecond"]
    verify_layer(cell, layer, middle, mass / (area * BASAL_DENSITY * duration))


def probe(client, state, index, depth=750):
    view = client.call("game_set_view", dict(probeCellIndex=index, depthMeters=depth))
    selected = client.call("game_get_state")
    cell = client.call("game_get_planet_cell", dict(cellIndex=index, depthMeters=depth))
    verify_snapshot(cell, state)
    verify_snapshot(cell, selected)
    sample, volume = selected["probedCell"], cell["volume"]
    assert not selected["running"] and selected["view"] == view
    assert sample["gridCellIndex"] == cell["cellIndex"] == index
    assert sample["gridTotalCellCount"] == cell["totalCellCount"] == state["cellCount"]
    assert volume["panelWidth"] == state["panelWidth"]
    assert sample["volumeDepthMeters"] == volume["depthMeters"] == view["depthMeters"] == depth
    verify_cell_profiles(cell, depth, sample)
    if seconds(state["elapsedClock"]) == 0:
        assert "plates" not in sample and "plates" not in volume
    else:
        assert sample["plates"] == volume["plates"], (index, depth, state["elapsedClock"])
        if depth <= CORE_DEPTH_METERS:
            verify_column(cell)
    return cell


def verify_basal_interval(opening, closing):
    # The socket and integrator can split the same epoch into different clock components.
    first, last = opening["volume"], closing["volume"]
    flow = last["mantleFlow"]
    site = closing["cellIndex"], closing["observedClock"]
    assert seconds(flow["start"]) == seconds(opening["observedClock"]), site
    assert flow["openingBasalDisplacementMeters"] == first["relief"]["basalDisplacementMeters"], site
    stocks = [balance_counts(volume["materialProfile"]["portions"][0])[0] for volume in (first, last)]
    gain = signed_count(flow["massGainCounts"])
    assert stocks[1] - stocks[0] == gain != 0, (site, stocks, gain, "basal mass counts")
    if seconds(opening["observedClock"]) == 0:
        # Exercise simultaneous exchange and motion of the face in the first interval.
        assert signed_count(flow["outwardMassCounts"][5]) != 0, (site, "no exchange across the base")
    displacement = last["relief"]["basalDisplacementMeters"] - flow["openingBasalDisplacementMeters"]
    assert displacement * gain > 0, (site, displacement, "m", gain, "basal mass counts")


def verify_depths(client, state, deep, basal):
    index = deep["cellIndex"]
    plates = deep["volume"]["plates"]
    surface = probe(client, state, index)
    core = probe(client, state, index, CORE_DEPTH_METERS + 0.125)
    for cell, layer in ((basal, basal["volume"]["plates"]["layer"]), (surface, plates["surface"]), (core, None)):
        assert cell["volume"]["plates"] == dict(plates, layer=layer)
        assert cell["volume"]["relief"] == deep["volume"]["relief"]
    # Exchange is reciprocal at both interfaces before the moving-face correction.
    for lower, upper in ((deep, basal), (basal, surface)):
        outward = signed_count(lower["volume"]["mantleFlow"]["outwardMassCounts"][5])
        inward = signed_count(upper["volume"]["mantleFlow"]["outwardMassCounts"][4])
        assert outward == -inward, (index, state["elapsedClock"], outward, inward, "mass counts")


def reference_history(binary, index, depth):
    targets = [argument for target in TARGETS for argument in ("--at", f"{target}s")]
    command = [binary, "--seed", SEED, "--cell", str(index), "--depth", str(depth), *targets]
    result = subprocess.run(command, capture_output=True, timeout=600)
    assert result.returncode == 0, (command, result.stderr.decode(errors="replace"))
    return [json.loads(line) for line in result.stdout.splitlines()]


def compare_history(readings, reference):
    for cell, expected in zip(readings, reference, strict=True):
        site = cell["cellIndex"], cell["observedClock"], cell["volume"]["depthMeters"]
        for field in ("seed", "snapshotRevision", "cellIndex", "totalCellCount", "areaSquareMeters"):
            assert cell[field] == expected[field], (site, field, cell[field], expected[field])
        assert seconds(cell["observedClock"]) == seconds(expected["observedClock"]), site
        assert cell["volume"] == expected["volume"], (site, "CLI volume mismatch")


def verify_plates(game, simulation):
    with (
        open_game(game, "--generation-inspector", "--seed", SEED) as client,
        ThreadPoolExecutor(len(DEEP_LAYERS)) as workers,
    ):
        discover(client)
        initial = client.call("game_get_state")
        width = initial["panelWidth"]
        index = width**2 - 1
        references = {depth: workers.submit(reference_history, simulation, index, depth) for depth in DEEP_LAYERS}
        readings = {depth: [] for depth in DEEP_LAYERS}
        previous = 0
        for target in TARGETS:
            state = client.step(target - previous) if target else initial
            previous = target
            assert state["worldRunIdentifier"] == initial["worldRunIdentifier"] and state["seed"] == SEED
            assert seconds(state["elapsedClock"]) == target
            for depth in DEEP_LAYERS:
                readings[depth].append(probe(client, state, index, depth))
            if not target:
                continue
            deep = readings[PARTIAL_MELT_DEPTH_METERS][-1]
            verify_depths(client, state, deep, readings[BASAL_DEPTH_METERS][-1])
            # Follow both the connected corner and the end of its plate along the seam.
            sites = (deep, probe(client, state, width - 1), probe(client, state, index - width),
                     probe(client, state, index - 3))
            for cell in sites:
                for side, neighbor in enumerate(cell["neighbors"]):
                    verify_contact(cell, side, probe(client, state, neighbor["cellIndex"]))
        contacts = [face for cell in sites for face in cell["volume"]["plates"]["interfaces"]]
        seams = [face for face in contacts if face["firstCellIndex"] // width**2 != face["secondCellIndex"] // width**2]
        for field in ("separationMetersPerSecond", "slidingMetersPerSecond"):
            values = [face[field] for face in seams]
            assert min(values) < 0 < max(values), (field, values, "across panel seams")
        assert any(face["firstRegion"] is not None and face["firstRegion"] == face["secondRegion"] for face in contacts)
        assert any(face["firstRegion"] != face["secondRegion"] for face in contacts)
        basal = readings[BASAL_DEPTH_METERS]
        verify_basal_interval(*basal[:2])
        verify_basal_interval(*basal[-2:])
        opening, closing = readings[PARTIAL_MELT_DEPTH_METERS][-2:]
        plates = closing["volume"]["plates"]
        assert seconds(plates["start"]) == seconds(opening["observedClock"]) == OPENING_SECONDS
        distance = verify_marker(opening, closing)
        for depth in DEEP_LAYERS:
            compare_history(readings[depth], references[depth].result())
        print(f"Seed {SEED}, marker {plates['markers'][0]['markerIndex']} moved {distance:.9g} m in "
              f"{plates['durationSeconds']:.0f} s. Contacts, basal motion and all "
              f"{len(TARGETS) * len(DEEP_LAYERS)} CLI snapshots agree.")


if __name__ == "__main__":
    start = time.monotonic()
    verify_plates(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
    print(f"Plate verification passed in {time.monotonic() - start:.2f} s")
