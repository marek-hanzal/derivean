# 269 lines. One end-to-end fixture follows the same material section through both query paths and a restart.
"""Follow transported fault sections through a partial checkpoint and the first live pulse."""

from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import time

from mcp_client import discover, open_game
from verify_checkpoint_mcp import identify, save
from verify_surface_mcp import verify_snapshot

SEED = "42"
SECONDS_PER_YEAR = 31_557_600
GENERATION_SECONDS = 4_568_000_000 * SECONDS_PER_YEAR
CHECKPOINT_SECONDS = 100_000 * SECONDS_PER_YEAR
EARLY_YEARS = (0, 60, 8400, 8450, 8650)
FIRST_MARKER = 6504
PERSISTENT_MARKER = 5308
CROSSING = (5570, 5571, 5572)
# The eastern end of the crossing intersects cell 5572 without nucleating there.
SITES = (FIRST_MARKER, PERSISTENT_MARKER, 5658, 4752, *CROSSING)
DEPTH_METERS = 10


def seconds(clock):
    return Fraction(clock["epochSeconds"]) + Fraction(clock["localSeconds"])


def query(binary, index, *arguments):
    command = [binary, "--cell", str(index), "--depth", str(DEPTH_METERS), *arguments]
    result = subprocess.run(command, capture_output=True, timeout=600)
    assert result.returncode == 0, (command, result.stderr.decode(errors="replace"))
    return [json.loads(line) for line in result.stdout.splitlines()]


def reference_history(binary, destination):
    # One independent history for the opening site. Reuse its final checkpoint for the other rays.
    targets = [f"{year * SECONDS_PER_YEAR}s" for year in EARLY_YEARS if year != 8450]
    epochs = (CHECKPOINT_SECONDS, CHECKPOINT_SECONDS + SECONDS_PER_YEAR, GENERATION_SECONDS)
    targets.extend(f"{epoch}.125s" for epoch in epochs)
    arguments = [argument for target in targets for argument in ("--at", target)]
    return query(binary, FIRST_MARKER, "--seed", SEED, *arguments, "--save-checkpoint", destination)


def compare_query(state, faults, reference):
    index = faults["cellIndex"]
    assert reference["seed"] == state["seed"] == SEED and reference["totalCellCount"] == state["cellCount"]
    assert seconds(reference["observedClock"]) == seconds(state["elapsedClock"]), (
        index, reference["observedClock"], state["elapsedClock"])
    assert reference["cellIndex"] == index and reference["volume"]["depthMeters"] == DEPTH_METERS
    expected = reference["volume"]["faults"]
    assert faults == expected, (index, state["elapsedClock"], faults, expected)


def section(trace):
    # Only these three readings depend on the ray through the same finite section.
    return {key: value for key, value in trace.items()
            if key not in ("atDepth", "insideOpening", "signedPlaneDistanceMeters")}


def marker(faults, index):
    matches = [trace for trace in faults["traces"] if trace["markerIndex"] == index]
    assert len(matches) == 1, (faults["cellIndex"], index, "missing or repeated marker", matches)
    return matches[0]


def local_coordinates(point, trace):
    offset = [value - center for value, center in zip(point, trace["originMeters"], strict=True)]
    return [math.fsum(distance * component for distance, component in zip(offset, axis, strict=True))
            for axis in trace["axes"]]


def tangent_coordinates(point, trace, depth):
    # The upper edge is projected radially. Solve in the local basis from
    # ray slopes, avoiding subtraction of two planet-scale positions.
    components = [math.fsum(value * axis_value for value, axis_value in zip(point, axis, strict=True))
                  for axis in trace["axes"]]
    radius = math.hypot(*trace["originMeters"])
    normal, strike, up = components
    assert up > 0
    return radius * normal / up, radius * strike / up, -depth


def verify_geometry(volume, clock):
    faults = volume["faults"]
    depth = faults["depthBelowSurfaceMeters"]
    assert depth == volume["depthMeters"] + volume["surfaceHeightMeters"]
    assert faults["pointMeters"] == volume["voxel"]["centerMeters"]
    # Recover the local coordinates from the published planet-space corners. Allow rounding
    # in the rotated offset, translation by a planetary radius and projection back onto three axes.
    tolerance = 16 * math.ulp(volume["planetRadiusMeters"])
    for trace in faults["traces"]:
        assert 0 < seconds(trace["firstFailure"]) <= seconds(clock), (trace["firstFailure"], clock)
        height_above_reference = volume["surfaceHeightMeters"]
        assert trace["atDepth"] is (-height_above_reference <= volume["depthMeters"] <=
                                   trace["depthMeters"] - height_above_reference), (depth, trace)
        assert trace["lengthMeters"] > 0 and trace["depthMeters"] > 0 and trace["openingMeters"] >= 0
        distance, along, height = tangent_coordinates(faults["pointMeters"], trace, depth)
        assert abs(distance - trace["signedPlaneDistanceMeters"]) <= tolerance, (distance, trace, tolerance, "m")
        opening, strike, vertical = trace["openingMeters"], trace["strikeSlipMeters"], trace["verticalSlipMeters"]
        # These rays avoid the rims. The gap ends where either translated wall ends.
        inside = (2 * abs(distance) < opening and 2 * abs(along) + abs(strike) < trace["lengthMeters"] and
                  abs(2 * height + trace["depthMeters"]) + abs(vertical) < trace["depthMeters"])
        assert trace["insideOpening"] is inside, (distance, along, height, "m", trace)
        for wall, side in (("firstWallTop", -0.5), ("secondWallTop", 0.5)):
            for corner, ray, end in zip(trace[wall + "Meters"], trace[wall + "Directions"], (-0.5, 0.5), strict=True):
                actual = local_coordinates(corner, trace)
                expected = [side * opening, side * strike + end * trace["lengthMeters"], side * vertical]
                assert math.dist(actual, expected) <= tolerance, (wall, actual, expected, tolerance, "m")
                projected = tangent_coordinates(ray, trace, -side * vertical)
                assert math.dist(projected, expected) <= tolerance, (wall, projected, expected, tolerance, "m")


def probe(client, state, index, depth=DEPTH_METERS):
    view = client.call("game_set_view", dict(layer="faults", probeCellIndex=index, depthMeters=depth))
    selected = client.call("game_get_state")
    assert selected["view"] == view and view["layer"] == "faults" and not selected["running"]
    assert identify(selected) == identify(state) and selected["elapsedClock"] == state["elapsedClock"]
    sample = selected["probedCell"]
    cell = client.call("game_get_planet_cell", dict(cellIndex=index, depthMeters=depth))
    verify_snapshot(cell, state)
    volume, faults = cell["volume"], sample["faults"]
    assert faults["cellIndex"] == cell["cellIndex"] == sample["gridCellIndex"] == index
    assert volume["depthMeters"] == sample["volumeDepthMeters"] == depth
    assert faults == volume["faults"], (index, depth, state["elapsedClock"], faults, volume["faults"])
    verify_geometry(volume, state["elapsedClock"])
    return volume


def cut(client, state, volume):
    index = volume["faults"]["cellIndex"]
    trace = marker(volume["faults"], index)
    top = -volume["surfaceHeightMeters"]
    middle = top + trace["depthMeters"] / 2
    depths = (top - 1, middle, top + trace["depthMeters"] + 1)
    slices = [probe(client, state, index, depth)["faults"] for depth in depths]
    for faults, intersects in zip(slices, (False, True, False), strict=True):
        reading = marker(faults, index)
        assert section(reading) == section(trace) and reading["atDepth"] is intersects, (index, faults)

    # After transport the column centre can miss an open gap. Aim at the actual midpoint of the two walls.
    prime, north, west = trace["originMeters"]
    site = dict(latitudeDegrees=math.degrees(math.atan2(north, math.hypot(prime, west))),
                longitudeDegrees=math.degrees(math.atan2(-west, prime)), depthMeters=middle)
    cell = client.call("game_get_planet_cell", site)
    verify_snapshot(cell, state)
    verify_geometry(cell["volume"], state["elapsedClock"])
    centered = cell["volume"]["faults"]
    reading = marker(centered, index)
    assert section(reading) == section(trace) and reading["atDepth"]
    assert abs(reading["signedPlaneDistanceMeters"]) <= 16 * math.ulp(state["planetRadiusMeters"]), (site, reading)
    assert reading["insideOpening"] is (trace["openingMeters"] > 0), (site, reading)
    return slices, centered


def survey(client, state):
    volumes = {index: probe(client, state, index) for index in SITES}
    faults = {index: volume["faults"] for index, volume in volumes.items()}
    crossing = [section(marker(faults[index], CROSSING[1])) for index in CROSSING]
    assert all(trace == crossing[0] for trace in crossing), (state["elapsedClock"], crossing)
    cuts = {index: cut(client, state, volumes[index]) for index in (FIRST_MARKER, PERSISTENT_MARKER, 5658)}
    return faults, cuts


def opening_history(client):
    state = client.call("game_get_state")
    for index in SITES[1:]:
        assert probe(client, state, index)["faults"]["traces"] == [], index
    readings = []
    for year in EARLY_YEARS:
        target = year * SECONDS_PER_YEAR
        if year:
            state = client.step(target - int(seconds(state["elapsedClock"])))
        assert seconds(state["elapsedClock"]) == target and state["seed"] == SEED
        volume = probe(client, state, FIRST_MARKER)
        faults = volume["faults"]
        if year == 60:
            melt = volume["materialProfile"]["silicate"]["meltMassFraction"]
            assert 0 < melt < 1 and volume["silicateStrength"]["shearModulusPascals"] == 0, (year, melt)
        if year <= 8400:
            assert faults["traces"] == [], (year, faults)
        else:
            opened = marker(faults, FIRST_MARKER)
            assert seconds(opened["firstFailure"]) > 8400 * SECONDS_PER_YEAR
            assert opened["tensileFailure"] and opened["openingMeters"] > 0 and opened["insideOpening"], opened
        # The game alone stops inside the failure interval. Only its completed history must persist.
        if year != 8450:
            readings.append((state, faults))
    return readings


def continuation(client):
    boundary = client.step(GENERATION_SECONDS)  # Generation clips at the horizon.
    assert seconds(boundary["elapsedClock"]) == GENERATION_SECONDS
    live = client.step(0.125)
    assert live["elapsedClock"] == dict(epochSeconds=GENERATION_SECONDS, localSeconds=0.125)
    return live, survey(client, live)


def verify_faults(game, simulation, directory):
    checkpoint = directory / "partial.world"
    final = directory / "final.world"
    with ThreadPoolExecutor(max_workers=1) as worker:
        reference = worker.submit(reference_history, simulation, final)
        with open_game(game, "--generation-inspector", "--seed", SEED, "--save-checkpoint", checkpoint) as client:
            discover(client)
            readings = opening_history(client)
            first = marker(readings[-1][1], FIRST_MARKER)
            client.step(CHECKPOINT_SECONDS - EARLY_YEARS[-1] * SECONDS_PER_YEAR)
            partial = client.step(0.125)
            assert partial["elapsedClock"] == dict(epochSeconds=CHECKPOINT_SECONDS, localSeconds=0.125)
            saved, cuts = survey(client, partial)
            opened = marker(saved[FIRST_MARKER], FIRST_MARKER)
            save(client, client.call("game_get_state"))
            live, (evolved, final_cuts) = continuation(client)

    with open_game(game, "--generation-inspector", "--load-checkpoint", checkpoint, "--resident-blocks", "1") as client:
        discover(client)
        restored = client.call("game_get_state")
        for field in ("seed", "snapshotRevision", "elapsedClock", "cellCount"):
            assert restored[field] == partial[field], (field, restored[field], partial[field])
        assert survey(client, restored) == (saved, cuts), "Fault section changed on cold restart"
        later = client.step(SECONDS_PER_YEAR)
        assert later["elapsedClock"] == dict(epochSeconds=CHECKPOINT_SECONDS + SECONDS_PER_YEAR, localSeconds=0.125)
        advanced = probe(client, later, FIRST_MARKER)["faults"]
        assert marker(advanced, FIRST_MARKER)["openingMeters"] != opened["openingMeters"], advanced
        resumed, repeated = continuation(client)
        assert resumed["elapsedClock"] == live["elapsedClock"] and repeated == (evolved, final_cuts)

    readings.extend(((partial, saved[FIRST_MARKER]), (later, advanced), (live, evolved[FIRST_MARKER])))
    for (state, faults), expected in zip(readings, reference.result(), strict=True):
        compare_query(state, faults, expected)
    for state, survey_readings, path in ((partial, saved, checkpoint), (live, evolved, final)):
        for index in SITES[1:]:
            expected, = query(simulation, index, "--load-checkpoint", path)
            compare_query(state, survey_readings[index], expected)

    closed = marker(evolved[FIRST_MARKER], FIRST_MARKER)
    for field in ("firstFailure", "lengthMeters", "depthMeters"):
        assert first[field] == opened[field] == closed[field], (field, first[field], opened[field], closed[field])
    assert opened["insideOpening"] and opened["openingMeters"] > 0
    assert closed["openingMeters"] == 0 and closed["normalStressPascals"] < 0 and not closed["insideOpening"]
    assert marker(evolved[PERSISTENT_MARKER], PERSISTENT_MARKER)["openingMeters"] > 0
    for index in SITES:
        witnessed = CROSSING[1] if index == CROSSING[2] else index
        before, after = (marker(result[index], witnessed) for result in (saved, evolved))
        assert before["firstFailure"] == after["firstFailure"] and before["originMeters"] != after["originMeters"]
        assert before["axes"][2] != after["axes"][2] and before["axes"][0] != after["axes"][0], index
        assert after["accumulatedSlipMeters"] > before["accumulatedSlipMeters"], index
    onset = float(seconds(first["firstFailure"]) / SECONDS_PER_YEAR)
    print(f"Seed {SEED}, marker {FIRST_MARKER} first failed at {onset:.3f} years, "
          f"{opened['openingMeters']:.6f} m open at 100,000 years + 0.125 s, closed at generation end + 0.125 s. "
          f"Marker 5658 slipped {marker(evolved[5658], 5658)['accumulatedSlipMeters']:.6f} m. "
          f"Sections, crossing {CROSSING}, restart, continuation and command-line readings agree.")


if __name__ == "__main__":
    start = time.monotonic()
    output = Path(".out/454-socket").resolve()
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output) as directory:
        verify_faults(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(directory))
    print(f"Fault verification passed in {time.monotonic() - start:.2f} s")
