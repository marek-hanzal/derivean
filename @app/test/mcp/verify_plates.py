"""Cross-check a moving silicate column and its two-sided contacts through the game socket and CLI."""

from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import subprocess
import sys
import time

from mcp_client import discover, open_game
from verify_faults import seconds
from verify_planet_material_mcp import CORE_DEPTH_METERS, DENSITY, PARTIAL_MELT_DEPTH_METERS, SILICATE_CUTS_METERS
from verify_surface_mcp import verify_snapshot
from verify_thermal_evolution import verify_mantle_flow

SEED = "42"
# Stop at the thermal anchor before 100,000 Julian years to observe the marker before its last move.
OPENING_SECONDS = 3_023_656_976_384
TARGETS = (0, 4, OPENING_SECONDS, 100_000 * 31_557_600)


def scale(vector, factor):
    return [component * factor for component in vector]


def difference(second, first):
    return [after - before for after, before in zip(second, first, strict=True)]


def cross(first, second):
    first_x, first_y, first_z = first
    second_x, second_y, second_z = second
    return (first_y * second_z - first_z * second_y, first_z * second_x - first_x * second_z,
            first_x * second_y - first_y * second_x)


def dot(first, second):
    return math.fsum(left * right for left, right in zip(first, second, strict=True))


def unit(vector):
    return scale(vector, 1 / math.hypot(*vector))


def check(site, quantity, actual, expected, magnitude):
    # Bound accumulated binary64 roundoff in normalization, products and projections by the input
    # scale. A fixed absolute epsilon would accept stationary rock at the late, very low speeds.
    tolerance = 32 * math.ulp(magnitude)
    error = math.dist(actual, expected) if isinstance(expected, (list, tuple)) else abs(actual - expected)
    assert math.isfinite(tolerance) and error <= tolerance, (site, quantity, actual, expected, tolerance)


def verify_layer(cell, layer, radius, radial_speed):
    site = cell["cellIndex"], cell["observedClock"], layer["silicateLayer"]
    assert layer["radiusMeters"] == radius and 0 <= layer["strainRatePerSecond"] < math.inf, site
    rotation = layer["angularVelocityRadiansPerSecond"]
    velocity = layer["tangentVelocityMetersPerSecond"]
    speed = math.hypot(*velocity)
    assert speed > 0 and math.isfinite(speed), (site, velocity, "m/s")
    check(site, "tangent m/s", velocity, cross(rotation, scale(cell["unitDirection"], radius)),
          math.hypot(*rotation) * radius)
    check(site, "speed m/s", layer["tangentSpeedMetersPerSecond"], speed, speed)
    check(site, "direction", layer["tangentDirectionUnit"], unit(velocity), 1)
    check(site, "outward m/s", layer["outwardVelocityMetersPerSecond"], radial_speed, abs(radial_speed))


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
    assert plates["surface"]["silicateLayer"] == len(SILICATE_CUTS_METERS)
    uplift = volume["surfaceHeightMeters"] - flow["openingHeightMeters"]
    verify_layer(cell, plates["surface"], radius, uplift / duration)
    layer = plates["layer"]
    assert layer["silicateLayer"] == flow["silicateLayer"]
    if volume["depthMeters"] != PARTIAL_MELT_DEPTH_METERS:
        assert layer == plates["surface"]
        return
    # Integrate continuity to the radial midpoint. Flux is linear in swept sector volume,
    # and the lower face's outward sign points towards the core.
    inner, outer = volume["innerRadiusOnRayMeters"], volume["outerRadiusOnRayMeters"]
    middle = (inner + outer) / 2
    fraction = (middle**3 - inner**3) / (outer**3 - inner**3)
    lower, upper = flow["outwardMassKilograms"][4:]
    mass = fraction * upper - (1 - fraction) * lower
    area = cell["areaSquareMeters"] * (middle / radius)**2
    assert layer["silicateLayer"] < plates["surface"]["silicateLayer"]
    assert layer["tangentVelocityMetersPerSecond"] != plates["surface"]["tangentVelocityMetersPerSecond"]
    verify_layer(cell, layer, middle, mass / (area * DENSITY["silicate"] * duration))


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
    if seconds(state["elapsedClock"]) == 0:
        assert "plates" not in sample and "plates" not in volume
    else:
        assert sample["plates"] == volume["plates"], (index, depth, state["elapsedClock"])
        if depth <= CORE_DEPTH_METERS:
            verify_mantle_flow(cell)
            verify_column(cell)
    return cell


def contact_frame(cell, side):
    # Intersect the actual lateral face planes to recover the arc ends independently of the survey.
    normals = {part["side"]: unit(part["outwardAreaVectorSquareMeters"]) for part in cell["volume"]["faceParts"]}
    normal = normals[side]
    ends = []
    for other in ((2, 3) if side < 2 else (0, 1)):
        direction = unit(cross(normal, normals[other]))
        ends.append(direction if dot(direction, cell["unitDirection"]) > 0 else scale(direction, -1))
    up = unit([left + right for left, right in zip(*ends, strict=True)])
    return up, normal, cross(up, normal), 2 * math.asin(math.dist(*ends) / 2)


def verify_contact(cell, side, neighbor):
    first, second = sorted((cell, neighbor), key=lambda reading: reading["cellIndex"])
    face = cell["volume"]["plates"]["interfaces"][side]
    site = first["cellIndex"], second["cellIndex"], cell["observedClock"]
    radius = cell["volume"]["planetRadiusMeters"]
    velocities = []
    for name, owner, opposite in (("first", first, second), ("second", second, first)):
        local = face[name + "Side"]
        plates = owner["volume"]["plates"]
        assert face[name + "CellIndex"] == owner["cellIndex"] and face[name + "Region"] == plates["region"], site
        assert 0 <= local < 4 and owner["neighbors"][local]["cellIndex"] == opposite["cellIndex"], site
        assert plates["interfaces"][local] == face, (site, name, local, "reciprocal interface")
        assert plates["start"] == cell["volume"]["plates"]["start"], site
        # Bogusz et al. (2014), equation 1. Evaluate each local rotation at the same contact.
        rotation = plates["surface"]["angularVelocityRadiansPerSecond"]
        velocity = face[name + "VelocityMetersPerSecond"]
        check(site, name + " m/s", velocity, cross(rotation, face["pointMeters"]), math.hypot(*rotation) * radius)
        assert math.hypot(*velocity) > 0, (site, name, velocity, "m/s")
        velocities.append(velocity)
    up, normal, strike, angle = contact_frame(first, face["firstSide"])
    for field, expected in (("upUnit", up), ("normalUnit", normal), ("strikeUnit", strike)):
        check(site, field, face[field], expected, 1)
    check(site, "point m", face["pointMeters"], scale(up, radius), radius)
    check(site, "length m", face["lengthMeters"], angle * radius, radius)
    spacing = dot(difference(second["unitDirection"], first["unitDirection"]), normal) * radius
    check(site, "separation m", face["separationMeters"], spacing, radius)
    relative = difference(velocities[1], velocities[0])
    magnitude = max(math.hypot(*velocity) for velocity in velocities)
    for field, axis in (("separationMetersPerSecond", normal), ("slidingMetersPerSecond", strike)):
        check(site, field, face[field], dot(relative, axis), magnitude)


def verify_marker(opening, closing):
    index = closing["cellIndex"]
    plates = closing["volume"]["plates"]
    assert seconds(plates["start"]) == seconds(opening["observedClock"]) == OPENING_SECONDS
    previous, = opening["volume"]["plates"]["markers"]
    marker, = plates["markers"]
    assert previous["markerIndex"] == marker["markerIndex"] and previous["cellIndex"] == index
    assert 0 <= marker["markerIndex"] < closing["totalCellCount"]
    assert marker["openingCellIndex"] == marker["cellIndex"] == index
    start, end = marker["openingDirectionUnit"], marker["directionUnit"]
    assert start == previous["directionUnit"], (index, marker, previous)
    for direction in (start, end):
        check(index, "marker norm", math.hypot(*direction), 1, 1)
    radius = plates["surface"]["radiusMeters"]
    angle = scale(plates["surface"]["angularVelocityRadiansPerSecond"], plates["durationSeconds"])
    displacement = scale(difference(end, start), radius)
    expected = scale(cross(angle, start), radius)
    # For constant rotation the acceleration magnitude is at most radius times angular speed squared.
    # Bound the first-order Taylor remainder plus roundoff of both endpoint directions.
    tolerance = radius * (math.hypot(*angle)**2 / 2 + 16 * math.ulp(1.0))
    distance = math.hypot(*displacement)
    assert distance > tolerance and math.dist(displacement, expected) <= tolerance, (
        index, displacement, expected, tolerance, "m")
    return distance


def reference_history(binary, index):
    targets = [argument for target in TARGETS for argument in ("--at", f"{target}s")]
    command = [binary, "--seed", SEED, "--cell", str(index), "--depth", str(PARTIAL_MELT_DEPTH_METERS), *targets]
    result = subprocess.run(command, capture_output=True, timeout=600)
    assert result.returncode == 0, (command, result.stderr.decode(errors="replace"))
    return [json.loads(line) for line in result.stdout.splitlines()]


def verify_plates(game, simulation):
    with open_game(game, "--generation-inspector", "--seed", SEED) as client, ThreadPoolExecutor(1) as worker:
        discover(client)
        initial = client.call("game_get_state")
        width = initial["panelWidth"]
        index = width**2 - 1
        reference = worker.submit(reference_history, simulation, index)
        readings = []
        previous = 0
        for target in TARGETS:
            state = client.step(target - previous) if target else initial
            previous = target
            assert state["worldRunIdentifier"] == initial["worldRunIdentifier"] and state["seed"] == SEED
            assert seconds(state["elapsedClock"]) == target
            cell = probe(client, state, index, PARTIAL_MELT_DEPTH_METERS)
            readings.append(cell)
            if not target:
                continue
            plates = cell["volume"]["plates"]
            for depth, layer in ((750, plates["surface"]), (CORE_DEPTH_METERS + 0.125, None)):
                assert probe(client, state, index, depth)["volume"]["plates"] == dict(plates, layer=layer)
            corners = cell, probe(client, state, width - 1)
            for corner in corners:
                for side, neighbor in enumerate(corner["neighbors"]):
                    verify_contact(corner, side, probe(client, state, neighbor["cellIndex"]))
        # These panel corners sample both signs across seams and a connected pair beside an edge.
        contacts = [face for corner in corners for face in corner["volume"]["plates"]["interfaces"]]
        seams = [face for face in contacts if face["firstCellIndex"] // width**2 != face["secondCellIndex"] // width**2]
        for field in ("separationMetersPerSecond", "slidingMetersPerSecond"):
            values = [face[field] for face in seams]
            assert min(values) < 0 < max(values), (field, values, "across panel seams")
        assert any(face["firstRegion"] is not None and face["firstRegion"] == face["secondRegion"] for face in contacts)
        assert any(face["firstRegion"] != face["secondRegion"] for face in contacts)
        distance = verify_marker(*readings[-2:])
        for cell, expected in zip(readings, reference.result(), strict=True):
            for field in ("seed", "snapshotRevision", "cellIndex", "totalCellCount", "areaSquareMeters"):
                assert cell[field] == expected[field], (field, cell[field], expected[field])
            assert seconds(cell["observedClock"]) == seconds(expected["observedClock"])
            assert cell["volume"] == expected["volume"], (index, cell["observedClock"], "CLI volume mismatch")
        print(f"Seed {SEED}, marker {plates['markers'][0]['markerIndex']} moved {distance:.9g} m in "
              f"{plates['durationSeconds']:.0f} s. Contacts, depth and all {len(readings)} CLI snapshots agree.")


if __name__ == "__main__":
    start = time.monotonic()
    verify_plates(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
    print(f"Plate verification passed in {time.monotonic() - start:.2f} s")
