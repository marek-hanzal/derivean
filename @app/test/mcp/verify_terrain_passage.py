"""Replay a measured seed-42 joint in a finished world. Keep long live histories out of the CPU suites."""

import math
import sys

from mcp_client import discover, open_game
from verify_checkpoint_mcp import identify
from verify_player_passage_mcp import under_roof, walk_under_roof
from verify_surface_mcp import verify_player_ground
from verify_voxel_journey import compare_query, observe

MARKER = 10154
CELL = 10196
RADIUS = 6371000.0
VOXEL = 0.125


def location(trace, distance):
    normal, _, upward = trace["axes"]
    across = distance / RADIUS
    radial = math.sqrt(1 - across**2)
    first, second, third = (radial * up + across * horizontal for up, horizontal in zip(upward, normal))
    return dict(latitudeDegrees=math.degrees(math.asin(second)),
                longitudeDegrees=math.degrees(math.atan2(-third, first)))


def normal_bearing(trace):
    normal, strike, _ = trace["axes"]
    # Strike is up cross normal. The two components share a factor of cos(latitude).
    return math.degrees(math.atan2(strike[1], normal[1]))


def equivalent(height):
    return height + height**2 / RADIUS + height**3 / (3 * RADIUS**2)


def section(client, state, trace):
    depth = trace["depthMeters"]
    throw = trace["verticalSlipMeters"]
    overlap = depth - abs(throw)
    mean = trace["openingMeters"] * overlap / trace["lengthMeters"]
    mouth = mean * overlap / depth
    base = 2 * mean - mouth
    assert 2.1 < mouth < 2.2 and 4.0 < base < 4.1, (mouth, base, "m")
    # Probe halfway down the current fault, independently of the reconstructed terrain.
    height = math.hypot(*trace["originMeters"]) - RADIUS - depth / 2
    profiles = []
    for index in range(-32, 33):
        distance = index * VOXEL
        site = dict(**location(trace, distance), depthMeters=-height)
        volume = observe(client, state, site)["volume"]
        terrain = volume["terrain"]
        assert terrain["faultMarkerIndex"] == MARKER, site
        slot = 2 * abs(distance) < mouth
        covered = mouth <= 2 * abs(distance) < base
        assert (terrain["floorHeightMeters"] is not None) == covered, (site, terrain)
        expected_rock = not slot
        if covered:
            expected = overlap * (base - 2 * abs(distance)) / (base - mouth)
            actual = equivalent(terrain["ceilingHeightMeters"]) - equivalent(terrain["floorHeightMeters"])
            # Geographic round trip over an Earth radius, amplified by the steep roof gradient.
            assert abs(actual - expected) < 1e-6, (site, actual, expected, "m")
            expected_rock = equivalent(height) - equivalent(terrain["floorHeightMeters"]) >= expected
        assert terrain["containsPoint"] == expected_rock, (site, terrain)
        if slot:
            assert terrain["surfaceHeightMeters"] < height, terrain
        profiles.append(terrain)
    # The inclined ceiling must cross the probe level on both banks.
    for bank in (profiles[:32], profiles[33:]):
        occupancy = {point["containsPoint"] for point in bank if point["floorHeightMeters"] is not None}
        assert occupancy == {False, True}, (height, "m", occupancy)
    return profiles


def verify_faces(client, state, trace, profiles, simulation, archive):
    distance = 1.875
    ray = location(trace, distance)
    profile = profiles[32 + int(distance / VOXEL)]
    for name in ("floorHeightMeters", "ceilingHeightMeters", "surfaceHeightMeters"):
        cut = profile[name]
        for offset in (-VOXEL, 0, VOXEL):
            site = dict(**ray, depthMeters=-cut - offset)
            reading = observe(client, state, site)
            volume = reading["volume"]
            assert volume["terrain"][name] == cut
            assert volume["terrain"]["containsPoint"] == ((offset < 0) != (name == "ceilingHeightMeters"))
            if offset == 0:
                voxel = volume["voxel"]
                assert {share["state"] for share in voxel["shares"]} == {"empty", "single"}, site
                assert sum(contact["areaSquareMeters"] for contact in voxel["contacts"]) > 0
                compare_query(simulation, ["--load-checkpoint", archive], site, [reading])


def enter(client, state, trace, offset):
    visited = client.call("game_visit_surface", dict(**identify(state), **location(trace, offset),
                                                   yawDegrees=normal_bearing(trace), pitchDegrees=0))
    assert visited["elapsedClock"] == state["elapsedClock"]
    verify_player_ground(client, visited)
    return visited


def verify_passage(game, simulation, archive):
    previous = None
    for attempt in range(2):
        with open_game(game, "--generation-inspector", "--load-checkpoint", archive) as client:
            discover(client)
            state = client.call("game_get_state")
            assert int(state["seed"]) == 42 and state["planetRadiusMeters"] == RADIUS
            assert state["elapsedClock"] == {"epochSeconds": 144155116800000000, "localSeconds": 0}
            cell = observe(client, state, dict(cellIndex=CELL, depthMeters=750))
            assert cell["volume"]["lava"]["deposits"] == [], (MARKER, CELL)
            trace, = [record for record in cell["volume"]["faults"]["traces"] if record["markerIndex"] == MARKER]
            assert trace["cellIndex"] == CELL
            if not attempt:
                profiles = section(client, state, trace)
                verify_faces(client, state, trace, profiles, simulation, archive)
            # Arrive from each side, discard the region and return. Then repeat in a cold process.
            for offset in (-40., 40., 24000.):
                enter(client, state, trace, offset)
                placed = enter(client, state, trace, 0.)
                player = placed["player"]
                signature = tuple(player[key] for key in ("voxelColumn", "groundCoordinates",
                                                           "groundElevationMeters", "footVoxel", "chartMeters"))
                assert previous is None or signature == previous, (attempt, offset)
                previous = signature
            # The oblique route has enough travel under rock to cover a whole body width.
            samples = walk_under_roof(client, placed, normal_bearing(trace) + 75, 5.875)
            covered = [sample for sample in samples if under_roof(sample["player"])]
            assert under_roof(samples[-1]["player"])
            for sample in (covered[0], covered[-1]):
                assert sample["player"]["groundElevationMeters"] == player["groundElevationMeters"]
            verify_player_ground(client, samples[-1])
            distance = math.dist(*(sample["player"]["chartMeters"] for sample in (covered[0], covered[-1])))
            print(f"Seed 42, joint {MARKER}, run {attempt+1}, {len(covered)}/{len(samples)} samples under rock, "
                  f"{distance:.6f} m between the first and last covered positions")


if __name__ == "__main__":
    verify_passage(*sys.argv[1:])
