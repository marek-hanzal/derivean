"""Sample a surveyed entrance on foot from a paused surface pose. The caller chooses the site and bearing."""

import math

from verify_player_controls_mcp import control

VOXEL_METERS = 0.125
# The Jolt shape has 15 mm skin and 1 mm contact tolerance.
CONTACT_METERS = 0.016


def under_roof(player):
    column = player["voxelColumn"]
    feet = player["groundElevationMeters"] + player["altitudeMeters"]
    top = column["topLayer"] * VOXEL_METERS
    if feet >= top - CONTACT_METERS:
        return False
    assert "floorLayer" in column and "ceilingLayer" in column, (feet, top, "m", column)
    floor = column["floorLayer"] * VOXEL_METERS
    ceiling = column["ceilingLayer"] * VOXEL_METERS
    assert floor < ceiling < top, column
    assert feet >= floor - CONTACT_METERS, (feet, floor, "m", column)
    assert feet + player["heightMeters"] <= ceiling + CONTACT_METERS, (feet, ceiling, "m", player)
    return True


def walk_under_roof(client, state, yaw_degrees, distance_meters):
    """Walk a short, straight, single-chart route from outside. Return the confirmed samples for inspection."""
    assert math.isfinite(distance_meters) and distance_meters > 0
    start = control(client, state, yawDegrees=yaw_degrees, pitchDegrees=0, flying=False)
    player = start["player"]
    assert not under_roof(player) and player["heightMeters"] > 0 and player["radiusMeters"] > 0
    east, south = player["chartMeters"]
    heading = player["yawRadians"]
    # Two 1/128 s intervals cover less than a voxel at walk speed. Adjust the axis to land on the nominal length.
    seconds = 2 / 128
    stride = player["walkMetersPerSecond"] * seconds
    assert 0 < stride < VOXEL_METERS
    count = math.ceil(distance_meters / stride)
    axis = distance_meters / (count * stride)
    samples = [start]
    first_covered = None
    longest_covered = 0
    previous = 0
    for _ in range(count):
        result = control(client, samples[-1], seconds, forward=axis)
        samples.append(result)
        current = result["player"]
        assert not current["flying"]
        offset_east = current["chartMeters"][0] - east
        offset_south = current["chartMeters"][1] - south
        along = offset_east * math.sin(heading) - offset_south * math.cos(heading)
        across = offset_east * math.cos(heading) + offset_south * math.sin(heading)
        assert abs(across) <= VOXEL_METERS and -CONTACT_METERS <= along - previous < VOXEL_METERS, current
        previous = along
        if under_roof(current):
            if first_covered is None:
                first_covered = along
            longest_covered = max(longest_covered, along - first_covered)
        else:
            first_covered = None
    # A single point at a lip is insufficient. Require measured travel under the roof by a full body width.
    assert longest_covered >= 2 * player["radiusMeters"], (longest_covered, "m under cover", player["radiusMeters"])
    assert abs(previous - distance_meters) <= VOXEL_METERS, (previous, distance_meters, "m")
    return samples
