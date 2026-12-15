"""Cross-check the archived moving material against its committed XYZ reading."""

import math

from boundaries import query_reply
from diagnostic_archives import close_inventory, volume
from planet_interfaces import centroid
from voxel_surface import difference, dot

VELOCITY = "velocityMetersPerSecond"
MEAN = "meanVelocityMetersPerSecond"
MOMENTUM = "linearMomentumKilogramMetersPerSecond"
PRESSURE = "pressureAccelerationMetersPerSecondSquared"
GRAVITY = "gravityAccelerationMetersPerSecondSquared"
RESULTANT = "resultantAccelerationMetersPerSecondSquared"


def vector(group, key):
    values = group[key]
    assert len(values) == 3 and all(map(math.isfinite, values)), (key, values)
    return values


def check_trace(reading, points):
    point = points[reading["point"]]
    position = reading["positionMeters"]
    assert tuple(map(tuple, reading["cornersMeters"])) == point.corners, reading
    assert point.components == tuple((item["component"], item["massKilograms"]) for item in reading["components"]), reading
    assert point.energy == reading["internalEnergyJoules"] and tuple(vector(reading, MOMENTUM)) == point.momentum, reading
    size = volume(point.corners)
    mass = math.fsum(value for _, value in point.components)
    assert 0 < size < math.inf and mass == reading["massKilograms"], reading
    close_inventory(position, "volume m3", reading["volumeCubicMeters"], size)
    close_inventory(position, "density kg/m3", reading["densityKilogramsPerCubicMeter"], mass / size)
    mean = vector(reading, MEAN)
    actual = vector(reading, VELOCITY)
    center = centroid(point.corners)
    offset = difference(position, center)
    for axis, impulse in enumerate(point.momentum):
        assert mean[axis] == impulse / mass, (mean, impulse, mass)
        gradient = point.momentum_gradients.get(axis, (0, 0, 0))
        expected = (impulse + size * dot(gradient, offset)) / mass
        # Account for subtracting the rounded centroid before applying the gradient.
        scale = abs(mean[axis]) + size / mass * math.fsum(
            abs(slope) * (abs(value) + abs(origin)) for slope, value, origin in zip(gradient, position, center)
        )
        close_inventory(position, f"velocity {axis} m/s", actual[axis], expected, scale=scale)
    pressure = vector(reading, PRESSURE)
    gravity = vector(reading, GRAVITY)
    assert vector(reading, RESULTANT) == [left + right for left, right in zip(pressure, gravity)], reading


def check_work(reply, interval, observed):
    work = reply.get("lastIntervalWork")
    if interval["availability"] == "unavailable":
        assert work == {"availability": "unavailable", "reason": "noConfirmedMotion"}, work
        return
    assert work["availability"] == "available" and work["scope"] == "committedMaterialOwner", work
    assert work["point"] == reply["reading"]["point"], work
    for key in ("start", "end"):
        assert work[key] == interval[key], (work, interval[key])
    assert observed.setdefault(work["point"], work) == work, work
    for kind in ("Pressure", "Gravity"):
        limit = interval["motion"]["work"]["absolute" + kind + "WorkJoules"]
        assert abs(work[kind.lower() + "WorkJoules"]) <= limit < math.inf, (work, kind, limit)
    for field in ("pressureImpulseKilogramMetersPerSecond", "gravityImpulseKilogramMetersPerSecond"):
        vector(work, field)


def track_material(game, state, points, initial, interval, work):
    # S10 retains each owner's slot. A split changes its constituent masses.
    # An equal inventory in another slot cannot identify this material.
    tracked = {}
    for name in ("near", "far", "inside"):
        index = initial["views"][name]["point"]
        original = initial["points"][index]
        if points[index].layer != original.layer or points[index].components != original.components:
            continue
        position = centroid(points[index].corners)
        reply = query_reply(game, state, positionMeters=position)
        reading = reply["reading"]
        assert reading["point"] == index and reading["positionMeters"] == position, reading
        check_trace(reading, points)
        check_work(reply, interval, work)
        tracked[name] = {
            "reading": reading,
            "displacementMeters": difference(position, centroid(original.corners)),
            "volumeChangeCubicMeters": reading["volumeCubicMeters"] - initial["views"][name]["volumeCubicMeters"],
            "temperatureChangeKelvin": reading["temperatureKelvin"] - initial["views"][name]["temperatureKelvin"],
        }
    assert tracked, "No surviving probe inventory. Inspect remapped owner lineage."
    return tracked


def check_kinetic(before, after, amplitude):
    assert before["kineticEnergyJoules"] == 0, before
    energy = after["kineticEnergyJoules"]
    assert 0 <= energy < math.inf and (amplitude == 0 or energy > 0), (amplitude, energy)


def motion_difference(initial, middle):
    before, after = initial["views"], middle["views"]
    amplitude = initial["sample"]["mixingAmplitude"]
    check_kinetic(initial["inventory"], middle["inventory"], amplitude)
    if amplitude:
        assert any(any(item["displacementMeters"]) and item["volumeChangeCubicMeters"] != 0
                   and item["temperatureChangeKelvin"] != 0 for item in middle["material"].values()), middle["material"]
    for field in ("daylight", "longitudeRadians", "latitudeRadians", "zoom"):
        assert before["globe"]["view"][field] == after["globe"]["view"][field], field
    assert before["globe"]["viewport"] == after["globe"]["viewport"]
    return {
        "radialSurfaceChangeMeters": after["radiusMeters"] - before["radiusMeters"],
        "surfacePositionChangeMeters": difference(
            after["globe"]["reading"]["positionMeters"], before["globe"]["reading"]["positionMeters"]
        ),
        "surfaceVoxelBefore": before["local"]["voxel"]["coordinates"],
        "surfaceVoxelAfter": after["local"]["voxel"]["coordinates"],
    }


def check_selection(game, state, initial, points):
    # The pressure cut selected FIRST at k0. No intervening XYZ query may redirect it.
    reply = query_reply(game, state)
    tracked = reply["trackedMaterial"]
    reading = initial["views"]["near"]
    index = reading["point"]
    original = initial["points"][index]
    current = points[index]
    if current.components != original.components:
        assert tracked == {"availability": "unavailable", "reason": "materialOwnerChanged"}, tracked
        return tracked
    assert tracked["availability"] == "available" and tracked["runIdentity"] == state["runIdentity"], tracked
    assert tracked["point"] == index, tracked
    assert tuple((item["component"], item["massKilograms"]) for item in tracked["components"]) == original.components
    for key, sample, owner in (("start", initial["sample"], original), ("end", state, current)):
        observation = tracked[key]
        assert observation["revision"] == sample["revision"], observation
        assert math.dist(observation["centroidMeters"], centroid(owner.corners)) <= 8 * math.ulp(
            max(abs(value) for corner in owner.corners for value in corner)
        ), observation
        close_inventory(index, "volume m3", observation["volumeCubicMeters"], volume(owner.corners))
    assert tracked["start"]["temperatureKelvin"] == reading["temperatureKelvin"], tracked
    end = query_reply(game, state, positionMeters=tracked["end"]["centroidMeters"])["reading"]
    assert end["point"] == index and end["temperatureKelvin"] == tracked["end"]["temperatureKelvin"], end
    assert tracked["displacementMeters"] == difference(tracked["end"]["centroidMeters"], tracked["start"]["centroidMeters"])
    for delta, field in (("volumeChangeCubicMeters", "volumeCubicMeters"), ("temperatureChangeKelvin", "temperatureKelvin")):
        assert tracked[delta] == tracked["end"][field] - tracked["start"][field], tracked
    return tracked
