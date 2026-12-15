"""Cross-check motion on a committed planet through its public socket readings."""

from fractions import Fraction
import math
from pathlib import Path

from verify_planet_boundary import IDENTITY


LAYERS = {"pressureAcceleration": "m/s²", "gravityAcceleration": "m/s²",
          "resultantAcceleration": "m/s²", "speed": "m/s"}
MAXIMUM_FIELDS = ("meanVelocityMetersPerSecond", "pressureAccelerationMetersPerSecondSquared",
                  "gravityAccelerationMetersPerSecondSquared", "resultantAccelerationMetersPerSecondSquared")
OWNER_VECTORS = (*MAXIMUM_FIELDS, "linearMomentumKilogramMetersPerSecond")
WORK_FIELDS = {"pressureWorkJoules": "absolutePressureWorkJoules", "gravityWorkJoules": "absoluteGravityWorkJoules"}
IMPULSE_FIELDS = ("pressureImpulseKilogramMetersPerSecond", "gravityImpulseKilogramMetersPerSecond")


def finite_number(value):
    return type(value) in (float, int) and math.isfinite(value)


def checked_vector(record, field):
    vector = record[field]
    assert isinstance(vector, list) and len(vector) == 3 and all(map(finite_number, vector)), (field, vector)
    return vector


def verify_length(magnitude, expected):
    # Independent norms can round products, additions and the square root differently.
    assert finite_number(magnitude) and magnitude >= 0, magnitude
    assert math.isclose(magnitude, expected, rel_tol=4 * math.ulp(1.0)), (magnitude, expected)


def verify_vectors(reading):
    assert reading["occupied"], reading
    for field in (*OWNER_VECTORS, "velocityMetersPerSecond", "accelerationMetersPerSecondSquared"):
        checked_vector(reading, field)
    pressure = reading["pressureAccelerationMetersPerSecondSquared"]
    gravity = reading["gravityAccelerationMetersPerSecondSquared"]
    resultant = [first + second for first, second in zip(pressure, gravity)]
    assert reading["resultantAccelerationMetersPerSecondSquared"] == resultant, (reading, resultant, "m/s²")
    mass = reading["massKilograms"]
    assert finite_number(mass) and mass > 0, reading
    expected = [momentum / mass for momentum in reading["linearMomentumKilogramMetersPerSecond"]]
    assert reading["meanVelocityMetersPerSecond"] == expected, (reading, expected, "m/s")


def verify_work(work, scope):
    assert work["availability"] == "available" and work["scope"] == scope, work
    for field in WORK_FIELDS:
        assert finite_number(work[field]), (field, work)
    for field in IMPULSE_FIELDS:
        checked_vector(work, field)


def read_motion(client, state, previous=None):
    arguments = {} if previous is None else {"previous": previous["cursor"]}
    report = client.call("game_get_planet_diagnostics", arguments)
    assert report["worldAvailable"] is True, report
    assert report["cursor"] == {key: state[key] for key in ("runIdentity", "revision", "timeMode")}, report
    assert report["continuity"] == {"status": "untracked" if previous is None else "adjacent"}, report
    instant = report["instant"]
    assert instant["step"] == state["step"] and instant["elapsedSeconds"] == state["elapsedSeconds"], instant
    inventory = instant["inventory"]
    assert inventory["motion"]["availability"] == "available", inventory
    material = inventory["material"]
    assert material["materialOwnerCount"] == str(state["pointCount"]), material
    # The dry inventory contains both constituents. An individual site can have different shares.
    components = material["componentMasses"]
    assert [row["component"] for row in components] == [2, 3], material
    assert all(finite_number(row["massKilograms"]) and row["massKilograms"] > 0 for row in components), material
    for field in ("massKilograms", "internalEnergyJoules"):
        assert finite_number(material[field]) and material[field] == state[field], (field, material, state)
    return report


def verify_initial_motion(client, state):
    query = client.call("game_query")
    verify_vectors(query["reading"])
    for field in ("velocityMetersPerSecond", "meanVelocityMetersPerSecond", "linearMomentumKilogramMetersPerSecond"):
        assert query["reading"][field] == [0, 0, 0], query
    assert query["lastIntervalWork"] == {"availability": "unavailable", "reason": "noConfirmedMotion"}, query
    report = read_motion(client, state)
    assert report["instant"]["inventory"]["resolvedMotion"]["kineticEnergyJoules"] == 0, report
    assert report["lastInterval"] == {"availability": "unavailable", "reason": "initialBoundary"}, report
    return report


def verify_vacuum_motion(query):
    reading = query["reading"]
    assert not reading["occupied"] and math.hypot(*checked_vector(reading, "accelerationMetersPerSecondSquared")) > 0
    assert all(field not in reading for field in (*OWNER_VECTORS, "velocityMetersPerSecond")), reading
    assert "lastIntervalWork" not in query, query


def verify_owner_work(client, query, interval):
    reading = query["reading"]
    verify_vectors(reading)
    work = query["lastIntervalWork"]
    verify_work(work, "committedMaterialOwner")
    assert work["point"] == reading["point"], work
    assert work["start"] == interval["start"] and work["end"] == interval["end"], work
    for field, magnitude in WORK_FIELDS.items():
        bound = interval["motion"]["work"][magnitude]
        assert abs(work[field]) <= bound, (field, work[field], bound, "J")
    # Both sites belong to one owner. Velocity at a particular XYZ can vary across that owner.
    center = [math.fsum(axis) / 4 for axis in zip(*reading["cornersMeters"])]
    interior = client.call("game_query", {"positionMeters": center})
    assert all(interior[key] == query[key] for key in (*IDENTITY, "lastIntervalWork")), (query, interior)
    verify_vectors(interior["reading"])
    for field in ("point", *OWNER_VECTORS):
        assert interior["reading"][field] == reading[field], (field, interior, reading)


def verify_interval(client, start, end, initial_report):
    report = read_motion(client, end, initial_report)
    interval = report["lastInterval"]
    assert interval["availability"] == "available", interval
    for key, state in (("start", start), ("end", end)):
        assert interval[key] == {field: state[field] for field in IDENTITY}, interval
    before = initial_report["instant"]["inventory"]
    after = report["instant"]["inventory"]
    potential = after["gravitationalPotentialEnergy"]["joules"] - before["gravitationalPotentialEnergy"]["joules"]
    assert interval["gravitationalPotentialEnergyChange"]["joules"] == potential, (interval, potential, "J")
    balance = interval["endpointBalance"]
    assert balance["availability"] == "available", balance
    original = start["internalEnergyJoules"]
    final = end["internalEnergyJoules"]
    # The state rounds the two totals separately. The endpoint reduction rounds their difference.
    tolerance = math.ulp(original) + math.ulp(final) + math.ulp(final - original)
    change = balance["internalEnergyJoules"]
    assert abs(change - (final - original)) <= tolerance, (change, final - original, tolerance, "J")
    kinetic = after["resolvedMotion"]["kineticEnergyJoules"]
    assert finite_number(kinetic) and kinetic > 0 and balance["resolvedKineticEnergyJoules"] == kinetic, balance
    motion = interval["motion"]
    assert motion["availability"] == "available" and motion["scope"] == "committedRootMotion", motion
    substeps = motion["substeps"]
    assert isinstance(substeps, str) and substeps == interval["execution"]["acceptedIntervals"], motion
    assert str(int(substeps)) == substeps and int(substeps) > 0, motion
    duration = Fraction(end["elapsedSeconds"]) - Fraction(start["elapsedSeconds"])
    assert motion["durationSeconds"] == str(duration) and motion["coveredSeconds"] == float(duration), motion
    assert 0 < motion["shortestSubstepSeconds"] <= motion["longestSubstepSeconds"] <= motion["coveredSeconds"], motion
    displacement = motion["maximumCornerDisplacement"]
    assert displacement["availability"] == "available", displacement
    assert 0 <= displacement["corner"] < 4 and 0 <= displacement["point"] < end["pointCount"], displacement
    distance = math.dist(checked_vector(displacement, "startMeters"), checked_vector(displacement, "endMeters"))
    assert distance > 0, displacement
    verify_length(displacement["distanceMeters"], distance)
    totals = motion["work"]
    verify_work(totals, "committedOwnerIntegrals")
    for field, magnitude in WORK_FIELDS.items():
        assert finite_number(totals[magnitude]) and abs(totals[field]) <= totals[magnitude], totals
    accounting = motion["balance"]
    assert accounting["availability"] == "available" and accounting["scope"] == "committedMotionBalance", accounting
    exchange = accounting["energyExchangeJoules"]
    allowance = accounting["energyAllowanceJoules"]
    residual = accounting["energyResidualJoules"]
    assert all(map(finite_number, (exchange, allowance, residual))), accounting
    # MCP omits each owner's S05 load impulse. The two work sums still bound the scale in docs/motion-monitor.md.
    pressure_work = totals["absolutePressureWorkJoules"]
    gravity_work = totals["absoluteGravityWorkJoules"]
    assert pressure_work <= exchange <= max(pressure_work, gravity_work), (pressure_work, exchange, gravity_work, "J")
    assert exchange > 0 and allowance == 0.001 * exchange, accounting
    assert abs(residual) <= allowance, accounting
    return report


def verify_maxima(client, state, motion):
    # The peak of each quantity can belong to a different owner. Resolve each independently.
    for field in (*MAXIMUM_FIELDS, "cornerVelocityMetersPerSecond"):
        maximum = motion[field]
        vector = checked_vector(maximum, "vector")
        verify_length(maximum["magnitude"], math.hypot(*vector))
        probe = client.call("game_query", {"positionMeters": checked_vector(maximum, "centroidMeters")})
        assert all(probe[key] == state[key] for key in IDENTITY), probe
        reading = probe["reading"]
        assert reading["point"] == maximum["point"], (field, reading, maximum)
        if field in MAXIMUM_FIELDS:
            assert reading[field] == vector, (field, reading, maximum)
        else:
            # At a shared vertex a direct XYZ query could legitimately return another owner.
            corner = maximum["corner"]
            assert type(corner) is int and 0 <= corner < 4, maximum
            assert reading["cornersMeters"][corner] == checked_vector(maximum, "cornerMeters"), (reading, maximum)


def verify_motion_layers(client, state, report):
    client.call("game_set_view", {"screen": [0.5, 0.5], "section": True, "inspectorVisible": True})
    selected = client.call("game_query")
    assert all(selected[key] == state[key] for key in IDENTITY), selected
    verify_owner_work(client, selected, report["lastInterval"])
    verify_maxima(client, state, report["instant"]["inventory"]["motion"])
    for layer, unit in LAYERS.items():
        client.call("game_set_view", {"layer": layer})
        image = client.call("game_screenshot")
        assert Path(image["path"]).read_bytes().startswith(b"\x89PNG"), image
        assert image["view"]["section"] and image["view"]["layer"] == layer, image
        assert image["scale"]["unit"] == unit, image["scale"]
        presented = client.call("game_get_state")["presented"]
        for sample in (image, presented, client.call("game_query")):
            assert sample["view"] == image["view"], sample
            assert all(sample[key] == selected[key] for key in (*IDENTITY, "reading")), (layer, sample, selected)
    repeated = client.call("game_get_planet_diagnostics", {"previous": report["cursor"]})
    assert repeated == {**report, "continuity": {"status": "unchanged"}}, (report, repeated)
