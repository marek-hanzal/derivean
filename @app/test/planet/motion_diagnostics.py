"""Cross-check S10 diagnostic coverage, maxima, changes, owner work and root balances."""

from fractions import Fraction
import math

from boundaries import query_reply
from diagnostic_archives import close_inventory, motion_terms
from motion_material import GRAVITY, MEAN, PRESSURE, RESULTANT, check_trace, vector
from planet_interfaces import centroid
from voxel_surface import coordinate_tolerance

CORNER = "cornerVelocityMetersPerSecond"


def check_maxima(observed, points):
    assert observed["availability"] == "available" and observed["scope"] == "maximumMagnitudeAcrossMaterialOwners"
    for field in (MEAN, CORNER, PRESSURE, GRAVITY, RESULTANT):
        maximum = observed[field]
        assert 0 <= maximum["point"] < len(points), maximum
        point = points[maximum["point"]]
        center = centroid(point.corners)
        assert math.dist(maximum["centroidMeters"], center) <= coordinate_tolerance(*point.corners), maximum
        close_inventory(field, "magnitude", maximum["magnitude"], math.hypot(*vector(maximum, "vector")))
    maximum_mean = maximum_corner = 0
    for index, point in enumerate(points):
        mass = math.fsum(value for _, value in point.components)
        mean = [value / mass for value in point.momentum]
        maximum_mean = max(maximum_mean, math.hypot(*mean))
        if observed[MEAN]["point"] == index:
            assert observed[MEAN]["vector"] == mean, (mean, observed[MEAN])
        terms = motion_terms(point)
        next(terms)  # Integral at the centroid was checked with the owner mean.
        for corner, position in enumerate(point.corners):
            deviation = next(terms)[1] if point.momentum_gradients else (0, 0, 0)
            velocity = [(value + delta) / mass for value, delta in zip(point.momentum, deviation)]
            maximum_corner = max(maximum_corner, math.hypot(*velocity))
            peak = observed[CORNER]
            if peak["point"] == index:
                assert 0 <= peak["corner"] < 4, peak
                if peak["corner"] == corner:
                    assert tuple(peak["cornerMeters"]) == position, peak
                    for actual, expected in zip(peak["vector"], velocity):
                        close_inventory(index, "corner velocity m/s", actual, expected, scale=maximum_corner)
    close_inventory("planet", "maximum mean speed m/s", observed[MEAN]["magnitude"], maximum_mean)
    close_inventory("planet", "maximum corner speed m/s", observed[CORNER]["magnitude"], maximum_corner)


def check_peak_queries(game, state, observed, points):
    for field in (MEAN, PRESSURE, GRAVITY, RESULTANT):
        maximum = observed[field]
        reading = query_reply(game, state, positionMeters=maximum["centroidMeters"])["reading"]
        check_trace(reading, points)
        assert reading["point"] == maximum["point"] and reading[field] == maximum["vector"], (field, reading, maximum)


def check_displacement(displacement, before, after):
    assert displacement["availability"] == "available", displacement
    point, corner = displacement["point"], displacement["corner"]
    assert 0 <= point < len(after) and 0 <= corner < 4, displacement
    assert tuple(displacement["endMeters"]) == after[point].corners[corner], displacement
    close_inventory(point, "corner displacement m", displacement["distanceMeters"],
                    math.dist(displacement["startMeters"], displacement["endMeters"]))
    # The initial private split is absent from the preceding archive. Use all unchanged owner slots as a lower bound.
    matched = [(earlier, later) for earlier, later in zip(before, after) if earlier.components == later.components]
    if point < len(before) and before[point].components == after[point].components:
        assert tuple(displacement["startMeters"]) == before[point].corners[corner], displacement
    greatest = max((math.dist(first, second) for earlier, later in matched
                    for first, second in zip(earlier.corners, later.corners)), default=0.0)
    if len(matched) == len(after):
        close_inventory("planet", "maximum displacement m", displacement["distanceMeters"], greatest)
    else:
        assert displacement["distanceMeters"] + 4 * math.ulp(greatest) >= greatest, displacement


def check_motion_interval(interval, counts):
    motion = interval["motion"]
    assert motion["availability"] == "available" and motion["scope"] == "committedRootMotion", motion
    duration = Fraction(interval["end"]["elapsedSeconds"]) - Fraction(interval["start"]["elapsedSeconds"])
    assert duration > 0 and str(duration) == motion["durationSeconds"] and float(duration) == motion["coveredSeconds"], motion
    count = counts["acceptedIntervals"]
    # Each S03 time cut replaces one pending interval by two. PlanetBindings counts a cut
    # even when the stability limit prevented trialMotion from running.
    cuts = counts["subdivisions"]
    assert count == cuts + 1 and motion["substeps"] == str(count), (counts, motion)
    assert motion["rejectedSubsteps"] == str(cuts), (counts, motion)
    shortest, longest = motion["shortestSubstepSeconds"], motion["longestSubstepSeconds"]
    assert 0 < shortest <= float(duration / count) <= longest <= float(duration), motion
    assert 0 <= motion["maximumRelativeError"] <= 0.001, motion
    vector(motion, "centerOfMassDisplacementMeters")
    work = motion["work"]
    assert work["availability"] == "available" and work["scope"] == "committedOwnerIntegrals", work
    for name in ("Pressure", "Gravity"):
        assert abs(work[name.lower() + "WorkJoules"]) <= work["absolute" + name + "WorkJoules"] < math.inf, work
        vector(work, name.lower() + "ImpulseKilogramMetersPerSecond")
    balance = motion["balance"]
    assert balance["availability"] == "available" and balance["scope"] == "committedMotionBalance", balance
    for field in ("momentumResidualKilogramMetersPerSecond", "angularMomentumResidualKilogramSquareMetersPerSecond",
                  "centerOfMassResidualMeters"):
        vector(balance, field)
    exchange = max(work["absolutePressureWorkJoules"], work["absoluteGravityWorkJoules"])
    assert balance["energyExchangeJoules"] == exchange, balance
    internal, kinetic, potential = (balance[field + "EnergyChangeJoules"] for field in ("internal", "kinetic", "potential"))
    residual = math.fsum((internal, kinetic, potential))
    close_inventory("energy", "residual J", balance["energyResidualJoules"], residual,
                    scale=abs(internal) + abs(kinetic) + abs(potential))
    allowance = balance["energyAllowanceJoules"]
    assert abs(balance["energyResidualJoules"]) <= allowance < math.inf, balance
    if exchange:
        assert allowance == 0.001 * exchange, balance
    # Compare independently rounded work and endpoint differences using the published global budget.
    rounding = 16 * math.ulp(exchange)
    assert abs(kinetic + work["pressureWorkJoules"] - work["gravityWorkJoules"]) <= allowance + rounding, motion
    assert abs(internal - work["pressureWorkJoules"]) <= allowance + rounding, motion
    assert abs(potential + work["gravityWorkJoules"]) <= allowance + rounding, motion
