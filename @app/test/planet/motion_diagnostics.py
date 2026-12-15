"""Cross-check S10 diagnostic coverage, maxima, changes, owner work and root balances."""

from fractions import Fraction
import math

from archive_projection import measured_geometry
from boundaries import query_reply
from diagnostic_archives import close_inventory, motion_terms
from motion_balance import CORNER, check_balance
from motion_material import GRAVITY, MEAN, PRESSURE, RESULTANT, check_trace, check_work, vector
from planet_interfaces import centroid
from voxel_surface import coordinate_tolerance, difference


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


def check_peak_queries(game, state, observed, points, interval, work):
    for field in (MEAN, PRESSURE, GRAVITY, RESULTANT):
        maximum = observed[field]
        reply = query_reply(game, state, positionMeters=maximum["centroidMeters"])
        check_work(reply, interval, work)
        reading = reply["reading"]
        check_trace(reading, points)
        assert reading["point"] == maximum["point"] and reading[field] == maximum["vector"], (field, reading, maximum)


def check_movement(motion, before, after):
    check_displacement(motion["maximumCornerDisplacement"], before, after)
    opening, closing = measured_geometry(before), measured_geometry(after)
    expected = difference(closing["centerOfMassMeters"], opening["centerOfMassMeters"])
    tolerance = coordinate_tolerance([opening["referenceRadiusMeters"], closing["referenceRadiusMeters"]])
    actual = motion["centerOfMassDisplacementMeters"]
    assert math.dist(actual, expected) <= 2 * tolerance, (actual, expected, 2 * tolerance)


def split_fan(inserted, closing, after, initial_count):
    # S09e appends the second children of a shared edge in parent order.
    incident = [index for index, corners in closing.items() if inserted in corners]
    half, odd = divmod(len(incident), 2)
    if odd or incident[half] < initial_count:
        return None
    pairs, endpoints = [], set()
    for parent, child in zip(incident[:half], incident[half:]):
        left, right = closing[parent], closing[child]
        lower, upper = right.index(inserted), left.index(inserted)
        if lower >= upper or left[lower] == right[upper] or after[parent].layer != after[child].layer:
            return None
        if any(left[slot] != right[slot] for slot in range(4) if slot not in (lower, upper)):
            return None
        endpoints.update((left[lower], right[upper]))
        pairs.append((parent, child, lower, upper))
    if len(endpoints) != 2 or any(endpoints.issubset(corners) for corners in closing.values()):
        return None
    return inserted, endpoints, pairs


def opening_corners(before, after):
    # Only pre-drift repairs can be published. Reverse the final incidence,
    # then apply the same cuts to the previous archive, before the vertices moved.
    assert len(before) <= len(after)
    if len(before) == len(after):
        return [point.corners for point in before]
    closing = {index: list(point.corners) for index, point in enumerate(after)}
    groups = []
    for index in reversed(range(len(before), len(after))):
        if index not in closing:
            continue
        candidates = [fan for position in closing[index][:3]
                      if (fan := split_fan(position, closing, after, len(before)))]
        # An endpoint of another candidate predates that split.
        choices = [pairs for inserted, _, pairs in candidates
                   if all(inserted not in edge for _, edge, _ in candidates)]
        assert len(choices) == 1, ("Unresolved split", index, candidates)
        groups.append(choices[0])
        for parent, child, _, upper in choices[0]:
            closing[parent][upper] = closing.pop(child)[upper]
    opening = {index: list(point.corners) for index, point in enumerate(before)}
    for pairs in reversed(groups):
        for parent, child, lower, upper in pairs:
            corners = opening[parent]
            opening[child] = corners.copy()
            midpoint = tuple(float((Fraction(first) + Fraction(second)) / 2)
                             for first, second in zip(corners[lower], corners[upper]))
            corners[upper] = opening[child][lower] = midpoint
    return [opening[index] for index in range(len(after))]


def displacement_length(displacement):
    assert displacement["availability"] == "available", displacement
    distance = displacement["distanceMeters"]
    assert 0 <= distance < math.inf, displacement
    expected = math.dist(vector(displacement, "startMeters"), vector(displacement, "endMeters"))
    close_inventory(displacement["point"], "corner displacement m", distance, expected)
    return distance


def check_displacement(displacement, before, after):
    distance = displacement_length(displacement)
    point, corner = displacement["point"], displacement["corner"]
    assert 0 <= point < len(after) and 0 <= corner < 4, displacement
    opening = opening_corners(before, after)
    assert tuple(displacement["startMeters"]) == opening[point][corner], displacement
    assert tuple(displacement["endMeters"]) == after[point].corners[corner], displacement
    greatest = max(math.dist(first, second) for earlier, later in zip(opening, after)
                   for first, second in zip(earlier, later.corners))
    close_inventory("planet", "maximum displacement m", distance, greatest)


def check_motion_interval(interval, counts, inventory):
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
    work = motion["work"]
    assert work["availability"] == "available" and work["scope"] == "committedOwnerIntegrals", work
    for name in ("Pressure", "Gravity"):
        assert abs(work[name.lower() + "WorkJoules"]) <= work["absolute" + name + "WorkJoules"] < math.inf, work
    balance = motion["balance"]
    assert balance["availability"] == "available" and balance["scope"] == "committedMotionBalance", balance
    displacement_length(motion["maximumCornerDisplacement"])
    check_balance(interval, counts, inventory)
