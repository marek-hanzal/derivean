"""Independent kinematic checks for plate rotations, contact geometry and marker travel."""

import math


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
