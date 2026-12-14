"""Cross-check published root motion against material endpoints and independently scaled budgets."""

import math
import sys

from diagnostic_archives import close_inventory, motion_terms
from motion_material import GRAVITY, MEAN, MOMENTUM, PRESSURE, RESULTANT, vector
from voxel_surface import difference

# docs/motion-balance.md and docs/material-refinement.md
STORAGE = 32 * sys.float_info.epsilon
RELATIVE = 1e-10
WORK_ERROR = 0.001
ANGULAR = "angularMomentumKilogramMetersSquaredPerSecond"
CORNER = "cornerVelocityMetersPerSecond"


def bounded(label, error, allowance):
    assert 0 <= error <= allowance < math.inf, (label, error, allowance)


def check_transport(motion, endpoint, inventory, remap):
    material = inventory["material"]
    mass = material["massKilograms"]
    duration = motion["coveredSeconds"]
    maxima = inventory["motion"]
    distance = motion["maximumCornerDisplacement"]["distanceMeters"]
    speed = maxima[CORNER]["magnitude"]
    radius = max(math.hypot(*vector(maxima[key], "centroidMeters")) for key in (MEAN, PRESSURE, GRAVITY, RESULTANT))
    radius = max(radius, math.hypot(*vector(maxima[CORNER], "cornerMeters"))) + distance
    assert 0 < mass < math.inf and 0 < radius < math.inf and 0 <= speed < math.inf and 0 <= distance < math.inf
    # MCP exports endpoint maxima, not the sum of absolute impulses. Use independent
    # dimensional checks on these short, isolated runs. The solver checks every drift.
    impulses = []
    scales = []
    for name, field in (("pressure", PRESSURE), ("gravity", GRAVITY)):
        impulses.append(vector(motion["work"], name + "ImpulseKilogramMetersPerSecond"))
        scales.append(mass * duration * maxima[field]["magnitude"])
        assert 0 <= scales[-1] < math.inf, (name, scales)
    impulse_scale = sum(scales)
    momentum_scale = mass * speed + impulse_scale
    storage = STORAGE * momentum_scale
    for impulse, scale in zip(impulses, scales):
        bounded("net impulse kg m/s", math.hypot(*impulse), RELATIVE * scale)

    balance = motion["balance"]
    linear = vector(balance, "momentumResidualKilogramMetersPerSecond")
    angular = vector(balance, "angularMomentumResidualKilogramSquareMetersPerSecond")
    allowance = storage + RELATIVE * impulse_scale
    bounded("momentum kg m/s", math.hypot(*linear), allowance)
    bounded("momentum minus impulses kg m/s", math.dist(linear, [sum(axis) for axis in zip(*impulses)]), allowance)
    bounded("angular momentum kg m²/s", math.hypot(*angular), RELATIVE * radius * momentum_scale)
    bounded("linear change kg m/s", math.dist(linear, vector(endpoint, MOMENTUM)), remap * momentum_scale)
    bounded("angular change kg m²/s", math.dist(angular, vector(endpoint, ANGULAR)), remap * radius * momentum_scale)

    center = vector(balance, "centerOfMassResidualMeters")
    shift = vector(motion, "centerOfMassDisplacementMeters")
    travel = distance + duration * momentum_scale / mass
    bounded("center residual m", math.hypot(*center), 2 * STORAGE * radius + RELATIVE * travel)
    opening = difference(vector(material, MOMENTUM), endpoint[MOMENTUM])
    predicted = [residual + momentum * duration / mass for residual, momentum in zip(center, opening)]
    bounded("center displacement m", math.dist(shift, predicted), (2 * STORAGE + remap) * radius + remap * travel)


def check_energy(motion, endpoint, inventory, remap):
    balance, work = motion["balance"], motion["work"]
    pressure, gravity = work["absolutePressureWorkJoules"], work["absoluteGravityWorkJoules"]
    exchange = max(pressure, gravity)
    assert balance["energyExchangeJoules"] == exchange, balance
    internal, kinetic, potential = (balance[field + "EnergyChangeJoules"] for field in ("internal", "kinetic", "potential"))
    for label, change, key, stock in (
        ("internal", internal, "internalEnergyJoules", inventory["material"]["internalEnergyJoules"]),
        ("kinetic", kinetic, "resolvedKineticEnergyJoules", inventory["resolvedMotion"]["kineticEnergyJoules"]),
    ):
        bounded(f"{label} endpoint change J", abs(change - endpoint[key]), remap * (abs(stock) + abs(stock - endpoint[key])))
    residual = math.fsum((internal, kinetic, potential))
    close_inventory("energy", "residual J", balance["energyResidualJoules"], residual,
                    scale=abs(internal) + abs(kinetic) + abs(potential))
    allowance = balance["energyAllowanceJoules"]
    bounded("energy residual J", abs(balance["energyResidualJoules"]), allowance)
    final_potential = inventory["gravitationalPotentialEnergy"]["joules"]
    gravity_limit = WORK_ERROR * gravity
    if not gravity and potential:
        gravity_limit = STORAGE * (abs(final_potential) + abs(final_potential - potential))
    kinetic_limit = WORK_ERROR * exchange
    if exchange:
        assert allowance == kinetic_limit, balance
    else:
        # The changed bulk and relative terms are a subset of nonnegative endpoint energies.
        final_kinetic = inventory["resolvedMotion"]["kineticEnergyJoules"]
        kinetic_limit = STORAGE * (abs(final_kinetic) + abs(final_kinetic - kinetic))
        bounded("zero exchange allowance J", allowance, (kinetic_limit + gravity_limit) * (1 + STORAGE))
    bounded("kinetic work J", abs(kinetic + work["pressureWorkJoules"] - work["gravityWorkJoules"]),
            kinetic_limit + 16 * math.ulp(exchange))
    pressure_limit = WORK_ERROR * pressure + 16 * math.ulp(pressure) if pressure else 0
    bounded("pressure work J", abs(internal - work["pressureWorkJoules"]), pressure_limit)
    bounded("gravity work J", abs(potential + work["gravityWorkJoules"]), gravity_limit + 16 * math.ulp(gravity))


def check_balance(interval, counts, inventory):
    motion, endpoint = interval["motion"], interval["endpointBalance"]
    assert endpoint["availability"] == "available" and endpoint["quantityKind"] == "endMinusStart", endpoint
    assert endpoint["angularMomentumOriginMeters"] == [0, 0, 0], endpoint
    # Without a partition change both published differences use the same signed endpoint sum.
    remap = counts["spatialRepairs"] * RELATIVE
    check_transport(motion, endpoint, inventory, remap)
    check_energy(motion, endpoint, inventory, remap)


def momentum_scale(point):
    terms = motion_terms(point)
    next(terms)  # The remaining entries are departures from the owner mean.
    return math.hypot(*point.momentum) + max((math.hypot(*delta) for _, delta, _ in terms), default=0)


def check_owner_balances(observed, interval, before, after):
    # A sampled subset cannot contribute more absolute work than all material owners.
    assert observed, "Missing owner work on an accepted interval"
    totals = interval["motion"]["work"]
    for kind in ("Pressure", "Gravity"):
        field = kind.lower() + "WorkJoules"
        limit = totals["absolute" + kind + "WorkJoules"]
        sampled = math.fsum(abs(work[field]) for work in observed.values())
        remainder = abs(totals[field] - math.fsum(work[field] for work in observed.values()))
        bounded("sampled " + field, sampled + remainder, limit + 16 * math.ulp(limit))

    checked, remapped = [], []
    for index, work in observed.items():
        end = after[index]
        if index >= len(before) or before[index].components != end.components:
            assert len(after) > len(before), index
            remapped.append(index)
            continue
        opening = before[index]
        heat = work["pressureWorkJoules"]
        thermal_limit = STORAGE * (abs(opening.energy) + abs(end.energy)) + RELATIVE * abs(heat) if heat else 0
        bounded(f"owner {index} internal change J", abs(end.energy - opening.energy - heat), thermal_limit)
        pressure = work["pressureImpulseKilogramMetersPerSecond"]
        gravity = work["gravityImpulseKilogramMetersPerSecond"]
        impulse = [left + right for left, right in zip(pressure, gravity)]
        limit = STORAGE * (momentum_scale(opening) + momentum_scale(end))
        limit += RELATIVE * (math.hypot(*pressure) + math.hypot(*gravity))
        bounded(f"owner {index} impulse kg m/s", math.dist(difference(end.momentum, opening.momentum), impulse), limit)
        checked.append(index)
    return {"checkedOwners": sorted(checked), "missingOpeningChildren": sorted(remapped)}
