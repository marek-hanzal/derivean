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
    speed = maxima[CORNER]["magnitude"]
    radius = max(math.hypot(*vector(maxima[key], "centroidMeters")) for key in (MEAN, PRESSURE, GRAVITY, RESULTANT))
    radius = max(radius, math.hypot(*vector(maxima[CORNER], "cornerMeters")))
    assert 0 < mass < math.inf and 0 < radius < math.inf and 0 <= speed < math.inf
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
    travel = duration * momentum_scale / mass
    bounded("center residual m", math.hypot(*center), 2 * STORAGE * radius + RELATIVE * travel)
    opening = difference(vector(material, MOMENTUM), endpoint[MOMENTUM])
    predicted = [residual + momentum * duration / mass for residual, momentum in zip(center, opening)]
    bounded("center displacement m", math.dist(shift, predicted), (2 * STORAGE + remap) * radius + remap * travel)


def check_energy(motion, endpoint, inventory, remap):
    balance, work = motion["balance"], motion["work"]
    pressure, gravity = work["absolutePressureWorkJoules"], work["absoluteGravityWorkJoules"]
    exchange = balance["energyExchangeJoules"]
    # MCP omits individual gravity load impulses. The center-of-mass correction
    # can only reduce the gravity scale. Pressure remains a known lower bound.
    assert 0 <= gravity and 0 <= pressure <= exchange <= max(pressure, gravity) < math.inf, (balance, work)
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
    gravity_limit = WORK_ERROR * min(gravity, exchange)
    if not gravity and potential:
        gravity_limit = STORAGE * (abs(final_potential) + abs(final_potential - potential))
    if pressure or gravity:
        # Even fully carried gravity with zero exchange is active work.
        assert allowance == WORK_ERROR * exchange, balance
        kinetic_limit = allowance
    else:
        # Only the changed subset of the nonnegative kinetic stocks can contribute.
        final_kinetic = inventory["resolvedMotion"]["kineticEnergyJoules"]
        storage = STORAGE * (abs(final_kinetic) + abs(final_kinetic - kinetic))
        bounded("zero work allowance J", allowance, (storage + gravity_limit) * (1 + STORAGE))
        assert allowance >= gravity_limit, balance
        kinetic_limit = allowance - gravity_limit
        if gravity_limit:
            kinetic_limit += math.ulp(allowance)
    # The published changes and signed works are independently rounded. In
    # particular a large common translation may leave a small exchange.
    signed_pressure, signed_gravity = work["pressureWorkJoules"], work["gravityWorkJoules"]
    kinetic_error = abs(math.fsum((kinetic, signed_pressure, -signed_gravity)))
    scale = max(abs(kinetic), abs(signed_pressure), abs(signed_gravity))
    bounded("kinetic work J", kinetic_error, kinetic_limit + 16 * math.ulp(scale) if kinetic_limit else 0)
    pressure_limit = WORK_ERROR * pressure + 16 * math.ulp(pressure) if pressure else 0
    bounded("pressure work J", abs(internal - signed_pressure), pressure_limit)
    bounded("gravity work J", abs(potential + signed_gravity),
            gravity_limit + 16 * math.ulp(abs(signed_gravity)) if gravity_limit else 0)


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
    assert checked, ("All sampled owners were remapped", remapped)
    return {"checkedOwners": sorted(checked), "missingOpeningChildren": sorted(remapped)}
