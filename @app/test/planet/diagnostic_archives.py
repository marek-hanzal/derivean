"""Independently read the material inventory and exact clock from a saved v2 file."""

from fractions import Fraction
import math
import struct
import sys
from typing import NamedTuple

from voxel_archives import EXACT_SECONDS_OFFSET, material_tables, retain
from voxel_surface import difference, dot

POINT = struct.Struct("<III16d")
COMPONENT = struct.Struct("<Id")
GRADIENT = struct.Struct("<BI3d")


class ArchivedPoint(NamedTuple):
    layer: int
    corners: tuple
    components: tuple
    energy: float
    momentum: tuple
    momentum_gradients: dict


def archived_points(archive):
    tables = material_tables(archive)
    assert tables["continuationBytes"] == 0, tables
    component_offset = tables["componentOffset"]
    gradient_offset = tables["gradientOffset"]
    for index in range(tables["pointCount"]):
        point_offset = tables["pointOffset"] + index * POINT.size
        layer, component_count, gradient_count, *fields = POINT.unpack_from(archive, point_offset)
        assert all(map(math.isfinite, fields)), (index, fields)
        components = []
        for _ in range(component_count):
            key, mass = COMPONENT.unpack_from(archive, component_offset)
            component_offset += COMPONENT.size
            assert 0 < mass < math.inf and (not components or key > components[-1][0]), (index, key, mass)
            components.append((key, mass))
        assert len(components) == 2, (index, components)
        gradients = {}
        for _ in range(gradient_count):
            tag, component, *values = GRADIENT.unpack_from(archive, gradient_offset)
            gradient_offset += GRADIENT.size
            # The S10 initial mixture is uniform within each owner. Only momentum can be affine here.
            assert 2 <= tag <= 4 and component == 0 and tag - 2 > max(gradients, default=-1), (index, tag, component)
            assert all(map(math.isfinite, values)) and any(values), (index, tag, values)
            gradients[tag - 2] = values
        corners = tuple(tuple(fields[corner:corner + 3]) for corner in range(0, 12, 3))
        yield ArchivedPoint(layer, corners, tuple(components), fields[12], tuple(fields[13:]), gradients)
    assert component_offset == tables["gradientOffset"], (component_offset, tables)
    assert gradient_offset == tables["gradientOffset"] + tables["gradientCount"] * GRADIENT.size


def cross(first, second):
    return [first[axis - 2] * second[axis - 1] - first[axis - 1] * second[axis - 2] for axis in range(3)]


def volume(corners):
    first, second, third = (difference(corner, corners[0]) for corner in corners[1:])
    return abs(dot(first, cross(second, third))) / 6


def motion_terms(point):
    # Powell & Abel (2015), equations 3.2 and 3.3, docs/volume-moments.md.
    # Uniform mass density. The centered quadratic mean is the sum at four vertices divided by 20.
    center = [math.fsum(values) / 4 for values in zip(*point.corners)]
    yield center, point.momentum, 1
    if point.momentum_gradients:
        size = volume(point.corners)
        for corner in point.corners:
            offset = difference(corner, center)
            deviation = [0.0] * 3
            for axis, gradient in point.momentum_gradients.items():
                deviation[axis] = size * dot(gradient, offset)
            yield offset, deviation, 20


def inventory(archive):
    tables = material_tables(archive)
    offset = EXACT_SECONDS_OFFSET
    time_magnitudes = []
    for _ in range(2):
        size = int.from_bytes(archive[offset : offset + 4], "little")
        offset += 4
        time_magnitudes.append(int.from_bytes(archive[offset : offset + size], "little"))
        offset += size

    component_masses = {}
    internal = []
    kinetic = []
    momentum = [[], [], []]
    angular_momentum = [[], [], []]
    angular_scale = [[], [], []]
    for point in archived_points(archive):
        for key, mass in point.components:
            component_masses.setdefault(key, []).append(mass)
        mass = math.fsum(amount for _, amount in point.components)
        internal.append(point.energy)
        for axis in range(3):
            momentum[axis].append(point.momentum[axis])
        for position, impulse, divisor in motion_terms(point):
            kinetic.append(dot(impulse, impulse) / (2 * mass * divisor))
            for axis, moment in enumerate(cross(position, impulse)):
                angular_momentum[axis].append(moment / divisor)
                products = abs(position[axis - 2] * impulse[axis - 1]) + abs(position[axis - 1] * impulse[axis - 2])
                angular_scale[axis].append(products / divisor)
    return {
        "elapsedSeconds": str(Fraction(*time_magnitudes)),
        "pointCount": tables["pointCount"],
        "gradientCount": tables["gradientCount"],
        "componentMasses": {key: math.fsum(masses) for key, masses in component_masses.items()},
        "massKilograms": math.fsum(mass for masses in component_masses.values() for mass in masses),
        "internalEnergyJoules": math.fsum(internal),
        "kineticEnergyJoules": math.fsum(kinetic),
        "linearMomentumKilogramMetersPerSecond": [math.fsum(values) for values in momentum],
        "angularMomentumKilogramMetersSquaredPerSecond": [math.fsum(values) for values in angular_momentum],
        "angularProductScale": [math.fsum(values) for values in angular_scale],
    }


def close_inventory(name, field, actual, expected, *, scale=None):
    # Keep the S08 relative budget of 16 machine epsilons for a different reduction order.
    tolerance = 16 * (abs(expected) if scale is None else scale) * sys.float_info.epsilon
    assert abs(actual - expected) <= tolerance, (name, field, actual, expected, tolerance)


def check_momentum(name, material, motion, reference, previous=None):
    for group, field in (
        (material, "linearMomentumKilogramMetersPerSecond"),
        (motion, "angularMomentumKilogramMetersSquaredPerSecond"),
    ):
        assert len(group[field]) == 3, (name, field, group)
        for axis, actual in enumerate(group[field]):
            end = reference[field][axis]
            start = previous[field][axis] if previous else 0
            scale = abs(end) + abs(start)
            if field.startswith("angular"):
                scale = reference["angularProductScale"][axis] + (previous["angularProductScale"][axis] if previous else 0)
            close_inventory(name, f"{field}[{axis}]", actual, end - start, scale=scale)


def component_masses(records):
    keys = [record["component"] for record in records]
    assert all(type(key) is int and 0 <= key < 2**32 for key in keys), records
    assert keys == sorted(set(keys)), records
    return dict(zip(keys, (record["massKilograms"] for record in records)))


def check_thermodynamics(thermodynamics, total_mass):
    assert thermodynamics["availability"] == "available", thermodynamics
    assert thermodynamics["scope"] == "committedOccupiedVolumeEstimates", thermodynamics
    assert thermodynamics["valueKind"] == "modelEstimate", thermodynamics
    assert thermodynamics["measurementOrExtrapolation"] == {"availability": "unavailable", "reason": "provenanceNotRetained"}
    close_inventory("thermodynamics", "coveredMassKilograms", thermodynamics["coveredMassKilograms"], total_mass)
    for variable in ("temperatureKelvin", "pressurePascals"):
        reported = thermodynamics[variable]
        assert 0 < reported["minimum"] <= reported["massWeightedMean"] <= reported["maximum"], reported
    fraction = thermodynamics["liquidMassFraction"]
    assert 0 <= fraction <= 1, thermodynamics
    close_inventory("thermodynamics", "liquidMassFraction", fraction,
                    thermodynamics["liquidMassKilograms"] / thermodynamics["coveredMassKilograms"])


def compare_delta(name, balance, current, previous):
    assert balance["availability"] == "available", (name, balance)
    affine = current["gradientCount"] or previous["gradientCount"]
    scope = "wholePlanetMaterialEndpoints" if affine else "wholePlanetHomogeneousMaterialEndpoints"
    assert balance["scope"] == scope and balance["quantityKind"] == "endMinusStart"
    assert balance["angularMomentumOriginMeters"] == [0, 0, 0], balance
    components = component_masses(balance["componentMassChanges"])
    assert components.keys() == current["componentMasses"].keys() == previous["componentMasses"].keys(), balance
    for component, actual in components.items():
        end, start = current["componentMasses"][component], previous["componentMasses"][component]
        close_inventory(name, f"component {component} delta kg", actual, end - start, scale=abs(end) + abs(start))
    for field in ("internalEnergyJoules", "kineticEnergyJoules"):
        end, start = current[field], previous[field]
        wire_field = "resolvedKineticEnergyJoules" if field == "kineticEnergyJoules" else field
        close_inventory(name, wire_field, balance[wire_field], end - start, scale=abs(end) + abs(start))
    check_momentum(name, balance, balance, current, previous)


def checkpoint(game, archives, route, name, state, checkpoints):
    slot = f"{route}-{name}" if route else name
    checkpoints[name] = retain(game, archives, slot, state)
    reference = inventory(archives.path(slot).read_bytes())
    for field in ("elapsedSeconds", "pointCount"):
        assert state[field] == reference[field], (name, field, state[field], reference[field])
    for field in ("massKilograms", "internalEnergyJoules"):
        close_inventory(name, field, state[field], reference[field])
    game.record(checkpoint=name, archiveInventory=reference)
    return reference
