"""Independently read the homogeneous inventory and exact clock from a saved v2 file."""

from fractions import Fraction
import math
import struct
import sys

from voxel_archives import (
    COMPONENT_RECORD_BYTES,
    EXACT_SECONDS_OFFSET,
    POINT_RECORD_BYTES,
    material_tables,
)

POINT = struct.Struct("<III16d")
COMPONENT = struct.Struct("<Id")


def inventory(archive):
    # docs/planet-archive.md and docs/matter.md define the stored integral and homogeneous field.
    tables = material_tables(archive)
    assert tables["gradientCount"] == tables["continuationBytes"] == 0, tables
    offset = EXACT_SECONDS_OFFSET
    time_magnitudes = []
    for _ in range(2):
        size = int.from_bytes(archive[offset : offset + 4], "little")
        offset += 4
        time_magnitudes.append(int.from_bytes(archive[offset : offset + size], "little"))
        offset += size

    component_offset = tables["componentOffset"]
    component_masses = {}
    internal = []
    kinetic = []
    momentum = [[], [], []]
    angular_momentum = [[], [], []]
    for index in range(tables["pointCount"]):
        point_offset = tables["pointOffset"] + index * POINT_RECORD_BYTES
        _, component_count, gradients, *fields = POINT.unpack_from(archive, point_offset)
        assert not gradients, (index, gradients)
        masses = []
        for _ in range(component_count):
            key, mass = COMPONENT.unpack_from(archive, component_offset)
            component_offset += COMPONENT_RECORD_BYTES
            component_masses.setdefault(key, []).append(mass)
            masses.append(mass)
        energy, *impulse = fields[12:]
        center = [math.fsum(fields[axis:12:3]) / 4 for axis in range(3)]
        internal.append(energy)
        kinetic.append(math.fsum(value**2 for value in impulse) / (2 * math.fsum(masses)))
        for axis in range(3):
            first, second = (axis + 1) % 3, (axis + 2) % 3
            momentum[axis].append(impulse[axis])
            angular_momentum[axis].append(center[first] * impulse[second] - center[second] * impulse[first])
    assert component_offset == tables["componentOffset"] + tables["componentCount"] * COMPONENT_RECORD_BYTES
    return {
        "elapsedSeconds": str(Fraction(*time_magnitudes)),
        "pointCount": tables["pointCount"],
        "componentMasses": {key: math.fsum(masses) for key, masses in component_masses.items()},
        "massKilograms": math.fsum(mass for masses in component_masses.values() for mass in masses),
        "internalEnergyJoules": math.fsum(internal),
        "kineticEnergyJoules": math.fsum(kinetic),
        "linearMomentumKilogramMetersPerSecond": [math.fsum(values) for values in momentum],
        "angularMomentumKilogramMetersSquaredPerSecond": [math.fsum(values) for values in angular_momentum],
    }


def close_inventory(name, field, actual, expected, *, scale=None):
    # Keep the S08 relative budget of 16 machine epsilons for a different reduction order.
    tolerance = 16 * (abs(expected) if scale is None else scale) * sys.float_info.epsilon
    assert abs(actual - expected) <= tolerance, (name, field, actual, expected, tolerance)
