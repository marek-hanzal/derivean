#include "gravity-reference/DirectGravity.hpp"
#include "gravity-reference/Quadrature.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"

namespace derivean::simulation::test::gravityReference {
namespace {
using gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

// A volume average has radial density 3r² from a vertex towards the opposite face.
using MassNodes = std::vector<std::pair<Vector3Double, double>>;

MassNodes volumeNodes(const Corners& corners, double massKilograms, int order) {
    const auto rule = coordinates(order);
    MassNodes nodes;
    nodes.reserve(rule.size() * rule.size() * rule.size());
    visitFace(corners, 0, rule, [&](Vector3Double facePoint, double faceWeight) {
        for (auto [radius, weight] : rule) {
            nodes.emplace_back(between(corners[0], facePoint, radius),
                               massKilograms * faceWeight * 3 * radius * radius * weight);
        }
    });
    return nodes;
}

// Newton's integral at one receiver, with neither smoothing nor a production field evaluation.
gravity::GravitySample fieldFromNodes(const MassNodes& nodes, Vector3Double positionMeters) {
    gravity::GravitySample sample{};
    for (const auto& [source, massKilograms] : nodes) {
        const auto displacement = subtractVectors(source, positionMeters);
        const double squaredDistance = computeDotProduct(displacement, displacement);
        const double attraction = newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * massKilograms /
                                  std::sqrt(squaredDistance);
        sample.potentialJoulesPerKilogram -= attraction;
        sample.accelerationMetersPerSecondSquared = addVectors(sample.accelerationMetersPerSecondSquared,
                                                               scaleVector(displacement, attraction / squaredDistance));
    }
    return sample;
}

double determinant(const Corners& corners) {
    return computeDotProduct(
        subtractVectors(corners[1], corners[0]),
        computeCrossProduct(subtractVectors(corners[2], corners[0]), subtractVectors(corners[3], corners[0])));
}

// For probes in the closed tetrahedron integrate the radial factor exactly, including on faces, edges and vertices.
// See docs/gravity-reference.md. All boundary probes use small dyadic coordinates and exact signed determinants.
gravity::GravitySample probeField(const Corners& corners, double massKilograms, Vector3Double positionMeters,
                                  const MassNodes& exteriorNodes, std::span<const WeightedCoordinate> rule) {
    gravity::GravitySample sample{};
    const double original = determinant(corners);
    std::array<double, 4> fractions{};
    for (std::size_t opposite = 0; opposite < corners.size(); ++opposite) {
        auto cone = corners;
        cone[opposite] = positionMeters;
        fractions[opposite] = determinant(cone) / original;
        if (fractions[opposite] < 0) {
            return fieldFromNodes(exteriorNodes, positionMeters);
        }
    }
    for (std::size_t opposite = 0; opposite < corners.size(); ++opposite) {
        if (fractions[opposite] == 0) {
            continue;
        }
        const double coneMass = massKilograms * fractions[opposite];
        visitFace(corners, opposite, rule, [&](Vector3Double facePoint, double weight) {
            const auto displacement = subtractVectors(facePoint, positionMeters);
            const double squaredDistance = computeDotProduct(displacement, displacement);
            const double attraction = newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * coneMass * 3 *
                                      weight / std::sqrt(squaredDistance);
            sample.potentialJoulesPerKilogram -= attraction / 2;
            sample.accelerationMetersPerSecondSquared = addVectors(
                sample.accelerationMetersPerSecondSquared, scaleVector(displacement, attraction / squaredDistance));
        });
    }
    return sample;
}

// Beck (2025), (1.186) at degree -1. All four vertex-face and three opposite-edge products are nonsingular.
double selfEnergyJoules(const Corners& corners, double massKilograms, std::span<const WeightedCoordinate> rule) {
    double inverseDistance = 0;
    for (std::size_t vertex = 0; vertex < corners.size(); ++vertex) {
        visitFace(corners, vertex, rule, [&](Vector3Double facePoint, double weight) {
            inverseDistance += 0.3 * weight / computeVectorLength(subtractVectors(facePoint, corners[vertex]));
        });
    }
    for (std::size_t endpoint = 1; endpoint < corners.size(); ++endpoint) {
        for (auto [along, firstWeight] : rule) {
            const auto first = between(corners[0], corners[endpoint], along);
            for (auto [across, secondWeight] : rule) {
                const auto second = between(corners[1 + endpoint % 3], corners[1 + (endpoint + 1) % 3], across);
                inverseDistance +=
                    0.6 * firstWeight * secondWeight / computeVectorLength(subtractVectors(first, second));
            }
        }
    }
    return -0.5 * newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * massKilograms * massKilograms *
           inverseDistance;
}

void integrateMutual(DirectGravity& result, std::size_t receiver, const MassNodes& targets, const MassNodes& sources) {
    auto& volume = result.volumes[receiver];
    auto& systemTorque = result.torquesAboutSystemNewtonMeters[receiver];
    for (const auto& [position, massKilograms] : targets) {
        const auto sample = fieldFromNodes(sources, position);
        const auto force = scaleVector(sample.accelerationMetersPerSecondSquared, massKilograms);
        volume.forceNewtons = addVectors(volume.forceNewtons, force);
        volume.torqueAboutCentroidNewtonMeters =
            addVectors(volume.torqueAboutCentroidNewtonMeters,
                       computeCrossProduct(subtractVectors(position, volume.centroidMeters), force));
        systemTorque =
            addVectors(systemTorque, computeCrossProduct(subtractVectors(position, result.centerOfMassMeters), force));
        result.mutualEnergyJoules += 0.5 * massKilograms * sample.potentialJoulesPerKilogram;
    }
}
} // namespace

DirectGravity integrateAssembly(const world::MaterialFields& fields, int order) {
    DirectGravity result;
    if (fields.extents.size() != result.volumes.size() || order < 6) {
        throw std::invalid_argument("gravity reference needs three separated tetrahedra and order >= 6");
    }
    const auto angular = coordinates(8 * order);
    const auto selfRule = coordinates(2 * order);
    double totalMassKilograms = 0;
    std::array<MassNodes, 3> receivers;
    for (std::size_t point = 0; point < result.volumes.size(); ++point) {
        auto& volume = result.volumes[point];
        const auto& corners = fields.extents[point].cornersMeters;
        for (auto corner : corners) {
            volume.centroidMeters = addVectors(volume.centroidMeters, scaleVector(corner, 0.25));
        }
        auto& massKilograms = result.massesKilograms[point];
        for (auto index = fields.componentOffsets.at(point); index < fields.componentOffsets.at(point + 1); ++index) {
            massKilograms += fields.components.at(index).kilograms;
        }
        result.centerOfMassMeters =
            addVectors(result.centerOfMassMeters, scaleVector(volume.centroidMeters, massKilograms));
        totalMassKilograms += massKilograms;
        receivers[point] = volumeNodes(corners, massKilograms, order);
        volume.selfEnergyJoules = selfEnergyJoules(corners, massKilograms, selfRule);
        result.potentialEnergyJoules += volume.selfEnergyJoules;
        const auto exterior = volumeNodes(corners, massKilograms, 2 * order);
        for (std::size_t probe = 0; probe < probesMeters.size(); ++probe) {
            const auto sample = probeField(corners, massKilograms, probesMeters[probe], exterior, angular);
            auto& field = result.probes[probe];
            field.potentialJoulesPerKilogram += sample.potentialJoulesPerKilogram;
            field.accelerationMetersPerSecondSquared =
                addVectors(field.accelerationMetersPerSecondSquared, sample.accelerationMetersPerSecondSquared);
        }
    }
    result.centerOfMassMeters = scaleVector(result.centerOfMassMeters, 1 / totalMassKilograms);

    // Independent ordered integrations with unequal node counts. A reaction is never copied from its partner.
    // The total self force and torque of each volume vanish by exchange symmetry of its own central forces.
    for (std::size_t source = 0; source < result.volumes.size(); ++source) {
        const auto nodes = volumeNodes(fields.extents[source].cornersMeters, result.massesKilograms[source], order + 2);
        for (std::size_t receiver = 0; receiver < receivers.size(); ++receiver) {
            if (source != receiver) {
                integrateMutual(result, receiver, receivers[receiver], nodes);
            }
        }
    }
    result.potentialEnergyJoules += result.mutualEnergyJoules;
    for (std::size_t point = 0; point < result.volumes.size(); ++point) {
        auto& volume = result.volumes[point];
        volume.meanAccelerationMetersPerSecondSquared =
            scaleVector(volume.forceNewtons, 1 / result.massesKilograms[point]);
    }
    return result;
}
} // namespace derivean::simulation::test::gravityReference
