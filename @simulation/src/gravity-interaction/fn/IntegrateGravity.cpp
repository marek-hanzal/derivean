#include "gravity/fn/IntegrateGravity.hpp"
#include "gravity-interaction/fn/BodyInteraction.hpp"
#include "gravity-interaction/fn/InteractionArithmetic.hpp"
#include "matter/fn/MaterialTotals.hpp"

namespace derivean::simulation::gravity {
namespace {
GravityBody centeredBody(const world::MaterialVolume& volume, double massKilograms) {
    GravityBody body{volume, volumeCentroid(volume), 0.0, massKilograms};
    for (auto& corner : body.centeredVolume.cornersMeters) {
        corner = subtractVectors(corner, body.centroidMeters);
        body.radiusMeters = std::max(body.radiusMeters, computeVectorLength(corner));
    }
    return body;
}

using VectorSum = std::array<world::CompensatedSum, 3>;

void addContribution(VectorSum& total, world::Vector3Double contribution) {
    accumulate(total[0], contribution.coordinateX);
    accumulate(total[1], contribution.coordinateY);
    accumulate(total[2], contribution.coordinateZ);
}

world::Vector3Double resultant(const VectorSum& total) {
    return {combined(total[0]), combined(total[1]), combined(total[2])};
}
} // namespace

std::expected<GravityMechanics, std::string> integrateGravity(const GravityView& field) {
    if (!field || !field->fields || field->massesKilograms.size() != field->fields->extents.size()) {
        return std::unexpected("Missing or inconsistent gravity field");
    }
    const auto& extents = field->fields->extents;
    std::vector<GravityBody> bodies;
    bodies.reserve(extents.size());
    for (std::size_t index = 0; index < extents.size(); ++index) {
        const auto body = centeredBody(extents[index], field->massesKilograms[index]);
        if (!finitePosition(body.centroidMeters) || !std::isnormal(body.radiusMeters) ||
            !std::isnormal(body.massKilograms) || body.massKilograms <= 0) {
            return std::unexpected("Unrepresentable gravity source " + std::to_string(index));
        }
        bodies.push_back(body);
    }

    GravityMechanics result{field, std::vector<VolumeGravity>(bodies.size()), 0};
    std::vector<VectorSum> forces(bodies.size());
    std::vector<VectorSum> torques(bodies.size());
    world::CompensatedSum energy;
    for (std::size_t first = 0; first < bodies.size(); ++first) {
        auto& current = result.volumes[first];
        current.centroidMeters = bodies[first].centroidMeters;
        for (std::size_t second = first; second < bodies.size(); ++second) {
            const auto pair = bodyInteraction(bodies[first], bodies[second], extents[first], extents[second]);
            if (!pair || !resolvedNumbers(*pair)) {
                return std::unexpected("Gravity pair " + std::to_string(first) + ", " + std::to_string(second) + ": " +
                                       (pair ? "unrepresentable result" : pair.error()));
            }
            accumulate(energy, pair->energyJoules);
            if (first == second) {
                current.selfEnergyJoules = pair->energyJoules;
                continue;
            }
            addContribution(forces[first], pair->forceOnFirstNewtons);
            addContribution(forces[second], scaleVector(pair->forceOnFirstNewtons, -1.0));
            addContribution(torques[first], pair->firstTorqueNewtonMeters);
            addContribution(torques[second], pair->secondTorqueNewtonMeters);
        }
        current.forceNewtons = resultant(forces[first]);
        current.torqueAboutCentroidNewtonMeters = resultant(torques[first]);
        current.meanAccelerationMetersPerSecondSquared =
            scaleVector(current.forceNewtons, 1.0 / bodies[first].massKilograms);
        if (!finitePosition(current.forceNewtons) || !finitePosition(current.torqueAboutCentroidNewtonMeters) ||
            !finitePosition(current.meanAccelerationMetersPerSecondSquared)) {
            return std::unexpected("Unrepresentable resultant on gravity source " + std::to_string(first));
        }
    }
    result.potentialEnergyJoules = combined(energy);
    if (!std::isfinite(result.potentialEnergyJoules)) {
        return std::unexpected("Unrepresentable total gravitational energy");
    }
    return result;
}
} // namespace derivean::simulation::gravity
