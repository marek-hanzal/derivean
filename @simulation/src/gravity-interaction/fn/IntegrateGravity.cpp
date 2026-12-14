#include "gravity-interaction/fn/BodyInteraction.hpp"
#include "gravity-interaction/fn/InteractionArithmetic.hpp"
#include "gravity-near/fn/RepeatedInteraction.hpp"
#include "gravity-tree/fn/IntegrateGravityTree.hpp"
#include "gravity-tree/fn/Traversal.hpp"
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

} // namespace

namespace tree {

void addContribution(VectorSum& total, world::Vector3Double contribution) {
    accumulate(total[0], contribution.coordinateX);
    accumulate(total[1], contribution.coordinateY);
    accumulate(total[2], contribution.coordinateZ);
}

world::Vector3Double resultant(const VectorSum& total) {
    return {combined(total[0]), combined(total[1]), combined(total[2])};
}

Status directInteraction(GravityTotals& totals, std::size_t first, std::size_t second) {
    if (totals.cancellation.stop_requested()) {
        return std::unexpected(GravityMechanicsError{"Gravity integration cancelled"});
    }
    const auto& extents = totals.mechanics.field->fields->extents;
    const auto& left = totals.bodies[first];
    const auto& right = totals.bodies[second];
    const auto pair = totals.repeatedGeometry
                          ? repeatedInteraction(*totals.repeatedGeometry, left, right, extents[first], extents[second])
                          : bodyInteraction(left, right, extents[first], extents[second]);
    if (!pair || !resolvedNumbers(*pair)) {
        return std::unexpected(GravityMechanicsError{"Gravity pair " + std::to_string(first) + ", " +
                                                         std::to_string(second) + ": " +
                                                         (pair ? "unrepresentable result" : pair.error()),
                                                     first, second});
    }
    accumulate(totals.energy, pair->energyJoules);
    if (first == second) {
        totals.mechanics.volumes[first].selfEnergyJoules = pair->energyJoules;
        ++totals.statistics.selfInteractions;
    } else {
        addContribution(totals.forces[first], pair->forceOnFirstNewtons);
        addContribution(totals.forces[second], scaleVector(pair->forceOnFirstNewtons, -1.0));
        addContribution(totals.torques[first], pair->firstTorqueNewtonMeters);
        addContribution(totals.torques[second], pair->secondTorqueNewtonMeters);
        ++totals.statistics.directPairs;
    }
    return {};
}

Status direct(GravityTotals& totals) {
    for (std::size_t first = 0; first < totals.bodies.size(); ++first) {
        for (std::size_t second = first; second < totals.bodies.size(); ++second) {
            if (auto status = directInteraction(totals, first, second); !status) {
                return status;
            }
        }
    }
    return {};
}
} // namespace tree

namespace {
std::expected<GravityMechanics, GravityMechanicsError> integrateVolumes(const GravityView& field, GravityMethod method,
                                                                        GravityStatistics& statistics,
                                                                        std::stop_token cancellation = {}) {
    statistics = {};
    if (!field || !field->fields || field->massesKilograms.size() != field->fields->extents.size()) {
        return std::unexpected(GravityMechanicsError{"Missing or inconsistent gravity field"});
    }
    const auto& extents = field->fields->extents;
    std::vector<GravityBody> bodies;
    bodies.reserve(extents.size());
    for (std::size_t index = 0; index < extents.size(); ++index) {
        const auto body = centeredBody(extents[index], field->massesKilograms[index]);
        if (!finitePosition(body.centroidMeters) || !std::isnormal(body.radiusMeters) ||
            !std::isnormal(body.massKilograms) || body.massKilograms <= 0) {
            return std::unexpected(
                GravityMechanicsError{"Unrepresentable gravity source " + std::to_string(index), index});
        }
        bodies.push_back(body);
    }

    GravityMechanics result{field, std::vector<VolumeGravity>(bodies.size()), 0};
    tree::GravityTotals totals{bodies, result, statistics, std::vector<tree::VectorSum>(bodies.size()),
                               std::vector<tree::VectorSum>(bodies.size())};
    totals.cancellation = std::move(cancellation);
    constexpr std::size_t directLimit = 64;
    RepeatedGeometry geometry{};
    const bool hierarchy = method == GravityMethod::Automatic && bodies.size() > directLimit;
    if (hierarchy) {
        totals.repeatedGeometry = &geometry;
    }
    const auto status = hierarchy ? tree::traverse(totals) : tree::direct(totals);
    statistics.reusedInteractions = geometry.reusedInteractions;
    statistics.repeatedGeometryPeakBytes = geometry.peakBytes;
    if (!status) {
        return std::unexpected(status.error());
    }
    for (std::size_t first = 0; first < bodies.size(); ++first) {
        auto& current = result.volumes[first];
        current.centroidMeters = bodies[first].centroidMeters;
        current.forceNewtons = tree::resultant(totals.forces[first]);
        current.torqueAboutCentroidNewtonMeters = tree::resultant(totals.torques[first]);
        current.meanAccelerationMetersPerSecondSquared =
            scaleVector(current.forceNewtons, 1.0 / bodies[first].massKilograms);
        if (!finitePosition(current.forceNewtons) || !finitePosition(current.torqueAboutCentroidNewtonMeters) ||
            !finitePosition(current.meanAccelerationMetersPerSecondSquared)) {
            return std::unexpected(
                GravityMechanicsError{"Unrepresentable resultant on gravity source " + std::to_string(first), first});
        }
    }
    result.potentialEnergyJoules = combined(totals.energy);
    if (!std::isfinite(result.potentialEnergyJoules)) {
        return std::unexpected(GravityMechanicsError{"Unrepresentable total gravitational energy"});
    }
    return result;
}

} // namespace

std::expected<GravityMechanics, GravityMechanicsError> integrateGravityWithDiagnostics(const GravityView& field,
                                                                                       std::stop_token cancellation) {
    GravityStatistics statistics{};
    return integrateVolumes(field, GravityMethod::Automatic, statistics, cancellation);
}

std::expected<GravityMechanics, std::string> integrateGravityTree(const GravityView& field, GravityMethod method,
                                                                  GravityStatistics& statistics) {
    return integrateVolumes(field, method, statistics).transform_error([](GravityMechanicsError&& failure) {
        return std::move(failure.reason);
    });
}

std::expected<GravityMechanics, std::string> integrateGravity(const GravityView& field) {
    GravityStatistics statistics{};
    return integrateGravityTree(field, GravityMethod::Automatic, statistics);
}
} // namespace derivean::simulation::gravity
