#pragma once
#include "gravity/fn/Gravity.hpp"
#include <format>
#include <string_view>

namespace derivean::engine::seededPlanet {
// S05 receives the same ordered tetrahedra and exactly the same S01 mass for each.
// Recompute on the final owner and require the same deterministic reduction, including all self terms.
[[nodiscard]] inline std::expected<simulation::gravity::GravityMechanics, std::string> verifyGravity(
    const simulation::gravity::GravityMechanics& source, const std::shared_ptr<const world::MaterialFields>& fields) {
    auto field = simulation::gravity::assembleGravityField(fields);
    if (!field) {
        return std::unexpected(std::move(field.error()));
    }
    auto final = simulation::gravity::gravityMechanics(*field);
    if (!final) {
        return std::unexpected(std::move(final.error()));
    }
    if (!source.field || !final->field || final->field->fields != fields ||
        final->volumes.size() != source.volumes.size() ||
        source.field->massesKilograms.size() != source.volumes.size()) {
        return std::unexpected("Missing or inconsistent S05 fields for initial exchange");
    }
    for (std::size_t point = 0; point < final->volumes.size(); ++point) {
        const auto& before = source.volumes[point];
        const auto& after = final->volumes[point];
        const auto difference = [point](std::string_view quantity, world::Vector3Double first,
                                        world::Vector3Double second) {
            return std::unexpected(std::format("S05 {} changed at point {} from ({}, {}, {}) to ({}, {}, {})", quantity,
                                               point, first.coordinateX, first.coordinateY, first.coordinateZ,
                                               second.coordinateX, second.coordinateY, second.coordinateZ));
        };
        if (source.field->massesKilograms[point] != final->field->massesKilograms[point]) {
            return std::unexpected(std::format("S05 mass changed at point {} from {} kg to {} kg", point,
                                               source.field->massesKilograms[point],
                                               final->field->massesKilograms[point]));
        }
        if (before.centroidMeters != after.centroidMeters) {
            return difference("centroid (m)", before.centroidMeters, after.centroidMeters);
        }
        if (before.meanAccelerationMetersPerSecondSquared != after.meanAccelerationMetersPerSecondSquared) {
            return difference("acceleration (m/s²)", before.meanAccelerationMetersPerSecondSquared,
                              after.meanAccelerationMetersPerSecondSquared);
        }
        if (before.forceNewtons != after.forceNewtons) {
            return difference("force (N)", before.forceNewtons, after.forceNewtons);
        }
        if (before.torqueAboutCentroidNewtonMeters != after.torqueAboutCentroidNewtonMeters) {
            return difference("torque (N m)", before.torqueAboutCentroidNewtonMeters,
                              after.torqueAboutCentroidNewtonMeters);
        }
        if (before.selfEnergyJoules != after.selfEnergyJoules) {
            return std::unexpected(std::format("S05 self energy changed at point {} from {} J to {} J", point,
                                               before.selfEnergyJoules, after.selfEnergyJoules));
        }
    }
    if (final->potentialEnergyJoules != source.potentialEnergyJoules) {
        return std::unexpected(std::format("S05 gravitational energy changed from {:.17g} J to {:.17g} J",
                                           source.potentialEnergyJoules, final->potentialEnergyJoules));
    }
    return final;
}
} // namespace derivean::engine::seededPlanet
