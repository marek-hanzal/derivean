#pragma once

#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceSession {

[[nodiscard]] inline const simulation::crustalImpacts::BolideSpeciesCatalog& sharedBolideSpeciesCatalog() {
    static const auto catalog =
        simulation::crustalImpacts::resolveBolideSpeciesCatalog(simulation::thermodynamics::defaultComponentLaws());
    return catalog;
}

[[nodiscard]] inline double computePlanetEscapeVelocityMetersPerSecond(double surfaceGravityMetersPerSecondSquared,
                                                                       double planetRadiusMeters) noexcept {
    return std::sqrt(std::max(1.0, 2.0 * surfaceGravityMetersPerSecondSquared * std::max(planetRadiusMeters, 1.0)));
}

[[nodiscard]] inline simulation::crustalImpacts::LocalImpactTargetProperties sampleSnapshotImpactTargetProperties(
    const planetRun::Snapshot& snapshot, double surfaceGravityMetersPerSecondSquared,
    double escapeVelocityMetersPerSecond, const core::Vector3Double& directionUnit) noexcept {
    if (const auto* columns = snapshot.columns();
        columns != nullptr && columns->grid != nullptr && columns->columnCount() > 0U) {
        const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*columns->grid, directionUnit);
        return simulation::columnImpacts::sampleColumnImpactTargetProperties(*columns, columnIndex,
                                                                             escapeVelocityMetersPerSecond);
    }
    simulation::crustalImpacts::LocalImpactTargetProperties properties{};
    properties.planetRadiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    properties.surfaceGravityMetersPerSecondSquared = surfaceGravityMetersPerSecondSquared;
    properties.escapeVelocityMetersPerSecond = escapeVelocityMetersPerSecond;
    return properties;
}

} // namespace derivean::engine::surfaceSession
