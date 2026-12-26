#pragma once

#include "column-tectonics/schema/CellSlabDrivingForces.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstddef>
#include <span>

namespace derivean::simulation::columnTectonics::detail {

[[nodiscard]] double projectAndClampTangentForce(core::Vector3Double& forceVector,
                                                 const core::Vector3Double& surfaceNormal,
                                                 double maximumMagnitudeNewtons) noexcept;

[[nodiscard]] CellSlabDrivingForces accumulateCellSlabDrivingForces(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::size_t cellIndex, double gravity, double effectiveSlabLength, std::span<const double> activeEdgeYieldFraction,
    std::span<const core::Vector3Double> overridePlateVelocityVectorsMetersPerSecond) noexcept;

} // namespace derivean::simulation::columnTectonics::detail
