#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "radial-mechanics/fn/SolveHydrostaticEquilibrium.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::radialMechanics {

[[nodiscard]] double computeSolidAngleWeightedMeanRadius(std::span<const double> surfaceRadiiMeters,
                                                         std::span<const double> solidAnglesSteradians) noexcept;

// Commits relaxed shell radii, centroids, and exact reversible trapezoidal pressure-volume work
// while recording deterministic safety-clamp counts in the hydrostatic summary.
[[nodiscard]] std::expected<HydrostaticRelaxationSummary, std::string> finalizeHydrostaticFields(
    world::MaterialFields& fields, std::span<const double> previousVolumesCubicMeters,
    std::span<const double> previousPressuresPascals, std::span<const double> previousInternalEnergiesJoules,
    std::span<const double> previousSurfaceRadiiMeters, std::span<const double> targetPressuresPascals,
    double meanSurfaceRadiusBeforeMeters, std::uint32_t iterationCount, std::uint64_t pressureCeilingClampCount,
    std::uint64_t gravityFloorClampCount);

} // namespace derivean::simulation::radialMechanics
