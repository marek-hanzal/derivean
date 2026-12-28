#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <limits>
#include <optional>

namespace derivean::engine::surfaceExplorer::detail {

struct VolumetricMultiSpanAirClearance {
    double localFloorElevationMeters = 0.0;
    double localCeilingElevationMeters = std::numeric_limits<double>::infinity();
    double highestSolidRoofElevationMeters = 0.0;
    bool hasLocalCeiling = false;
    bool isInsideUnobstructedAirGap = false;
    bool isBelowHighestRoof = false;
};

[[nodiscard]] std::optional<VolumetricMultiSpanAirClearance> evaluateVolumetricColumnAirClearanceAtElevation(
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, double radiusMeters, glm::dvec2 chartPositionMeters,
    double queryFeetElevationMeters, double observerHeightMeters, std::uint32_t& triangleHintInOut) noexcept;

[[nodiscard]] std::optional<VolumetricMultiSpanAirClearance> evaluateVolumetricFootprintAirClearanceAtElevation(
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, double radiusMeters, glm::dvec2 centerChartMeters,
    double queryFeetElevationMeters, double observerHeightMeters) noexcept;

} // namespace derivean::engine::surfaceExplorer::detail
