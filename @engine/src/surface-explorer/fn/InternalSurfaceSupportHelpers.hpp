#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <optional>

namespace derivean::engine::surfaceExplorer::detail {

inline constexpr double surfaceFootprintReachMeters =
    surfacePlayerRadiusMeters + surfacePlayerSkinMeters - surfacePlayerContactToleranceMeters;
inline constexpr int surfaceFootprintExtentCells =
    1 + static_cast<int>(surfaceFootprintReachMeters * surfaceCellsPerMeter);
inline constexpr int surfaceFootprintWidthCells = 2 * surfaceFootprintExtentCells + 1;

[[nodiscard]] inline bool hasValidSurfaceChartInputs(double radiusMeters, glm::dvec2 chartPositionMeters) noexcept {
    return std::isfinite(radiusMeters) && radiusMeters > 0.0 && std::isfinite(chartPositionMeters.x) &&
           std::isfinite(chartPositionMeters.y);
}

[[nodiscard]] inline double interpolateHeightfieldTriangleMeters(double northWestMeters, double northEastMeters,
                                                                 double southWestMeters, double southEastMeters,
                                                                 double fractionEast, double fractionSouth) noexcept {
    // Match render::world::buildSurfaceIndexGrid() SW-NE diagonal: (NW, SW, NE) for u+v<=1, (NE, SW, SE) for u+v>1.
    if (fractionEast + fractionSouth <= 1.0) {
        return northWestMeters + fractionEast * (northEastMeters - northWestMeters) +
               fractionSouth * (southWestMeters - northWestMeters);
    }
    return southEastMeters + (1.0 - fractionEast) * (southWestMeters - southEastMeters) +
           (1.0 - fractionSouth) * (northEastMeters - southEastMeters);
}

[[nodiscard]] bool isUniformFlatReferenceRelief(const SurfaceRelief& relief) noexcept;

[[nodiscard]] glm::dvec3 computeSurfaceCornerDirection(const SurfaceExplorer& explorer, double radiusMeters,
                                                       glm::ivec2 cornerGrid) noexcept;

[[nodiscard]] double sampleContinuousSurfaceCornerMeters(
    const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief, glm::ivec2 cornerGrid,
    std::uint32_t& triangleHintInOut,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* cascadeOptions = nullptr) noexcept;

// Evaluates the exact triangle-interpolated continuous heightfield elevation on the 0.25 m corner grid matching
// render::world::buildSurfaceIndexGrid() and Jolt continuous collision tiles.
[[nodiscard]] double evaluateContinuousSurfaceElevationMeters(
    const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief, glm::dvec2 chartPositionMeters,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* cascadeOptions = nullptr) noexcept;

// Evaluates sculpted planetary land-archetype elevation when an active land archetype applies; returns nullopt on
// oceans, magma lakes, or flat reference relief so callers fall back to continuous heightfield corners.
[[nodiscard]] std::optional<double> evaluatePlanetaryArchetypeGroundElevationMeters(
    const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief,
    glm::dvec2 chartPositionMeters) noexcept;

// Evaluates the highest continuous heightfield point across the explorer's circular footprint whose elevation does not
// exceed maximumAcceptedElevationMeters.
[[nodiscard]] double computeContinuousFootprintMaximumElevationMeters(
    const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief,
    double maximumAcceptedElevationMeters = std::numeric_limits<double>::infinity()) noexcept;

[[nodiscard]] double fitSurfaceFeetElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                                   const SurfaceRelief& relief, double requestedMeters,
                                                   const SurfaceRelief* previous = nullptr) noexcept;

} // namespace derivean::engine::surfaceExplorer::detail
