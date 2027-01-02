#pragma once

#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-collision-tile/schema/SurfaceCollisionPatch.hpp"

#include <Jolt/Physics/Collision/Shape/Shape.h>
#include <array>
#include <cstdint>
#include <expected>
#include <glm/vec2.hpp>
#include <string>

namespace derivean::simulation::crustalImpacts {
struct RegionalImpactCraterSet;
}

namespace derivean::engine {
namespace terrainArchetypes {
struct DirectColumnTriangleCache;
} // namespace terrainArchetypes

namespace surfaceExplorer {

struct PlanetarySurfaceRelief;
struct SingleDelaunayTriangleRegion;
struct SurfaceExplorer;
struct SurfaceRelief;

namespace detail {

inline constexpr int surfaceCollisionTileWidth = static_cast<int>(cellsPerSurfaceChunkSide);
inline constexpr int surfaceCollisionTileVerticesPerSide = surfaceCollisionTileWidth + 1;
inline constexpr float surfaceCollisionCellMeters = 1.0f / static_cast<float>(surfaceCellsPerMeter);
inline constexpr double surfaceCollisionUniformToleranceMeters = 1.0e-4;
using SurfaceCollisionTileElevations =
    std::array<std::array<float, surfaceCollisionTileVerticesPerSide>, surfaceCollisionTileVerticesPerSide>;

struct DynamicCollisionOverlayOverlap {
    bool touchesLocalFlow = false;
    bool touchesLiveBolideCraters = false;
    bool touchesLiveSeismicEdits = false;
};

[[nodiscard]] DynamicCollisionOverlayOverlap detectDynamicCollisionOverlayOverlap(
    const SurfaceRelief& relief, const SurfaceExplorer& explorer, double radiusMeters, glm::dvec2 minimumChartMeters,
    glm::dvec2 maximumChartMeters) noexcept;

[[nodiscard]] double sampleSurfaceCollisionCornerElevationMeters(
    const SurfaceExplorer& explorer, const SurfaceRelief& relief, const PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::ivec2 cornerCell, bool touchesDynamicOverlay, std::uint32_t& triangleHintInOut,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    const SingleDelaunayTriangleRegion* singleTriangle,
    terrainArchetypes::DirectColumnTriangleCache* triangleCache = nullptr) noexcept;

[[nodiscard]] std::expected<JPH::RefConst<JPH::Shape>, std::string> tryBuildContinuousSurfaceCollisionTileShape(
    const SurfaceCollisionTileElevations& elevations);

[[nodiscard]] JPH::RefConst<JPH::Shape> buildContinuousSurfaceCollisionTileShape(
    const SurfaceCollisionTileElevations& elevations);

[[nodiscard]] SurfaceCollisionTile finalizeSurfaceCollisionTile(const SurfaceCollisionTileElevations& elevations,
                                                                double minimumElevationMeters,
                                                                double maximumElevationMeters);

[[nodiscard]] std::expected<JPH::RefConst<JPH::Shape>, std::string> tryBuildSingleSurfaceCollisionTileShape(
    const SurfaceCollisionTile& tile);

[[nodiscard]] JPH::RefConst<JPH::Shape> buildSingleSurfaceCollisionTileShape(const SurfaceCollisionTile& tile);

} // namespace detail
} // namespace surfaceExplorer
} // namespace derivean::engine
