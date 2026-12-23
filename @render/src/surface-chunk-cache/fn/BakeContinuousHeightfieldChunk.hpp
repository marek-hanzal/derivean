#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "regional-surface-walls/schema/SurfaceChunkContinuousGrid.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

inline constexpr std::size_t continuousHeightfieldPaddedElevationCount =
    heightfieldPaddedVerticesPerSide * heightfieldPaddedVerticesPerSide;
inline constexpr std::size_t continuousHeightfieldVertexCount = heightfieldVerticesPerSide * heightfieldVerticesPerSide;

struct PreparedHeightfieldRegionContext {
    double spacingMeters = 0.0;
    glm::dvec2 originMeters{0.0};
    std::uint32_t hintTriangleIndex = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    engine::surfaceExplorer::SingleDelaunayTriangleRegion singleTriangleRegion{};
    const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters = nullptr;
    const engine::surfaceExplorer::SingleDelaunayTriangleRegion* activeSingleTriangle = nullptr;
};

[[nodiscard]] inline PreparedHeightfieldRegionContext prepareContinuousHeightfieldRegionContext(
    glm::vec4 chunk, std::uint32_t hintSeed, const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    simulation::crustalImpacts::RegionalImpactCraterSet& regionalImpactCratersStorage) {
    PreparedHeightfieldRegionContext context{};
    context.spacingMeters =
        static_cast<double>(chunk.z) / static_cast<double>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    context.originMeters = glm::dvec2{chunk.x, chunk.y};
    context.hintTriangleIndex = hintSeed;
    regionalImpactCratersStorage.valid = false;
    engine::surfaceExplorer::prepareChartRegionImpactCraters(
        planetary, explorer, radiusMeters, context.originMeters - glm::dvec2{context.spacingMeters},
        context.originMeters + glm::dvec2{static_cast<double>(chunk.z) + context.spacingMeters},
        regionalImpactCratersStorage, &context.hintTriangleIndex, &context.singleTriangleRegion);
    context.activeRegionalCraters = regionalImpactCratersStorage.valid ? &regionalImpactCratersStorage : nullptr;
    context.activeSingleTriangle = context.singleTriangleRegion.valid ? &context.singleTriangleRegion : nullptr;
    return context;
}

void commitContinuousHeightfieldRoofWords(
    CachedSurfaceChunkGeometry& output, glm::vec4 chunk,
    const std::array<float, continuousHeightfieldPaddedElevationCount + 3U>& primaryElevations,
    const std::array<float, continuousHeightfieldVertexCount + 3U>& primaryTemperatures,
    const std::array<float, continuousHeightfieldVertexCount + 3U>& primaryAlbedos);

void bakeContinuousHeightfieldChunk(CachedSurfaceChunkGeometry& output, glm::vec4 chunk, std::uint32_t hintSeed,
                                    const engine::surfaceExplorer::SurfaceRelief& relief,
                                    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                    bool usesLocalFlow, const ChunkMagmaCrustContext* magmaCrustOverride = nullptr,
                                    bool separateTranslucentWater = false);

void appendHeightfieldSeamSkirt(
    std::vector<glm::vec4>& wallWords, glm::vec4 chunk, const SurfaceBorderSideDescriptor& descriptor,
    const SampledChunkCells* cells, const SampledSurfaceCell* uniformCell,
    const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, bool usesLocalFlow,
    std::uint32_t& hintTriangleIndex, const SurfaceChunkContinuousGrid* continuousGrid = nullptr,
    const ChunkMagmaCrustContext* magmaCrustOverride = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr);

} // namespace derivean::render::world
