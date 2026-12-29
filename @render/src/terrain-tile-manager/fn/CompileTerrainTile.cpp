#include "terrain-tile-manager/fn/CompileTerrainTile.hpp"

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidTile.hpp"
#include "archetype-fluid/schema/ArchetypeFluidTileKey.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/PackVolumetricTerrainGpuVertices.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainBrickCulling.hpp"
#include "surface-volumetric-terrain/schema/VolumetricHorizontalFootprintPlan.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "three-band-terrain/fn/BuildBandBMeshletTile.hpp"
#include "three-band-terrain/fn/InternalBandBReliefAnalysis.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::render::terrainTileManager {
namespace {

void expandCurvedBounds(glm::vec3& minimumCurvedInOut, glm::vec3& maximumCurvedInOut, bool& hasBoundsInOut,
                        glm::vec3 candidateMinimum, glm::vec3 candidateMaximum) noexcept {
    if (!hasBoundsInOut) {
        minimumCurvedInOut = candidateMinimum;
        maximumCurvedInOut = candidateMaximum;
        hasBoundsInOut = true;
        return;
    }
    minimumCurvedInOut = glm::min(minimumCurvedInOut, candidateMinimum);
    maximumCurvedInOut = glm::max(maximumCurvedInOut, candidateMaximum);
}

void expandCurvedBoundsFromFluidTile(const TerrainTileKey& tileKey,
                                     const archetypeFluid::CompiledArchetypeFluidTile& fluidTile,
                                     double planetRadiusMeters, glm::vec3& minimumCurvedInOut,
                                     glm::vec3& maximumCurvedInOut, bool& hasBoundsInOut) noexcept {
    if (!fluidTile.hasFluid || fluidTile.vertices.empty()) {
        return;
    }
    double minimumElevationMeters = std::numeric_limits<double>::infinity();
    double maximumElevationMeters = -std::numeric_limits<double>::infinity();
    for (const archetypeFluid::ArchetypeFluidGpuVertex& vertex : fluidTile.vertices) {
        const double elevationMeters = static_cast<double>(vertex.chartPositionAndDepthMeters.y);
        if (std::isfinite(elevationMeters)) {
            minimumElevationMeters = std::min(minimumElevationMeters, elevationMeters);
            maximumElevationMeters = std::max(maximumElevationMeters, elevationMeters);
        }
    }
    if (!std::isfinite(minimumElevationMeters) || !std::isfinite(maximumElevationMeters)) {
        return;
    }
    const double minimumEastMeters = static_cast<double>(tileKey.westMeters);
    const double minimumSouthMeters = static_cast<double>(tileKey.northMeters);
    const double edgeMeters = static_cast<double>(tileKey.edgeMeters);
    glm::vec3 fluidMinimumCurved{0.0f};
    glm::vec3 fluidMaximumCurved{0.0f};
    world::detail::expandBandBTileCurvedBounds(minimumEastMeters, minimumEastMeters + edgeMeters, minimumSouthMeters,
                                               minimumSouthMeters + edgeMeters, minimumElevationMeters - 2.0,
                                               maximumElevationMeters + 2.0, planetRadiusMeters, fluidMinimumCurved,
                                               fluidMaximumCurved);
    expandCurvedBounds(minimumCurvedInOut, maximumCurvedInOut, hasBoundsInOut, fluidMinimumCurved, fluidMaximumCurved);
}

void compileVolumetricSolidPayload(const TerrainTileKey& tileKey,
                                   const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                   const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                                   CompiledTerrainTile& compiledOut, bool& footprintHasConsolidatedSeaIceOut) {
    using namespace engine::surfaceVolumetricTerrain;

    footprintHasConsolidatedSeaIceOut = false;
    const auto& planetary = *relief.planetaryCells;
    const auto brickEdgeMeters = static_cast<std::uint32_t>(tileKey.edgeMeters);
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    const VolumetricHorizontalFootprintPlan footprintPlan = evaluateVolumetricHorizontalFootprintPlan(
        explorer, planetary, planetRadiusMeters, tileKey.westMeters, tileKey.northMeters, brickEdgeMeters, triangleHint,
        &relief);
    footprintHasConsolidatedSeaIceOut =
        footprintPlan.hasConsolidatedSeaIce || footprintPlan.hasPlanetaryConsolidatedSeaIce;
    if (!footprintPlan.valid) {
        return;
    }

    const VolumetricTerrainColumnGrid columnGrid = sampleVolumetricTerrainColumnGrid(
        explorer, planetary, planetRadiusMeters, tileKey.westMeters, tileKey.northMeters, brickEdgeMeters, &relief);
    if (!columnGrid.valid) {
        return;
    }

    const std::vector<VolumetricTerrainBrickKey> slabKeys = planVolumetricTerrainBricksFromColumnGrid(columnGrid, 0U);
    if (slabKeys.empty()) {
        return;
    }

    std::vector<world::VolumetricTerrainGpuVertex> slabVertices;
    std::vector<std::uint16_t> slabPaddedIndices;
    compiledOut.volumetricSolidSubDraws.reserve(slabKeys.size());
    for (const VolumetricTerrainBrickKey& slabKey : slabKeys) {
        const VolumetricTerrainBrickMesh brickMesh = buildVolumetricTerrainBrickMesh(columnGrid, slabKey, false);
        if (!brickMesh.valid || brickMesh.empty || brickMesh.vertices.empty() || brickMesh.triangleIndices.empty()) {
            continue;
        }
        std::uint32_t slabTriangleIndexCount = 0U;
        if (!world::packVolumetricTerrainBrickMesh(brickMesh, slabVertices, slabPaddedIndices,
                                                   slabTriangleIndexCount) ||
            slabVertices.empty() || slabTriangleIndexCount < 3U) {
            continue;
        }
        glm::vec3 slabMinimumCurved{0.0f};
        glm::vec3 slabMaximumCurved{0.0f};
        world::computeVolumetricBrickCurvedBounds(slabKey, brickMesh.minimumElevationMeters,
                                                 brickMesh.maximumElevationMeters, planetRadiusMeters,
                                                 slabMinimumCurved, slabMaximumCurved);

        const auto localFirstVertex = static_cast<std::uint32_t>(compiledOut.volumetricSolidVertices.size());
        const auto localFirstIndex = static_cast<std::uint32_t>(compiledOut.volumetricSolidPaddedIndices.size());
        compiledOut.volumetricSolidVertices.insert(compiledOut.volumetricSolidVertices.end(), slabVertices.begin(),
                                                   slabVertices.end());
        compiledOut.volumetricSolidPaddedIndices.insert(compiledOut.volumetricSolidPaddedIndices.end(),
                                                        slabPaddedIndices.begin(), slabPaddedIndices.end());
        compiledOut.volumetricSolidSubDraws.push_back(VolumetricSolidSubDraw{
            .localFirstVertex = localFirstVertex,
            .localFirstIndex = localFirstIndex,
            .triangleIndexCount = slabTriangleIndexCount,
            .minimumCurvedMeters = slabMinimumCurved,
            .maximumCurvedMeters = slabMaximumCurved,
        });
        expandCurvedBounds(compiledOut.minimumCurvedMeters, compiledOut.maximumCurvedMeters,
                           compiledOut.hasCurvedBounds, slabMinimumCurved, slabMaximumCurved);
    }

    compiledOut.hasSolidGeometry = !compiledOut.volumetricSolidSubDraws.empty();
}

void compileMeshletSolidPayload(const TerrainTileKey& tileKey, const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                                CompiledTerrainTile& compiledOut) {
    const world::BandBMeshletTileKey meshletKey{
        .boundsKey = {tileKey.westMeters, tileKey.northMeters, tileKey.edgeMeters},
        .coarseEdgesMask = 0U,
    };
    world::CompiledBandBMeshletTile meshletTile =
        world::buildBandBMeshletTile(meshletKey, explorer, relief, planetRadiusMeters);
    if (!meshletTile.valid || !meshletTile.eligibleForBandB || meshletTile.vertices.empty() ||
        meshletTile.triangleIndexCount < 3U) {
        return;
    }

    compiledOut.meshletSolidVertices = std::move(meshletTile.vertices);
    compiledOut.meshletSolidPaddedIndices = std::move(meshletTile.paddedIndices);
    if ((compiledOut.meshletSolidPaddedIndices.size() & 1U) != 0U) {
        compiledOut.meshletSolidPaddedIndices.push_back(0U);
    }
    compiledOut.meshletSolidTriangleIndexCount = meshletTile.triangleIndexCount;
    compiledOut.stratigraphicShellBlock = meshletTile.stratigraphicShellBlock;
    compiledOut.hasActiveShellBlock = meshletTile.hasActiveShellBlock;
    compiledOut.hasSolidGeometry = true;
    expandCurvedBounds(compiledOut.minimumCurvedMeters, compiledOut.maximumCurvedMeters, compiledOut.hasCurvedBounds,
                       meshletTile.minimumCurvedMeters, meshletTile.maximumCurvedMeters);
}

} // namespace

CompiledTerrainTile compileTerrainTile(const TerrainTileKey& tileKey,
                                       const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                       const engine::surfaceExplorer::SurfaceRelief& relief,
                                       double planetRadiusMeters) {
    CompiledTerrainTile compiled{.key = tileKey};
    if (!relief.planetaryCells || !relief.planetaryCells->grid || !(planetRadiusMeters > 0.0) ||
        tileKey.edgeMeters <= 0) {
        return compiled;
    }

    bool volumetricOwnsConsolidatedSeaIce = false;
    if (tileKey.representationKind == TerrainTileRepresentationKind::VolumetricDualContouring) {
        compileVolumetricSolidPayload(tileKey, explorer, relief, planetRadiusMeters, compiled,
                                      volumetricOwnsConsolidatedSeaIce);
    } else {
        compileMeshletSolidPayload(tileKey, explorer, relief, planetRadiusMeters, compiled);
    }

    const archetypeFluid::ArchetypeFluidTileKey fluidKey{
        .westMeters = tileKey.westMeters,
        .northMeters = tileKey.northMeters,
        .edgeMeters = tileKey.edgeMeters,
        .sourceMatterRevision = tileKey.sourceMatterRevision,
        .liveOverlayRevision = tileKey.liveOverlayRevision,
    };
    compiled.fluidTile = archetypeFluid::buildArchetypeFluidTile(fluidKey, explorer, relief, planetRadiusMeters);

    // Exclude opaque sea-ice fluid when volumetric Dual Contouring already owns solid consolidated sea ice on the tile.
    const bool excludeOpaqueSeaIceFluid =
        tileKey.representationKind == TerrainTileRepresentationKind::VolumetricDualContouring &&
        compiled.hasSolidGeometry && compiled.fluidTile.passKind == archetypeFluid::ArchetypeFluidPassKind::Opaque &&
        (volumetricOwnsConsolidatedSeaIce ||
         compiled.fluidTile.minimumIceCoverFraction >= archetypeFluid::archetypeFluidOpaqueConsolidatedIceThreshold);
    if (excludeOpaqueSeaIceFluid) {
        compiled.fluidTile.vertices.clear();
        compiled.fluidTile.passKind = archetypeFluid::ArchetypeFluidPassKind::Empty;
        compiled.fluidTile.hasFluid = false;
    }

    compiled.hasFluidGeometry = compiled.fluidTile.hasFluid &&
                                compiled.fluidTile.passKind != archetypeFluid::ArchetypeFluidPassKind::Empty &&
                                !compiled.fluidTile.vertices.empty();
    if (compiled.hasFluidGeometry) {
        expandCurvedBoundsFromFluidTile(tileKey, compiled.fluidTile, planetRadiusMeters, compiled.minimumCurvedMeters,
                                        compiled.maximumCurvedMeters, compiled.hasCurvedBounds);
    }
    compiled.valid = true;
    return compiled;
}

} // namespace derivean::render::terrainTileManager
