#include "terrain-tile-manager/fn/CompileTerrainTile.hpp"

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidTile.hpp"
#include "archetype-fluid/schema/ArchetypeFluidTileKey.hpp"
#include "archetype-instances/fn/CompileTileArchetypeInstances.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlayFootprints.hpp"
#include "surface-volumetric-terrain/fn/PackVolumetricTerrainGpuVertices.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainBrickCulling.hpp"
#include "surface-volumetric-terrain/schema/VolumetricHorizontalFootprintPlan.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeFluidFast.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/CompileCdlodHeightfieldTile.hpp"
#include "three-band-terrain/fn/InternalBandBReliefAnalysis.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <limits>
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

[[nodiscard]] bool tileRequiresNearFieldDualContouring(const TerrainTileBoundsKey& boundsKey,
                                                       const engine::terrainArchetypes::ArchetypeLodContext& lodContext,
                                                       const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                       const engine::surfaceExplorer::SurfaceRelief& relief,
                                                       double planetRadiusMeters, bool& sawAnyWaterProbeOut) noexcept {
    sawAnyWaterProbeOut = false;
    if (lodContext.lodLevel > cdlodMaximumVolumetricHybridLodLevel ||
        boundsKey.edgeMeters > cdlodMaximumVolumetricHybridEdgeMeters) {
        return false;
    }
    const double minimumEast = static_cast<double>(boundsKey.westMeters);
    const double minimumSouth = static_cast<double>(boundsKey.northMeters);
    const double edgeDouble = static_cast<double>(boundsKey.edgeMeters);
    const auto liveOverlap = engine::surfaceVolumetricTerrain::detail::detectVolumetricLiveOverlayFootprintOverlap(
        &relief, explorer, planetRadiusMeters, {minimumEast, minimumSouth},
        {minimumEast + edgeDouble, minimumSouth + edgeDouble}, false);
    if (liveOverlap.touchesLiveBolideCraters || liveOverlap.touchesLiveSeismicEdits ||
        liveOverlap.touchesStratifiedContinuum) {
        sawAnyWaterProbeOut = true;
        return true;
    }

    constexpr engine::terrainArchetypes::ArchetypeDebugSettings probeDebugSettings{
        .enableMicroLayer = false,
        .enableInstanceChannel = false,
    };
    const engine::terrainArchetypes::LiveArchetypeEvents liveEvents{};
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    bool requiresThreeDimensional = false;
    constexpr std::array<double, 5U> fractions{{-0.125, 0.1875, 0.5, 0.8125, 1.125}};
    for (const double southFraction : fractions) {
        const double southMeters = minimumSouth + southFraction * edgeDouble;
        for (const double eastFraction : fractions) {
            const double eastMeters = minimumEast + eastFraction * edgeDouble;
            const glm::dvec3 direction = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
                explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
            const auto worldContext = engine::terrainArchetypes::sampleWorldArchetypeContextDirect(
                relief, core::Vector3Double{direction.x, direction.y, direction.z}, planetRadiusMeters, triangleHint,
                liveEvents);
            sawAnyWaterProbeOut = sawAnyWaterProbeOut || worldContext.hasWater;
            if (requiresThreeDimensional && sawAnyWaterProbeOut) {
                continue;
            }
            const auto regionalWeights =
                engine::terrainArchetypes::evaluateRegionalArchetype(worldContext, probeDebugSettings);
            if (engine::terrainArchetypes::regionalWeightsMayCarryTerrestrialChannelFluid(regionalWeights)) {
                sawAnyWaterProbeOut = true;
            }
            if (requiresThreeDimensional) {
                continue;
            }
            const auto localFeature = engine::terrainArchetypes::evaluateLocalFeatureArchetype(
                worldContext.worldPositionMeters, worldContext, regionalWeights, lodContext, probeDebugSettings);
            sawAnyWaterProbeOut = sawAnyWaterProbeOut || localFeature.fluid.hasFluid;
            if (localFeature.volume.threeDimensionalDetailAmplitudeMeters >
                cdlodVolumetricOverhangAmplitudeThresholdMeters) {
                requiresThreeDimensional = true;
            }
        }
    }
    return requiresThreeDimensional;
}

void compileNearFieldDualContouringTile(const TerrainTileBoundsKey& boundsKey,
                                        const TerrainTileContentRevision& contentRevision,
                                        const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                        const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                                        bool sawAnyWaterProbe, CompiledTerrainTile& compiledOut) {
    using namespace engine::surfaceVolumetricTerrain;

    const auto& planetary = *relief.planetaryCells;
    // Subdivide 16/32/64 m near-field overhang tiles into 2x2 sub-bricks of 8/16/32 m (0.5/1.0/2.0 m 3D voxels) with
    // verified F1 [0, edge] zero-overhang perimeter alignment.
    const std::int32_t subEdgeMeters =
        std::max(boundsKey.edgeMeters / 2, static_cast<std::int32_t>(volumetricMinimumBrickEdgeMeters));
    const auto subEdgeUnsigned = static_cast<std::uint32_t>(subEdgeMeters);
    bool ownsConsolidatedSeaIce = false;

    std::vector<world::VolumetricTerrainGpuVertex> slabVertices;
    std::vector<std::uint16_t> slabPaddedIndices;
    for (std::int32_t southSub = 0; southSub < 2; ++southSub) {
        for (std::int32_t eastSub = 0; eastSub < 2; ++eastSub) {
            const std::int32_t subWest = boundsKey.westMeters + eastSub * subEdgeMeters;
            const std::int32_t subNorth = boundsKey.northMeters + southSub * subEdgeMeters;
            std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
            const VolumetricHorizontalFootprintPlan footprintPlan = evaluateVolumetricHorizontalFootprintPlan(
                explorer, planetary, planetRadiusMeters, subWest, subNorth, subEdgeUnsigned, triangleHint, &relief);
            ownsConsolidatedSeaIce = ownsConsolidatedSeaIce || footprintPlan.hasConsolidatedSeaIce ||
                                     footprintPlan.hasPlanetaryConsolidatedSeaIce;
            if (!footprintPlan.valid) {
                continue;
            }
            const VolumetricTerrainColumnGrid columnGrid = sampleVolumetricTerrainColumnGrid(
                explorer, planetary, planetRadiusMeters, subWest, subNorth, subEdgeUnsigned, &relief);
            if (!columnGrid.valid) {
                continue;
            }
            const std::vector<VolumetricTerrainBrickKey> slabKeys =
                planVolumetricTerrainBricksFromColumnGrid(columnGrid, 0U);
            for (const VolumetricTerrainBrickKey& slabKey : slabKeys) {
                const VolumetricTerrainBrickMesh brickMesh =
                    buildVolumetricTerrainBrickMesh(columnGrid, slabKey, false);
                if (!brickMesh.valid || brickMesh.empty || brickMesh.vertices.empty() ||
                    brickMesh.triangleIndices.empty()) {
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
                const auto localFirstIndex =
                    static_cast<std::uint32_t>(compiledOut.volumetricSolidPaddedIndices.size());
                compiledOut.volumetricSolidVertices.insert(compiledOut.volumetricSolidVertices.end(),
                                                           slabVertices.begin(), slabVertices.end());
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
        }
    }

    compiledOut.hasSolidGeometry = !compiledOut.volumetricSolidSubDraws.empty();
    compiledOut.representationKind = TerrainTileRepresentationKind::VolumetricDualContouring;

    if (sawAnyWaterProbe) {
        const archetypeFluid::ArchetypeFluidTileKey fluidKey{
            .westMeters = boundsKey.westMeters,
            .northMeters = boundsKey.northMeters,
            .edgeMeters = boundsKey.edgeMeters,
            .sourceMatterRevision = contentRevision.sourceMatterRevision,
            .liveOverlayRevision = contentRevision.liveOverlayRevision,
        };
        compiledOut.fluidTile = archetypeFluid::buildArchetypeFluidTile(fluidKey, explorer, relief, planetRadiusMeters);
        const bool excludeOpaqueSeaIceFluid =
            compiledOut.hasSolidGeometry &&
            compiledOut.fluidTile.passKind == archetypeFluid::ArchetypeFluidPassKind::Opaque &&
            (ownsConsolidatedSeaIce || compiledOut.fluidTile.minimumIceCoverFraction >=
                                           archetypeFluid::archetypeFluidOpaqueConsolidatedIceThreshold);
        if (excludeOpaqueSeaIceFluid) {
            compiledOut.fluidTile.vertices.clear();
            compiledOut.fluidTile.passKind = archetypeFluid::ArchetypeFluidPassKind::Empty;
            compiledOut.fluidTile.hasFluid = false;
        }
        compiledOut.hasFluidGeometry =
            compiledOut.fluidTile.hasFluid &&
            compiledOut.fluidTile.passKind != archetypeFluid::ArchetypeFluidPassKind::Empty &&
            !compiledOut.fluidTile.vertices.empty();
    }
    if (compiledOut.hasSolidGeometry) {
        std::vector<archetypeInstances::VolumetricSupportSubDrawRange> supportRanges;
        supportRanges.reserve(compiledOut.volumetricSolidSubDraws.size());
        for (const VolumetricSolidSubDraw& subDraw : compiledOut.volumetricSolidSubDraws) {
            supportRanges.push_back({subDraw.localFirstVertex, subDraw.localFirstIndex, subDraw.triangleIndexCount});
        }
        archetypeInstances::compileVolumetricTileArchetypeInstances(
            boundsKey.westMeters, boundsKey.northMeters, boundsKey.edgeMeters,
            computeCdlodLodLevelForEdgeMeters(boundsKey.edgeMeters), explorer, relief, planetRadiusMeters,
            compiledOut.volumetricSolidVertices, compiledOut.volumetricSolidPaddedIndices, supportRanges,
            compiledOut.archetypeInstances);
        compiledOut.hasArchetypeInstances = !compiledOut.archetypeInstances.empty();
    }
}

} // namespace

CompiledTerrainTile compileTerrainTile(const TerrainTileBoundsKey& boundsKey,
                                       const TerrainTileContentRevision& contentRevision,
                                       const engine::terrainArchetypes::ArchetypeLodContext& lodContext,
                                       const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                       const engine::surfaceExplorer::SurfaceRelief& relief,
                                       double planetRadiusMeters) {
    CompiledTerrainTile compiled{
        .boundsKey = boundsKey,
        .contentRevision = contentRevision,
    };
    if (!relief.planetaryCells || !relief.planetaryCells->grid || !(planetRadiusMeters > 0.0) ||
        boundsKey.edgeMeters <= 0) {
        return compiled;
    }

    bool sawAnyWaterProbe = false;
    if (tileRequiresNearFieldDualContouring(boundsKey, lodContext, explorer, relief, planetRadiusMeters,
                                            sawAnyWaterProbe)) {
        compileNearFieldDualContouringTile(boundsKey, contentRevision, explorer, relief, planetRadiusMeters,
                                           sawAnyWaterProbe, compiled);
    } else {
        compileCdlodHeightfieldTile(boundsKey, lodContext, explorer, relief, planetRadiusMeters, compiled);
    }
    compiled.valid = true;
    return compiled;
}

} // namespace derivean::render::terrainTileManager
