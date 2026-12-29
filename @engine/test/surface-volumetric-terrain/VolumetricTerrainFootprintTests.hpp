#pragma once

#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <cstdint>
#include <cstdio>

namespace derivean::engine::test::volumetricFootprintChecks {

using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] inline bool checkSteepFootprintAndSubmergedSeabed() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto steepPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                          .baseElevationMeters = 120.0,
                                                                          .eastSlopeGradient = 0.55,
                                                                          .coarseSiliciclasticMeters = 240.0f,
                                                                          .fineSiliciclasticMeters = 160.0f,
                                                                          .lithificationFraction = 0.90f,
                                                                      });
    bool allEdgesCovered = true;
    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    for (const std::uint32_t brickEdgeMeters : {4U, 16U, 32U, 256U}) {
        const VolumetricTerrainColumnGrid columnGrid =
            sampleVolumetricTerrainColumnGrid(explorer, *steepPlanet, testEarthRadiusMeters, 0, 0, brickEdgeMeters);
        const VolumetricTerrainElevationRange gridRange = computeActiveVolumetricBrickElevationRange(columnGrid);
        const VolumetricHorizontalFootprintPlan footprintPlan = evaluateVolumetricHorizontalFootprintPlan(
            explorer, *steepPlanet, testEarthRadiusMeters, 0, 0, brickEdgeMeters, hint);
        const auto edgeSigned = static_cast<std::int64_t>(brickEdgeMeters);
        if (!footprintPlan.valid || !gridRange.hasActiveBricks ||
            footprintPlan.minimumSlabIndex * edgeSigned >
                static_cast<std::int64_t>(gridRange.minimumBrickOriginElevationMeters) ||
            footprintPlan.maximumSlabIndex * edgeSigned <
                static_cast<std::int64_t>(gridRange.maximumBrickOriginElevationMeters)) {
            double maxCornerEast = 0.0;
            double maxCornerSouth = 0.0;
            int maxCornerArchetype = -1;
            double maxCornerBed = -1.0e9;
            for (const auto& corner : columnGrid.cornerColumns) {
                if (corner.solidBedElevationMeters > maxCornerBed) {
                    maxCornerBed = corner.solidBedElevationMeters;
                    maxCornerEast = corner.chartPositionMeters.x;
                    maxCornerSouth = corner.chartPositionMeters.y;
                    maxCornerArchetype = static_cast<int>(corner.primaryArchetype);
                }
            }
            const auto probeOrigin = sampleVolumetricTerrainColumn(explorer, *steepPlanet, testEarthRadiusMeters,
                                                                   {256.0, 256.0}, hint, 16.0, 1.0);
            std::fprintf(stderr,
                         "[FAIL] VolumetricFootprint: edge=%u plan=[%lld,%lld] grid=[%d,%d] gridBed=[%.1f,%.1f] "
                         "maxCorner=(%.1f,%.1f arch=%d) probe256=(%.1f arch=%d)\n",
                         brickEdgeMeters, static_cast<long long>(footprintPlan.minimumSlabIndex * edgeSigned),
                         static_cast<long long>(footprintPlan.maximumSlabIndex * edgeSigned),
                         gridRange.minimumBrickOriginElevationMeters, gridRange.maximumBrickOriginElevationMeters,
                         columnGrid.minimumSolidBedElevationMeters, columnGrid.maximumSolidBedElevationMeters,
                         maxCornerEast, maxCornerSouth, maxCornerArchetype, probeOrigin.solidBedElevationMeters,
                         static_cast<int>(probeOrigin.primaryArchetype));
            allEdgesCovered = false;
        }
    }

    const auto shallowOceanPlanet = buildSyntheticVolumetricPlanet(
        explorer, {.baseElevationMeters = -8.0, .surfaceTemperatureKelvin = 286.0f, .soilThicknessMeters = 1.25f});
    shallowOceanPlanet->hydrosphere.cellWaterDepthMeters.assign(shallowOceanPlanet->grid->totalCellCount, 8.0f);
    shallowOceanPlanet->hydrosphere.cellWaterSurfaceElevationMeters.assign(shallowOceanPlanet->grid->totalCellCount,
                                                                           0.0);
    surfaceExplorer::refreshPlanetarySurfaceReliefBounds(*shallowOceanPlanet);

    const auto deepAbyssalPlanet = buildSyntheticVolumetricPlanet(
        explorer, {.baseElevationMeters = -2'353.59, .surfaceTemperatureKelvin = 576.0f});
    deepAbyssalPlanet->hydrosphere.cellWaterDepthMeters.assign(deepAbyssalPlanet->grid->totalCellCount, 2'353.59f);
    deepAbyssalPlanet->hydrosphere.cellWaterSurfaceElevationMeters.assign(deepAbyssalPlanet->grid->totalCellCount, 0.0);
    surfaceExplorer::refreshPlanetarySurfaceReliefBounds(*deepAbyssalPlanet);

    surfaceExplorer::SurfaceChunkStream singleChunkStream{};
    singleChunkStream.chunks.push_back(surfaceExplorer::SurfaceChunk{0, 0, 32, 0U, 0U});
    const bool submergedValid =
        !planVolumetricTerrainBricks(explorer, *shallowOceanPlanet, testEarthRadiusMeters, singleChunkStream,
                                     {0.0, 0.0})
             .empty() &&
        !planVolumetricTerrainBricks(explorer, *deepAbyssalPlanet, testEarthRadiusMeters, singleChunkStream, {0.0, 0.0})
             .empty();
    const bool passed = allEdgesCovered && submergedValid;
    std::printf("[volumetric-terrain] footprint-and-submerged edgesOk=%d submergedOk=%d pass=%d\n",
                allEdgesCovered ? 1 : 0, submergedValid ? 1 : 0, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::engine::test::volumetricFootprintChecks
