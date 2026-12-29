#pragma once

#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <cstdint>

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
    return allEdgesCovered && submergedValid;
}

} // namespace derivean::engine::test::volumetricFootprintChecks
