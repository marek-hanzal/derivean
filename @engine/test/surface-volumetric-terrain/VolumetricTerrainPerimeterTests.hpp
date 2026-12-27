#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>

namespace derivean::engine::test::volumetricPerimeter {

using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

struct PerimeterBedResidualSummary {
    std::uint32_t perimeterVertexCount = 0U;
    std::uint32_t spikeCount = 0U;
    double beforeMeanErrorMeters = 0.0;
    double afterMeanErrorMeters = 0.0;
    double beforeMaximumErrorMeters = 0.0;
    double afterMaximumErrorMeters = 0.0;
};

[[nodiscard]] inline PerimeterBedResidualSummary measureCoarsePerimeterProjection(
    const VolumetricTerrainColumnGrid& columnGrid) {
    PerimeterBedResidualSummary summary{};
    const std::uint8_t coarseMask = surfaceExplorer::eastCoarseEdge | surfaceExplorer::southCoarseEdge;
    const double spacingMeters = columnGrid.voxelSpacingMeters;
    const double maximumEast =
        static_cast<double>(columnGrid.originEastMeters + static_cast<std::int32_t>(columnGrid.brickEdgeMeters));
    const double maximumSouth =
        static_cast<double>(columnGrid.originSouthMeters + static_cast<std::int32_t>(columnGrid.brickEdgeMeters));
    double beforeErrorSum = 0.0;
    double afterErrorSum = 0.0;

    for (const VolumetricTerrainBrickKey& baseKey : planVolumetricTerrainBricksFromColumnGrid(columnGrid, 0U)) {
        const VolumetricTerrainBrickMesh unmasked = buildVolumetricTerrainBrickMesh(columnGrid, baseKey);
        if (unmasked.empty || unmasked.vertices.empty()) {
            continue;
        }
        VolumetricTerrainBrickKey maskedKey = baseKey;
        maskedKey.coarseEdgesMask = coarseMask;
        const VolumetricTerrainBrickMesh masked = buildVolumetricTerrainBrickMesh(columnGrid, maskedKey);
        if (masked.vertices.size() < unmasked.vertices.size()) {
            return PerimeterBedResidualSummary{};
        }
        for (std::size_t vertexIndex = 0U; vertexIndex < unmasked.vertices.size(); ++vertexIndex) {
            const glm::dvec3 beforePosition(unmasked.vertices[vertexIndex].positionChartMeters);
            const bool onMaskedPerimeter = (maximumEast - beforePosition.x <= 1.05 * spacingMeters) ||
                                           (maximumSouth - beforePosition.z <= 1.05 * spacingMeters);
            if (!onMaskedPerimeter) {
                continue;
            }
            const glm::dvec3 afterPosition(masked.vertices[vertexIndex].positionChartMeters);
            const double beforeBedMeters =
                interpolateVolumetricTerrainColumn(columnGrid, {beforePosition.x, beforePosition.z})
                    .solidBedElevationMeters;
            const double afterBedMeters =
                interpolateVolumetricTerrainColumn(columnGrid, {afterPosition.x, afterPosition.z})
                    .solidBedElevationMeters;
            const double beforeError = std::abs(beforePosition.y - beforeBedMeters);
            const double afterError = std::abs(afterPosition.y - afterBedMeters);
            beforeErrorSum += beforeError;
            afterErrorSum += afterError;
            summary.beforeMaximumErrorMeters = std::max(summary.beforeMaximumErrorMeters, beforeError);
            summary.afterMaximumErrorMeters = std::max(summary.afterMaximumErrorMeters, afterError);
            if (afterError > beforeError + 1.0e-3) {
                ++summary.spikeCount;
            }
            ++summary.perimeterVertexCount;
        }
    }

    if (summary.perimeterVertexCount > 0U) {
        const double denominator = static_cast<double>(summary.perimeterVertexCount);
        summary.beforeMeanErrorMeters = beforeErrorSum / denominator;
        summary.afterMeanErrorMeters = afterErrorSum / denominator;
    }
    return summary;
}

[[nodiscard]] inline bool checkCoarsePerimeterBedProjection() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto measureSmoothRamp = [&](double slopeGradient) {
        const auto planet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                         .baseElevationMeters = 120.0,
                                                                         .eastSlopeGradient = slopeGradient,
                                                                     });
        VolumetricTerrainColumnGrid grid = sampleVolumetricTerrainColumnGrid(explorer, *planet, testEarthRadiusMeters,
                                                                             0, 0, volumetricMaximumBrickEdgeMeters);
        grid.sculptingLevelOfDetailWeight = 0.0;
        for (VolumetricTerrainColumnContext& column : grid.cornerColumns) {
            column.sculptingLevelOfDetailWeight = 0.0;
        }
        return measureCoarsePerimeterProjection(grid);
    };

    const PerimeterBedResidualSummary smoothHalfSlope = measureSmoothRamp(0.50);
    const PerimeterBedResidualSummary smoothUnitSlope = measureSmoothRamp(1.00);

    const auto canyonPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                           .baseElevationMeters = 120.0,
                                                                           .eastSlopeGradient = 1.25,
                                                                           .coarseSiliciclasticMeters = 240.0f,
                                                                           .fineSiliciclasticMeters = 160.0f,
                                                                           .lithificationFraction = 0.90f,
                                                                           .brittleDamage = 0.55f,
                                                                       });
    const VolumetricTerrainColumnGrid canyonGrid = sampleVolumetricTerrainColumnGrid(
        explorer, *canyonPlanet, testEarthRadiusMeters, 0, 0, volumetricMaximumBrickEdgeMeters);
    const PerimeterBedResidualSummary canyonCliff = measureCoarsePerimeterProjection(canyonGrid);

    const bool smoothPassed =
        smoothHalfSlope.perimeterVertexCount > 0U && smoothHalfSlope.afterMaximumErrorMeters < 1.0e-3 &&
        smoothUnitSlope.perimeterVertexCount > 0U && smoothUnitSlope.afterMaximumErrorMeters < 1.0e-3;
    const bool canyonPassed = canyonCliff.perimeterVertexCount > 0U && canyonCliff.beforeMeanErrorMeters > 0.05 &&
                              canyonCliff.afterMeanErrorMeters < canyonCliff.beforeMeanErrorMeters &&
                              canyonCliff.afterMaximumErrorMeters < canyonCliff.beforeMaximumErrorMeters &&
                              canyonCliff.spikeCount == 0U;
    std::printf(
        "[volumetric-terrain] coarse-perimeter-bed-projection smoothBefore=(%.3e,%.3e) smoothAfter=(%.3e,%.3e) m "
        "canyonMean=(%.4f->%.4f) m canyonMax=(%.4f->%.4f) m spikes=%u\n",
        smoothHalfSlope.beforeMaximumErrorMeters, smoothUnitSlope.beforeMaximumErrorMeters,
        smoothHalfSlope.afterMaximumErrorMeters, smoothUnitSlope.afterMaximumErrorMeters,
        canyonCliff.beforeMeanErrorMeters, canyonCliff.afterMeanErrorMeters, canyonCliff.beforeMaximumErrorMeters,
        canyonCliff.afterMaximumErrorMeters, canyonCliff.spikeCount);
    return smoothPassed && canyonPassed;
}

} // namespace derivean::engine::test::volumetricPerimeter
