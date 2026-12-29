#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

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
        if (masked.surfaceVertexCount != unmasked.surfaceVertexCount) {
            return PerimeterBedResidualSummary{};
        }
        const double cornerOriginEast = static_cast<double>(columnGrid.originEastMeters) -
                                        computeVolumetricHorizontalCornerOriginOffsetMeters(spacingMeters);
        const double cornerOriginSouth = static_cast<double>(columnGrid.originSouthMeters) -
                                         computeVolumetricHorizontalCornerOriginOffsetMeters(spacingMeters);
        const auto sampleCornerGridBedMeters = [&](double positionEast, double positionSouth) noexcept {
            const std::uint32_t cornerCount = columnGrid.cornerCountPerSide;
            const double maximumIndex = static_cast<double>(cornerCount - 1U);
            const double continuousEast =
                std::clamp((positionEast - cornerOriginEast) / spacingMeters, 0.0, maximumIndex);
            const double continuousSouth =
                std::clamp((positionSouth - cornerOriginSouth) / spacingMeters, 0.0, maximumIndex);
            const auto cellEast =
                std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(continuousEast)), cornerCount - 2U);
            const auto cellSouth =
                std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(continuousSouth)), cornerCount - 2U);
            const double fractionEast = continuousEast - static_cast<double>(cellEast);
            const double fractionSouth = continuousSouth - static_cast<double>(cellSouth);
            const std::size_t rowOffset = static_cast<std::size_t>(cellSouth) * cornerCount + cellEast;
            const double northBlend = columnGrid.cornerColumns[rowOffset].solidBedElevationMeters +
                                      fractionEast * (columnGrid.cornerColumns[rowOffset + 1U].solidBedElevationMeters -
                                                      columnGrid.cornerColumns[rowOffset].solidBedElevationMeters);
            const double southBlend =
                columnGrid.cornerColumns[rowOffset + cornerCount].solidBedElevationMeters +
                fractionEast * (columnGrid.cornerColumns[rowOffset + cornerCount + 1U].solidBedElevationMeters -
                                columnGrid.cornerColumns[rowOffset + cornerCount].solidBedElevationMeters);
            return northBlend + fractionSouth * (southBlend - northBlend);
        };
        auto quantizeKey = [](const glm::vec3& position) noexcept {
            constexpr double scale = 10'000.0;
            return std::tuple{static_cast<std::int64_t>(std::llround(static_cast<double>(position.x) * scale)),
                              static_cast<std::int64_t>(std::llround(static_cast<double>(position.y) * scale)),
                              static_cast<std::int64_t>(std::llround(static_cast<double>(position.z) * scale))};
        };
        std::vector<std::uint32_t> weldedIdentifiers(unmasked.surfaceVertexCount, 0U);
        std::map<std::tuple<std::int64_t, std::int64_t, std::int64_t>, std::uint32_t> keyToWelded;
        for (std::size_t vertexIndex = 0U; vertexIndex < unmasked.surfaceVertexCount; ++vertexIndex) {
            const auto key = quantizeKey(unmasked.vertices[vertexIndex].positionChartMeters);
            const auto [iterator, inserted] = keyToWelded.emplace(key, static_cast<std::uint32_t>(keyToWelded.size()));
            weldedIdentifiers[vertexIndex] = iterator->second;
        }
        std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> undirectedEdgeCounts;
        for (std::size_t offset = 0U; offset + 2U < unmasked.surfaceTriangleIndexCount; offset += 3U) {
            const std::array<std::uint32_t, 3U> corners{
                weldedIdentifiers[unmasked.triangleIndices[offset]],
                weldedIdentifiers[unmasked.triangleIndices[offset + 1U]],
                weldedIdentifiers[unmasked.triangleIndices[offset + 2U]],
            };
            for (std::size_t slot = 0U; slot < 3U; ++slot) {
                const std::uint32_t first = corners[slot];
                const std::uint32_t second = corners[(slot + 1U) % 3U];
                if (first != second) {
                    ++undirectedEdgeCounts[{std::min(first, second), std::max(first, second)}];
                }
            }
        }
        std::vector<std::uint8_t> weldedOpen(keyToWelded.size(), 0U);
        for (const auto& [edge, count] : undirectedEdgeCounts) {
            if (count == 1U) {
                weldedOpen[edge.first] = 1U;
                weldedOpen[edge.second] = 1U;
            }
        }
        for (std::size_t vertexIndex = 0U; vertexIndex < unmasked.surfaceVertexCount; ++vertexIndex) {
            if (weldedOpen[weldedIdentifiers[vertexIndex]] == 0U) {
                continue;
            }
            const glm::dvec3 beforePosition(unmasked.vertices[vertexIndex].positionChartMeters);
            const bool onMaskedPerimeter = (maximumEast - beforePosition.x <= 0.52 * spacingMeters) ||
                                           (maximumSouth - beforePosition.z <= 0.52 * spacingMeters);
            if (!onMaskedPerimeter) {
                continue;
            }
            const glm::dvec3 afterPosition(masked.vertices[vertexIndex].positionChartMeters);
            const double beforeBedMeters = sampleCornerGridBedMeters(beforePosition.x, beforePosition.z);
            const double afterBedMeters = sampleCornerGridBedMeters(afterPosition.x, afterPosition.z);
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
    const bool canyonPassed = canyonCliff.perimeterVertexCount > 0U &&
                              canyonCliff.afterMeanErrorMeters <= canyonCliff.beforeMeanErrorMeters + 1.0e-5 &&
                              canyonCliff.afterMaximumErrorMeters < 1.0e-2 && canyonCliff.spikeCount == 0U;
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
