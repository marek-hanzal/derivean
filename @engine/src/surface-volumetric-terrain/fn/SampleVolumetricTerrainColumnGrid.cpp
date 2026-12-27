#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceVolumetricTerrain {
namespace {

[[nodiscard]] double computeColumnUndercutExtentMeters(const VolumetricTerrainColumnContext& column) noexcept {
    const double activeWeight =
        std::clamp(column.sculptingLevelOfDetailWeight * column.moltenSuppressionWeight, 0.0, 1.0);
    if (activeWeight <= 1.0e-5) {
        return 0.35;
    }
    const double cliffWeight = simulation::math::evaluateSmoothStep(
        volumetricBedrockOverhangLowerSlope, volumetricBedrockOverhangUpperSlope, column.macroSlopeMagnitude);
    const double crackDepth = std::min(column.soilThicknessMeters * 1.15, 1.60);
    const double bedrockRecess =
        cliffWeight * (volumetricMaximumShaleRecessionMeters + volumetricMaximumFractureCarveDepthMeters);
    return std::min(volumetricMaximumUndercutMarginMeters, 0.50 + activeWeight * std::max(bedrockRecess, crackDepth));
}

[[nodiscard]] double computeColumnOverhangAndCryosphereExtentMeters(
    const VolumetricTerrainColumnContext& column) noexcept {
    const double activeWeight =
        std::clamp(column.sculptingLevelOfDetailWeight * column.moltenSuppressionWeight, 0.0, 1.0);
    if (activeWeight <= 1.0e-5) {
        return 0.35;
    }
    const double cliffWeight = simulation::math::evaluateSmoothStep(
        volumetricBedrockOverhangLowerSlope, volumetricBedrockOverhangUpperSlope, column.macroSlopeMagnitude);
    const double overhangReach = cliffWeight * volumetricMaximumCaprockProtrusionMeters;
    const double cryosphereReach = column.snowBlanketThicknessMeters + column.glacialBlueIceThicknessMeters;
    return std::min(volumetricMaximumOverhangAndSnowMarginMeters,
                    0.50 + activeWeight * (overhangReach + cryosphereReach + volumetricMaximumTalusReliefMeters));
}

} // namespace

VolumetricTerrainColumnGrid sampleVolumetricTerrainColumnGrid(const surfaceExplorer::SurfaceExplorer& explorer,
                                                              const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                              double radiusMeters, std::int32_t originEastMeters,
                                                              std::int32_t originSouthMeters,
                                                              std::uint32_t brickEdgeMeters) {
    VolumetricTerrainColumnGrid columnGrid{};
    if (!planetary.grid || !(radiusMeters > 0.0) || brickEdgeMeters == 0U) {
        return columnGrid;
    }

    const double sculptingLevelOfDetailWeight = computeVolumetricLevelOfDetailSculptingWeight(brickEdgeMeters);
    columnGrid.originEastMeters = originEastMeters;
    columnGrid.originSouthMeters = originSouthMeters;
    columnGrid.brickEdgeMeters = brickEdgeMeters;
    columnGrid.voxelSpacingMeters =
        static_cast<double>(brickEdgeMeters) / static_cast<double>(volumetricBrickCellsPerSide);
    columnGrid.anchorSpacingMeters =
        columnGrid.voxelSpacingMeters * static_cast<double>(volumetricColumnAnchorStrideVoxels);
    columnGrid.anchorCountPerSide = volumetricColumnAnchorCountPerSide;
    columnGrid.cornerCountPerSide = volumetricBrickSampledCornersPerSide;
    columnGrid.sculptingLevelOfDetailWeight = sculptingLevelOfDetailWeight;
    columnGrid.chartEastUnit = explorer.east;
    columnGrid.chartSouthUnit = explorer.south;

    const double borderExtentMeters =
        static_cast<double>(volumetricColumnAnchorBorderRings) * columnGrid.anchorSpacingMeters;
    columnGrid.anchorOriginChartMeters = glm::dvec2{static_cast<double>(originEastMeters) - borderExtentMeters,
                                                    static_cast<double>(originSouthMeters) - borderExtentMeters};
    const glm::dvec2 maximumAnchorChartMeters =
        columnGrid.anchorOriginChartMeters +
        glm::dvec2{static_cast<double>(columnGrid.anchorCountPerSide - 1U) * columnGrid.anchorSpacingMeters};

    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    simulation::crustalImpacts::RegionalImpactCraterSet regionalCraters{};
    surfaceExplorer::SingleDelaunayTriangleRegion singleTriangle{};
    surfaceExplorer::prepareChartRegionImpactCraters(planetary, explorer, radiusMeters,
                                                     columnGrid.anchorOriginChartMeters, maximumAnchorChartMeters,
                                                     regionalCraters, &triangleHint, &singleTriangle);
    const auto* singleTrianglePointer = singleTriangle.valid ? &singleTriangle : nullptr;
    const auto* regionalCratersPointer = regionalCraters.valid ? &regionalCraters : nullptr;

    const std::size_t anchorTotal = static_cast<std::size_t>(columnGrid.anchorCountPerSide) *
                                    static_cast<std::size_t>(columnGrid.anchorCountPerSide);
    columnGrid.anchorColumns.resize(anchorTotal);
    for (std::uint32_t anchorZ = 0U; anchorZ < columnGrid.anchorCountPerSide; ++anchorZ) {
        const double chartSouthMeters =
            columnGrid.anchorOriginChartMeters.y + static_cast<double>(anchorZ) * columnGrid.anchorSpacingMeters;
        for (std::uint32_t anchorX = 0U; anchorX < columnGrid.anchorCountPerSide; ++anchorX) {
            const double chartEastMeters =
                columnGrid.anchorOriginChartMeters.x + static_cast<double>(anchorX) * columnGrid.anchorSpacingMeters;
            const std::size_t slot = static_cast<std::size_t>(anchorZ) * columnGrid.anchorCountPerSide + anchorX;
            columnGrid.anchorColumns[slot] =
                sampleVolumetricTerrainColumn(explorer, planetary, radiusMeters, {chartEastMeters, chartSouthMeters},
                                              triangleHint, columnGrid.voxelSpacingMeters, sculptingLevelOfDetailWeight,
                                              singleTrianglePointer, regionalCratersPointer);
        }
    }

    const std::size_t cornerTotal = static_cast<std::size_t>(columnGrid.cornerCountPerSide) *
                                    static_cast<std::size_t>(columnGrid.cornerCountPerSide);
    columnGrid.cornerColumns.resize(cornerTotal);
    columnGrid.valid = true;

    const double apronOffsetMeters = static_cast<double>(volumetricBrickApronCells) * columnGrid.voxelSpacingMeters;
    for (std::uint32_t cornerZ = 0U; cornerZ < columnGrid.cornerCountPerSide; ++cornerZ) {
        const double chartSouthMeters = static_cast<double>(originSouthMeters) - apronOffsetMeters +
                                        static_cast<double>(cornerZ) * columnGrid.voxelSpacingMeters;
        for (std::uint32_t cornerX = 0U; cornerX < columnGrid.cornerCountPerSide; ++cornerX) {
            const double chartEastMeters = static_cast<double>(originEastMeters) - apronOffsetMeters +
                                           static_cast<double>(cornerX) * columnGrid.voxelSpacingMeters;
            const std::size_t slot = static_cast<std::size_t>(cornerZ) * columnGrid.cornerCountPerSide + cornerX;
            VolumetricTerrainColumnContext interpolated =
                interpolateVolumetricTerrainColumn(columnGrid, {chartEastMeters, chartSouthMeters});
            columnGrid.cornerColumns[slot] = interpolated;
            columnGrid.minimumSolidBedElevationMeters =
                std::min(columnGrid.minimumSolidBedElevationMeters, interpolated.solidBedElevationMeters);
            columnGrid.maximumSolidBedElevationMeters =
                std::max(columnGrid.maximumSolidBedElevationMeters, interpolated.solidBedElevationMeters);
            columnGrid.minimumEnvelopeElevationMeters =
                std::min(columnGrid.minimumEnvelopeElevationMeters,
                         interpolated.solidBedElevationMeters - computeColumnUndercutExtentMeters(interpolated));
            columnGrid.maximumEnvelopeElevationMeters = std::max(
                columnGrid.maximumEnvelopeElevationMeters,
                interpolated.solidBedElevationMeters + computeColumnOverhangAndCryosphereExtentMeters(interpolated));
        }
    }
    return columnGrid;
}

VolumetricTerrainElevationRange computeActiveVolumetricBrickElevationRange(
    const VolumetricTerrainColumnGrid& columnGrid) noexcept {
    VolumetricTerrainElevationRange range{};
    if (!columnGrid.valid || columnGrid.brickEdgeMeters == 0U ||
        !std::isfinite(columnGrid.minimumEnvelopeElevationMeters) ||
        !std::isfinite(columnGrid.maximumEnvelopeElevationMeters)) {
        return range;
    }
    const auto edgeSigned = static_cast<std::int64_t>(columnGrid.brickEdgeMeters);
    const double edgeDouble = static_cast<double>(columnGrid.brickEdgeMeters);
    const auto minimumSlab =
        static_cast<std::int64_t>(std::floor(columnGrid.minimumEnvelopeElevationMeters / edgeDouble));
    const auto maximumSlab =
        static_cast<std::int64_t>(std::floor(columnGrid.maximumEnvelopeElevationMeters / edgeDouble));
    range.minimumBrickOriginElevationMeters = static_cast<std::int32_t>(minimumSlab * edgeSigned);
    range.maximumBrickOriginElevationMeters = static_cast<std::int32_t>(maximumSlab * edgeSigned);
    range.minimumEnvelopeElevationMeters = columnGrid.minimumEnvelopeElevationMeters;
    range.maximumEnvelopeElevationMeters = columnGrid.maximumEnvelopeElevationMeters;
    range.activeBrickCount = static_cast<std::uint32_t>(std::max<std::int64_t>(0, maximumSlab - minimumSlab + 1));
    range.hasActiveBricks = range.activeBrickCount > 0U;
    return range;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
