#pragma once

#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricEdgeNormals.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricSignedDistanceFast.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedHoist.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Column-hoisted 18x18x18 Hermite scalar-field sampler populating a reusable scratch HermiteSampledGrid, a 19x19
// prepared column array, a float AO lookup copy, and a global 0.125 m 1D stratigraphic table for sub-0.5 ms brick
// bakes with 0.0 m horizontal and vertical seam precision.
inline bool sampleVolumetricBrickHermiteGridInto(
    const VolumetricTerrainColumnGrid& columnGrid, const VolumetricTerrainBrickKey& key,
    dualContouring::HermiteSampledGrid& sampledGridInOut,
    std::array<PreparedVolumetricColumn, static_cast<std::size_t>(volumetricBrickSampledCornersPerSide) *
                                             static_cast<std::size_t>(volumetricBrickSampledCornersPerSide)>&
        preparedColumnsOut,
    std::array<float, static_cast<std::size_t>(volumetricBrickSampledCornersPerSide) *
                          static_cast<std::size_t>(volumetricBrickSampledCornersPerSide) *
                          static_cast<std::size_t>(volumetricBrickSampledCornersPerSide)>& cornerDistancesFloatOut,
    StratigraphicWaveTable& strataTableOut) {
    using namespace dualContouring;

    const double spacingMeters = columnGrid.voxelSpacingMeters;
    const double apronOffsetMeters = static_cast<double>(volumetricBrickApronCells) * spacingMeters;
    const DualContouringGridSpecification specification{
        .originMeters = glm::dvec3{static_cast<double>(key.originEastMeters) - apronOffsetMeters,
                                   static_cast<double>(key.originElevationMeters) - apronOffsetMeters,
                                   static_cast<double>(key.originSouthMeters) - apronOffsetMeters},
        .cellSpacingMeters = spacingMeters,
        .cellCountX = volumetricBrickSampledCellsPerSide,
        .cellCountY = volumetricBrickSampledCellsPerSide,
        .cellCountZ = volumetricBrickSampledCellsPerSide,
        .horizontalInteriorCellMargin = volumetricBrickApronCells,
        .verticalInteriorCellMargin = volumetricBrickApronCells,
        .relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold,
        .creaseSplitAngleDegrees = volumetricCreaseSplitAngleDegrees,
        .clampVerticesToCells = true,
    };

    sampledGridInOut.specification = specification;
    constexpr std::uint32_t cornerCount = volumetricBrickSampledCornersPerSide;
    constexpr std::size_t horizontalCornerTotal =
        static_cast<std::size_t>(cornerCount) * static_cast<std::size_t>(cornerCount);
    constexpr std::size_t totalCorners = horizontalCornerTotal * static_cast<std::size_t>(cornerCount);
    thread_local std::array<std::uint8_t, totalCorners> cornerSolidMask;
    if (sampledGridInOut.cornerSignedDistancesMeters.size() != totalCorners) {
        sampledGridInOut.cornerSignedDistancesMeters.resize(totalCorners);
    }
    double minimumStratigraphicCoordinate = std::numeric_limits<double>::infinity();
    double maximumStratigraphicCoordinate = -std::numeric_limits<double>::infinity();
    const double minimumBrickY = specification.originMeters.y;
    const double maximumBrickY =
        specification.originMeters.y + static_cast<double>(specification.cellCountY) * spacingMeters;
    std::uint64_t commonSeed = volumetricDefaultPlanetSeed;
    thread_local std::array<HoistedColumnVerticalProjection, horizontalCornerTotal> columnProjections;
    thread_local std::array<double, horizontalCornerTotal> cornerStratigraphicOffsets;
    thread_local std::array<HoistedStratifiedColumnBlend, horizontalCornerTotal> hoistedStratifiedColumns;
    bool anyColumnNeedsMacroField = false;
    for (std::uint32_t cornerZ = 0U; cornerZ < cornerCount; ++cornerZ) {
        for (std::uint32_t cornerX = 0U; cornerX < cornerCount; ++cornerX) {
            const std::size_t slot = static_cast<std::size_t>(cornerZ) * cornerCount + cornerX;
            const PreparedVolumetricColumn prepared = prepareVolumetricColumn(columnGrid.cornerColumns[slot]);
            preparedColumnsOut[slot] = prepared;
            commonSeed = prepared.planetSeed;
            hoistedStratifiedColumns[slot] =
                prepared.stratifiedContinuumTileCount > 0U
                    ? buildHoistedStratifiedColumnBlend(prepared.stratifiedContinuumTiles,
                                                        prepared.stratifiedContinuumTileCount,
                                                        prepared.surfaceDirectionUnit)
                    : HoistedStratifiedColumnBlend{};
            if (!hoistedStratifiedColumns[slot].fullyStratified) {
                anyColumnNeedsMacroField = true;
                const HoistedColumnVerticalProjection projection = buildHoistedColumnVerticalProjection(prepared);
                columnProjections[slot] = projection;
                cornerStratigraphicOffsets[slot] = projection.columnStratigraphicOffsetMeters;
                minimumStratigraphicCoordinate = std::min(
                    minimumStratigraphicCoordinate, minimumBrickY + projection.columnStratigraphicOffsetMeters - 0.5);
                maximumStratigraphicCoordinate = std::max(
                    maximumStratigraphicCoordinate, maximumBrickY + projection.columnStratigraphicOffsetMeters + 0.5);
            } else {
                cornerStratigraphicOffsets[slot] = 0.0;
            }
        }
    }
    std::array<HoistedElevationAngleBasis, cornerCount> elevationLevels{};
    for (std::uint32_t cornerY = 0U; cornerY < cornerCount; ++cornerY) {
        const double elevationMeters = specification.originMeters.y + static_cast<double>(cornerY) * spacingMeters;
        elevationLevels[cornerY] = anyColumnNeedsMacroField
                                       ? buildHoistedElevationAngleBasis(elevationMeters)
                                       : HoistedElevationAngleBasis{.elevationMeters = elevationMeters};
    }
    strataTableOut.valid = false;
    if (anyColumnNeedsMacroField) {
        const double minimumTableStepMeters =
            key.brickEdgeMeters >= 128U ? 0.5 : (key.brickEdgeMeters >= 32U ? 0.25 : volumetricStrataTableStepMeters);
        strataTableOut.build(minimumStratigraphicCoordinate, maximumStratigraphicCoordinate, commonSeed,
                             minimumTableStepMeters);
    }
    const StratigraphicWaveTable* tablePointer = strataTableOut.valid ? &strataTableOut : nullptr;
    bool hasSolidCorner = false;
    bool hasAirCorner = false;
    const double extraShellPadMeters = 2.4 * spacingMeters;
    constexpr std::size_t strideY = cornerCount;
    constexpr std::size_t strideZ = horizontalCornerTotal;
    double* cornerDistanceData = sampledGridInOut.cornerSignedDistancesMeters.data();
    float* cornerDistanceFloatData = cornerDistancesFloatOut.data();
    for (std::uint32_t cornerZ = 0U; cornerZ < cornerCount; ++cornerZ) {
        const std::size_t sliceOffset = static_cast<std::size_t>(cornerZ) * strideZ;
        for (std::uint32_t cornerX = 0U; cornerX < cornerCount; ++cornerX) {
            const std::size_t slot = static_cast<std::size_t>(cornerZ) * cornerCount + cornerX;
            const PreparedVolumetricColumn& prepared = preparedColumnsOut[slot];
            const HoistedColumnVerticalProjection& projection = columnProjections[slot];
            const HoistedStratifiedColumnBlend& hoistedStratified = hoistedStratifiedColumns[slot];
            const bool flatBypass = prepared.sculptingWeight <= 1.0e-6 && prepared.stratifiedContinuumTileCount == 0U;
            const double minimumActiveY =
                prepared.solidBedElevationMeters - prepared.activeUndercutExtentMeters - extraShellPadMeters;
            const double maximumActiveY =
                prepared.solidBedElevationMeters + prepared.activeOverhangExtentMeters + extraShellPadMeters;

            for (std::uint32_t cornerY = 0U; cornerY < cornerCount; ++cornerY) {
                const HoistedElevationAngleBasis& level = elevationLevels[cornerY];
                const double elevationMeters = level.elevationMeters;
                double signedDistanceMeters = 0.0;
                if (hoistedStratified.fullyStratified) {
                    signedDistanceMeters = hoistedStratified.evaluateBlendedTileDistanceMeters(elevationMeters);
                } else if (flatBypass) {
                    signedDistanceMeters = elevationMeters - prepared.solidBedElevationMeters;
                } else if (prepared.stratifiedContinuumTileCount == 0U &&
                           (elevationMeters < minimumActiveY || elevationMeters > maximumActiveY)) {
                    signedDistanceMeters = (elevationMeters - prepared.solidBedElevationMeters) * prepared.cosineSlope;
                } else {
                    signedDistanceMeters =
                        evaluatePreparedVolumetricSignedDistanceFast(prepared, projection, level, tablePointer);
                }
                const std::size_t linearIndex = sliceOffset + static_cast<std::size_t>(cornerY) * strideY + cornerX;
                cornerDistanceData[linearIndex] = signedDistanceMeters;
                cornerDistanceFloatData[linearIndex] = static_cast<float>(signedDistanceMeters);
                const bool isSolid = isSignedDistanceSolid(signedDistanceMeters);
                cornerSolidMask[linearIndex] = isSolid ? 1U : 0U;
                hasSolidCorner = hasSolidCorner || isSolid;
                hasAirCorner = hasAirCorner || !isSolid;
            }
        }
    }

    if (!hasSolidCorner || !hasAirCorner) {
        return false;
    }
    sampledGridInOut.edgeCrossingsAlongX.resize(computeEdgeAlongXCount(specification));
    sampledGridInOut.edgeCrossingsAlongY.resize(computeEdgeAlongYCount(specification));
    sampledGridInOut.edgeCrossingsAlongZ.resize(computeEdgeAlongZCount(specification));
    const double inverseSpacing = 1.0 / spacingMeters;
    const double normalStepMeters =
        std::clamp(spacingMeters * volumetricNormalFiniteDifferenceFraction,
                   volumetricMinimumNormalFiniteDifferenceMeters, volumetricMaximumNormalFiniteDifferenceMeters);

    const auto sampleSignChangingEdge = [&](std::uint32_t startX, std::uint32_t startY, std::uint32_t startZ,
                                            std::uint32_t endX, std::uint32_t endY, std::uint32_t endZ,
                                            double startDistance, double endDistance) noexcept -> HermiteEdgeCrossing {
        const glm::dvec3 startMeters = computeCornerPositionMeters(specification, startX, startY, startZ);
        const glm::dvec3 endMeters = computeCornerPositionMeters(specification, endX, endY, endZ);
        const double denominator = startDistance - endDistance;
        const double crossingFraction = (std::isfinite(denominator) && std::abs(denominator) > 1.0e-15)
                                            ? std::clamp(startDistance / denominator, 0.0, 1.0)
                                            : 0.5;
        const glm::dvec3 crossingMeters = startMeters + crossingFraction * (endMeters - startMeters);
        const std::size_t startSlot = static_cast<std::size_t>(startZ) * cornerCount + startX;
        const PreparedVolumetricColumn& startPrepared = preparedColumnsOut[startSlot];
        PreparedVolumetricColumn mixedColumnStorage{};
        const PreparedVolumetricColumn* baseColumnPointer = &startPrepared;
        const HoistedColumnVerticalProjection* precomputedProjection = &columnProjections[startSlot];
        if (startX != endX || startZ != endZ) {
            mixedColumnStorage = mixPreparedVolumetricColumns(
                startPrepared, preparedColumnsOut[static_cast<std::size_t>(endZ) * cornerCount + endX],
                crossingFraction);
            baseColumnPointer = &mixedColumnStorage;
            precomputedProjection = nullptr;
        }
        const PreparedVolumetricColumn& baseColumn = *baseColumnPointer;
        const glm::dvec2 stratigraphicOffsetGradient =
            (baseColumn.sculptingWeight > 1.0e-6 && baseColumn.strataStrength > 1.0e-5)
                ? computeEdgeStratigraphicOffsetHorizontalGradient(cornerStratigraphicOffsets.data(), cornerCount,
                                                                   startX, startZ, endX, endZ, crossingFraction,
                                                                   inverseSpacing)
                : glm::dvec2{0.0, 0.0};
        const glm::dvec3 unitNormal = evaluateVolumetricEdgeCrossingNormal(
            columnGrid, baseColumn, crossingMeters, startMeters, endMeters, startDistance, normalStepMeters,
            tablePointer, stratigraphicOffsetGradient, precomputedProjection);
        return HermiteEdgeCrossing{.positionMeters = crossingMeters, .unitNormal = unitNormal, .valid = true};
    };

    // Only cells [0, cellCount - apron)^3 participate in Dual Contouring with a 1-cell 3D ghost apron; skipping the
    // outer dead layer at index 17/18 avoids ~16% unused Hermite crossing evaluations with bit-identical mesh output.
    const std::uint32_t activeCellLimit = specification.cellCountX - volumetricBrickApronCells;
    for (std::uint32_t cornerZ = 0U; cornerZ <= activeCellLimit; ++cornerZ) {
        const std::size_t sliceOffset = static_cast<std::size_t>(cornerZ) * strideZ;
        for (std::uint32_t cornerY = 0U; cornerY <= activeCellLimit; ++cornerY) {
            const std::size_t rowOffset = sliceOffset + static_cast<std::size_t>(cornerY) * strideY;
            for (std::uint32_t cornerX = 0U; cornerX <= activeCellLimit; ++cornerX) {
                const std::size_t baseIndex = rowOffset + cornerX;
                const std::uint8_t baseSolid = cornerSolidMask[baseIndex];
                if (cornerX < activeCellLimit && baseSolid != cornerSolidMask[baseIndex + 1U]) {
                    sampledGridInOut
                        .edgeCrossingsAlongX[computeEdgeAlongXLinearIndex(specification, cornerX, cornerY, cornerZ)] =
                        sampleSignChangingEdge(cornerX, cornerY, cornerZ, cornerX + 1U, cornerY, cornerZ,
                                               cornerDistanceData[baseIndex], cornerDistanceData[baseIndex + 1U]);
                }
                if (cornerY < activeCellLimit && baseSolid != cornerSolidMask[baseIndex + strideY]) {
                    sampledGridInOut
                        .edgeCrossingsAlongY[computeEdgeAlongYLinearIndex(specification, cornerX, cornerY, cornerZ)] =
                        sampleSignChangingEdge(cornerX, cornerY, cornerZ, cornerX, cornerY + 1U, cornerZ,
                                               cornerDistanceData[baseIndex], cornerDistanceData[baseIndex + strideY]);
                }
                if (cornerZ < activeCellLimit && baseSolid != cornerSolidMask[baseIndex + strideZ]) {
                    sampledGridInOut
                        .edgeCrossingsAlongZ[computeEdgeAlongZLinearIndex(specification, cornerX, cornerY, cornerZ)] =
                        sampleSignChangingEdge(cornerX, cornerY, cornerZ, cornerX, cornerY, cornerZ + 1U,
                                               cornerDistanceData[baseIndex], cornerDistanceData[baseIndex + strideZ]);
                }
            }
        }
    }
    return true;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
