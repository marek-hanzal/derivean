#pragma once

#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricEdgeNormals.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricSignedDistanceFast.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedHoist.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalColumnCache.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

inline constexpr std::size_t volumetricHorizontalCornerTotal =
    static_cast<std::size_t>(volumetricBrickSampledCornersPerSide) *
    static_cast<std::size_t>(volumetricBrickSampledCornersPerSide);
inline constexpr std::size_t volumetricTotalSampledCorners =
    volumetricHorizontalCornerTotal * static_cast<std::size_t>(volumetricBrickSampledCornersPerSide);

// Column-hoisted 18x18x18 Hermite scalar-field sampler populating a reusable scratch HermiteSampledGrid, a 19x19
// prepared column array, and a float AO lookup copy for sub-0.5 ms brick bakes with 0.0 m seam precision.
inline bool sampleVolumetricBrickHermiteGridInto(
    const VolumetricTerrainColumnGrid& columnGrid, const VolumetricTerrainBrickKey& key,
    dualContouring::HermiteSampledGrid& sampledGridInOut,
    std::array<PreparedVolumetricColumn, volumetricHorizontalCornerTotal>& preparedColumnsOut,
    std::array<float, volumetricTotalSampledCorners>& cornerDistancesFloatOut,
    std::array<terrainArchetypes::ArchetypeThreeDimensionalColumnCache, volumetricHorizontalCornerTotal>&
        columnArchetypeCachesOut,
    const terrainArchetypes::PreparedBolideTileCraterList* preparedBolideCraters = nullptr) {
    using namespace dualContouring;

    const double spacingMeters = columnGrid.voxelSpacingMeters;
    const double horizontalOriginOffsetMeters = computeVolumetricHorizontalCornerOriginOffsetMeters(spacingMeters);
    const DualContouringGridSpecification specification{
        .originMeters = glm::dvec3{static_cast<double>(key.originEastMeters) - horizontalOriginOffsetMeters,
                                   static_cast<double>(key.originElevationMeters) -
                                       static_cast<double>(volumetricBrickApronCells) * spacingMeters,
                                   static_cast<double>(key.originSouthMeters) - horizontalOriginOffsetMeters},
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
    thread_local std::array<std::uint8_t, volumetricTotalSampledCorners> cornerSolidMask;
    if (sampledGridInOut.cornerSignedDistancesMeters.size() != volumetricTotalSampledCorners) {
        sampledGridInOut.cornerSignedDistancesMeters.resize(volumetricTotalSampledCorners);
    }

    thread_local std::array<HoistedColumnVerticalProjection, volumetricHorizontalCornerTotal> columnProjections;
    thread_local std::array<HoistedStratifiedColumnBlend, volumetricHorizontalCornerTotal> hoistedStratifiedColumns;
    bool anyColumnNeedsMacroField = false;
    bool anyStratifiedTile = false;
    double minimumBrickSurfaceY = std::numeric_limits<double>::infinity();
    double maximumBrickSurfaceY = -std::numeric_limits<double>::infinity();
    for (std::uint32_t cornerZ = 0U; cornerZ < cornerCount; ++cornerZ) {
        for (std::uint32_t cornerX = 0U; cornerX < cornerCount; ++cornerX) {
            const std::size_t slot = static_cast<std::size_t>(cornerZ) * cornerCount + cornerX;
            const PreparedVolumetricColumn prepared = prepareVolumetricColumn(columnGrid.cornerColumns[slot]);
            preparedColumnsOut[slot] = prepared;
            columnArchetypeCachesOut[slot] = {};
            minimumBrickSurfaceY =
                std::min(minimumBrickSurfaceY, prepared.solidBedElevationMeters - prepared.activeUndercutExtentMeters);
            maximumBrickSurfaceY =
                std::max(maximumBrickSurfaceY, prepared.solidBedElevationMeters + prepared.activeOverhangExtentMeters);
            anyStratifiedTile = anyStratifiedTile || prepared.stratifiedContinuumTileCount > 0U;
            hoistedStratifiedColumns[slot] =
                prepared.stratifiedContinuumTileCount > 0U
                    ? buildHoistedStratifiedColumnBlend(prepared.stratifiedContinuumTiles,
                                                        prepared.stratifiedContinuumTileCount,
                                                        prepared.surfaceDirectionUnit)
                    : HoistedStratifiedColumnBlend{};
            if (!hoistedStratifiedColumns[slot].fullyStratified) {
                anyColumnNeedsMacroField = true;
                columnProjections[slot] = buildHoistedColumnVerticalProjection(prepared);
            }
        }
    }

    const double brickMinimumCornerY = specification.originMeters.y;
    const double brickMaximumCornerY =
        specification.originMeters.y + static_cast<double>(cornerCount - 1U) * spacingMeters;
    if (!anyStratifiedTile && (brickMaximumCornerY < minimumBrickSurfaceY - spacingMeters ||
                               brickMinimumCornerY > maximumBrickSurfaceY + spacingMeters)) {
        return false;
    }

    std::array<HoistedElevationAngleBasis, cornerCount> elevationLevels{};
    for (std::uint32_t cornerY = 0U; cornerY < cornerCount; ++cornerY) {
        const double elevationMeters = specification.originMeters.y + static_cast<double>(cornerY) * spacingMeters;
        elevationLevels[cornerY] = anyColumnNeedsMacroField
                                       ? buildHoistedElevationAngleBasis(elevationMeters)
                                       : HoistedElevationAngleBasis{.elevationMeters = elevationMeters};
    }

    bool hasSolidCorner = false;
    bool hasAirCorner = false;
    const double extraShellPadMeters = 2.4 * spacingMeters;
    constexpr std::size_t strideY = cornerCount;
    constexpr std::size_t strideZ = volumetricHorizontalCornerTotal;
    double* cornerDistanceData = sampledGridInOut.cornerSignedDistancesMeters.data();
    float* cornerDistanceFloatData = cornerDistancesFloatOut.data();
    for (std::uint32_t cornerZ = 0U; cornerZ < cornerCount; ++cornerZ) {
        const std::size_t sliceOffset = static_cast<std::size_t>(cornerZ) * strideZ;
        for (std::uint32_t cornerX = 0U; cornerX < cornerCount; ++cornerX) {
            const std::size_t slot = static_cast<std::size_t>(cornerZ) * cornerCount + cornerX;
            const PreparedVolumetricColumn& prepared = preparedColumnsOut[slot];
            const HoistedColumnVerticalProjection& projection = columnProjections[slot];
            const HoistedStratifiedColumnBlend& hoistedStratified = hoistedStratifiedColumns[slot];
            const bool hasLandThreeDimensionalDetail = prepared.hasThreeDimensionalLandArchetype &&
                                                       prepared.archetypeThreeDimensionalDetailAmplitudeMeters > 1.0e-5;
            const double minimumActiveY =
                prepared.solidBedElevationMeters - prepared.activeUndercutExtentMeters - extraShellPadMeters;
            const double maximumActiveY =
                prepared.solidBedElevationMeters + prepared.activeOverhangExtentMeters + extraShellPadMeters;
            terrainArchetypes::ArchetypeThreeDimensionalColumnCache& archetypeCache = columnArchetypeCachesOut[slot];
            if (hasLandThreeDimensionalDetail && !hoistedStratified.fullyStratified &&
                brickMaximumCornerY >= minimumActiveY && brickMinimumCornerY <= maximumActiveY) {
                archetypeCache = terrainArchetypes::prepareArchetypeThreeDimensionalColumnCache(
                    {prepared.surfaceDirectionUnit.x, prepared.surfaceDirectionUnit.y, prepared.surfaceDirectionUnit.z},
                    prepared.solidBedElevationMeters, prepared.archetypeWorldContext, prepared.archetypeRegionalWeights,
                    prepared.archetypeHorizontalFilterWidthMeters, false, preparedBolideCraters);
            }
            const bool activeLandThreeDimensionalDetail =
                hasLandThreeDimensionalDetail && archetypeCache.hasActiveThreeDimensionalDetail;
            const bool flatBypass = prepared.sculptingWeight <= 1.0e-6 && !activeLandThreeDimensionalDetail &&
                                    prepared.stratifiedContinuumTileCount == 0U;

            const double envelopePaddingMeters = 3.0 * spacingMeters;
            for (std::uint32_t cornerY = 0U; cornerY < cornerCount; ++cornerY) {
                const HoistedElevationAngleBasis& level = elevationLevels[cornerY];
                double signedDistanceMeters = 0.0;
                if (hoistedStratified.fullyStratified) {
                    signedDistanceMeters = hoistedStratified.evaluateBlendedTileDistanceMeters(level.elevationMeters);
                } else {
                    const double macroDistanceMeters = evaluateHoistedVolumetricColumnMacroDistanceFast(
                        prepared, projection, level, archetypeCache, activeLandThreeDimensionalDetail, flatBypass,
                        minimumActiveY, maximumActiveY, envelopePaddingMeters);
                    signedDistanceMeters =
                        hoistedStratified.activeTileCount > 0U
                            ? ((1.0 - hoistedStratified.macroBlend) * macroDistanceMeters +
                               hoistedStratified.macroBlend *
                                   hoistedStratified.evaluateBlendedTileDistanceMeters(level.elevationMeters))
                            : macroDistanceMeters;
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
        glm::dvec3 crossingMeters = startMeters + crossingFraction * (endMeters - startMeters);
        const std::size_t startSlot = static_cast<std::size_t>(startZ) * cornerCount + startX;
        const PreparedVolumetricColumn& startPrepared = preparedColumnsOut[startSlot];
        PreparedVolumetricColumn mixedColumnStorage{};
        const PreparedVolumetricColumn* baseColumnPointer = &startPrepared;
        const HoistedColumnVerticalProjection* precomputedProjection =
            hoistedStratifiedColumns[startSlot].fullyStratified ? nullptr : &columnProjections[startSlot];
        const terrainArchetypes::ArchetypeThreeDimensionalColumnCache* archetypeCachePointer =
            columnArchetypeCachesOut[startSlot].initialized ? &columnArchetypeCachesOut[startSlot] : nullptr;
        if (startX != endX || startZ != endZ) {
            const std::size_t endSlot = static_cast<std::size_t>(endZ) * cornerCount + endX;
            mixedColumnStorage =
                mixPreparedVolumetricColumns(startPrepared, preparedColumnsOut[endSlot], crossingFraction);
            baseColumnPointer = &mixedColumnStorage;
            precomputedProjection = nullptr;
            const std::size_t dominantSlot = crossingFraction < 0.5 ? startSlot : endSlot;
            archetypeCachePointer =
                columnArchetypeCachesOut[dominantSlot].initialized ? &columnArchetypeCachesOut[dominantSlot] : nullptr;
        }
        const glm::dvec3 unitNormal = evaluateVolumetricEdgeCrossingNormal(
            columnGrid, *baseColumnPointer, crossingMeters, startMeters, endMeters, startDistance, normalStepMeters,
            precomputedProjection, archetypeCachePointer);
        return HermiteEdgeCrossing{.positionMeters = crossingMeters, .unitNormal = unitNormal, .valid = true};
    };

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
