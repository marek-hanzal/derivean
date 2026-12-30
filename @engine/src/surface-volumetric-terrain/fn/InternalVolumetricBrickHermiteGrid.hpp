// Cohesive owner (297 lines): 19^3 brick Hermite grid sampling, stride-2 active-shell refinement, and edge crossing
// generation.
#pragma once

#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricBrickColumnHoist.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricBrickGridHelpers.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricEdgeNormals.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStack.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricSignedDistanceFast.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedHoist.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalColumnCache.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Column-hoisted 18x18x18 Hermite scalar-field sampler with phase-locked stride-2 active-shell refinement on pure
// VolumeStack bricks, smooth-interior central-difference edge normals, brick-wide recipe + 3D lattice caches, and
// O(activeEdges) defensive validity clearing on reused thread-local scratch grids.
inline bool sampleVolumetricBrickHermiteGridInto(
    const VolumetricTerrainColumnGrid& columnGrid, const VolumetricTerrainBrickKey& key,
    dualContouring::HermiteSampledGrid& sampledGridInOut,
    std::array<PreparedVolumetricColumn, volumetricHorizontalCornerTotal>& preparedColumnsOut,
    std::array<float, volumetricTotalSampledCorners>& cornerDistancesFloatOut,
    std::array<terrainArchetypes::ArchetypeThreeDimensionalColumnCache, volumetricHorizontalCornerTotal>&
        columnArchetypeCachesOut,
    const terrainArchetypes::PreparedBolideTileCraterList* preparedBolideCraters = nullptr,
    bool geometryOnlyForCollision = false, VolumetricBrickGeologicalStackCache* brickStackCacheOut = nullptr) {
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
    thread_local std::array<terrainArchetypes::OwnedGeologicalColumnStack, volumetricHorizontalCornerTotal>
        fallbackGeologicalStacks;
    const VolumetricBrickHoistedSummary hoistedSummary =
        prepareVolumetricBrickHoistedColumns(columnGrid, preparedColumnsOut, columnArchetypeCachesOut,
                                             columnProjections, hoistedStratifiedColumns, fallbackGeologicalStacks);

    const double brickMinimumCornerY = specification.originMeters.y;
    const double brickMaximumCornerY =
        specification.originMeters.y + static_cast<double>(cornerCount - 1U) * spacingMeters;
    if (!hoistedSummary.anyStratifiedTile &&
        (brickMaximumCornerY < hoistedSummary.minimumBrickSurfaceY - spacingMeters ||
         brickMinimumCornerY > hoistedSummary.maximumBrickSurfaceY + spacingMeters)) {
        return false;
    }

    std::array<HoistedElevationAngleBasis, cornerCount> elevationLevels{};
    for (std::uint32_t cornerY = 0U; cornerY < cornerCount; ++cornerY) {
        const double elevationMeters = specification.originMeters.y + static_cast<double>(cornerY) * spacingMeters;
        elevationLevels[cornerY] = hoistedSummary.anyColumnNeedsMacroField
                                       ? buildHoistedElevationAngleBasis(elevationMeters)
                                       : HoistedElevationAngleBasis{.elevationMeters = elevationMeters};
    }

    bool hasSolidCorner = false;
    bool hasAirCorner = false;
    const double extraShellPadMeters = 2.4 * spacingMeters;
    const double envelopePaddingMeters = 3.0 * spacingMeters;
    constexpr std::size_t strideY = cornerCount;
    constexpr std::size_t strideZ = volumetricHorizontalCornerTotal;
    double* cornerDistanceData = sampledGridInOut.cornerSignedDistancesMeters.data();
    float* cornerDistanceFloatData = cornerDistancesFloatOut.data();

    VolumetricBrickGeologicalStackCache localStackCache{};
    VolumetricBrickGeologicalStackCache& activeStackCache =
        brickStackCacheOut != nullptr ? *brickStackCacheOut : localStackCache;
    activeStackCache.resetForBrick();

    thread_local VolumetricBrickCornerMetadata cornerMetadata{};
    prepareVolumetricBrickCornerMetadata(preparedColumnsOut, hoistedStratifiedColumns, columnArchetypeCachesOut,
                                         preparedBolideCraters, geometryOnlyForCollision, brickMinimumCornerY,
                                         brickMaximumCornerY, extraShellPadMeters, activeStackCache, cornerMetadata);

    const auto evaluateCornerExact = [&](std::uint32_t cornerX, std::uint32_t cornerY,
                                         std::uint32_t cornerZ) noexcept -> double {
        const std::size_t slot = static_cast<std::size_t>(cornerZ) * cornerCount + cornerX;
        const std::uint8_t flags = cornerMetadata.columnFlags[slot];
        const PreparedVolumetricColumn& prepared = preparedColumnsOut[slot];
        const HoistedElevationAngleBasis& level = elevationLevels[cornerY];
        if ((flags & 1U) != 0U || (geometryOnlyForCollision && cornerY == cornerCount - 1U)) {
            return (level.elevationMeters - prepared.solidBedElevationMeters) * prepared.cosineSlope;
        }
        const HoistedStratifiedColumnBlend& hoistedStratified = hoistedStratifiedColumns[slot];
        if (hoistedStratified.fullyStratified) {
            return hoistedStratified.evaluateBlendedTileDistanceMeters(level.elevationMeters);
        }
        const auto* recipeEntry = activeStackCache.findColumnRecipeEntry(slot);
        const terrainArchetypes::detail::PreparedColumnVolumeStackInvariants* invariantsPointer =
            activeStackCache.columnInvariantsValid[slot] != 0U ? &activeStackCache.columnInvariants[slot] : nullptr;
        const double macroDistanceMeters = evaluateHoistedVolumetricColumnMacroDistanceFast(
            prepared, columnProjections[slot], level, columnArchetypeCachesOut[slot], (flags & 4U) != 0U,
            (flags & 8U) != 0U, cornerMetadata.columnMinimumActiveY[slot], cornerMetadata.columnMaximumActiveY[slot],
            envelopePaddingMeters, recipeEntry != nullptr ? &recipeEntry->constants : nullptr,
            recipeEntry != nullptr ? &recipeEntry->lodContext : nullptr,
            recipeEntry != nullptr ? &activeStackCache.latticeCache : nullptr, invariantsPointer,
            cornerMetadata.columnBaseRadials[slot],
            recipeEntry != nullptr ? &cornerMetadata.columnSpheres[slot] : nullptr);
        return hoistedStratified.activeTileCount > 0U
                   ? ((1.0 - hoistedStratified.macroBlend) * macroDistanceMeters +
                      hoistedStratified.macroBlend *
                          hoistedStratified.evaluateBlendedTileDistanceMeters(level.elevationMeters))
                   : macroDistanceMeters;
    };

    const auto recordCorner = [&](std::size_t linearIndex, double signedDistanceMeters) noexcept {
        cornerDistanceData[linearIndex] = signedDistanceMeters;
        cornerDistanceFloatData[linearIndex] = static_cast<float>(signedDistanceMeters);
        const bool isSolid = isSignedDistanceSolid(signedDistanceMeters);
        cornerSolidMask[linearIndex] = isSolid ? 1U : 0U;
        hasSolidCorner = hasSolidCorner || isSolid;
        hasAirCorner = hasAirCorner || !isSolid;
    };

    // Phase-locked stride-2 active-shell evaluation on pure VolumeStack bricks: evaluate 10^3 even corners first,
    // then refine only odd corners whose minimal bounding even corners straddle or lie near the zero isosurface.
    const bool useStrideTwoActiveShell = columnGrid.hasActiveGeologicalVolumeStack && !hoistedSummary.anyStratifiedTile;
    if (useStrideTwoActiveShell) {
        const double activeShellThresholdMeters = cornerMetadata.anyColumnHasBasalArch
                                                      ? std::max(3.0 * spacingMeters, 0.75)
                                                      : std::max(2.2 * spacingMeters, 0.55);
        for (std::uint32_t cornerZ = 0U; cornerZ < cornerCount; cornerZ += 2U) {
            const std::size_t sliceOffset = static_cast<std::size_t>(cornerZ) * strideZ;
            for (std::uint32_t cornerX = 0U; cornerX < cornerCount; cornerX += 2U) {
                for (std::uint32_t cornerY = 0U; cornerY < cornerCount; cornerY += 2U) {
                    recordCorner(sliceOffset + static_cast<std::size_t>(cornerY) * strideY + cornerX,
                                 evaluateCornerExact(cornerX, cornerY, cornerZ));
                }
            }
        }
        for (std::uint32_t cornerZ = 0U; cornerZ < cornerCount; ++cornerZ) {
            const std::size_t sliceOffset = static_cast<std::size_t>(cornerZ) * strideZ;
            const bool planeEighteenZ = cornerZ == cornerCount - 1U;
            for (std::uint32_t cornerX = 0U; cornerX < cornerCount; ++cornerX) {
                const bool evenXZ = ((cornerX | cornerZ) & 1U) == 0U;
                const bool planeEighteenXZ = planeEighteenZ || (cornerX == cornerCount - 1U);
                for (std::uint32_t cornerY = evenXZ ? 1U : 0U; cornerY < cornerCount; cornerY += (evenXZ ? 2U : 1U)) {
                    // Dual Contouring only contours cells 0..16 (corners 0..17); even corners on plane 18 were
                    // evaluated above for brick-seam stride-2 symmetry, while odd corners on plane 18 only feed AO.
                    const bool forceInterpolatePlaneEighteen = planeEighteenXZ || (cornerY == cornerCount - 1U);
                    double distanceMeters = 0.0;
                    if (!tryInterpolateInactiveStrideTwoCorner(cornerDistanceData, cornerX, cornerY, cornerZ,
                                                               activeShellThresholdMeters, distanceMeters,
                                                               forceInterpolatePlaneEighteen)) {
                        distanceMeters = evaluateCornerExact(cornerX, cornerY, cornerZ);
                    }
                    recordCorner(sliceOffset + static_cast<std::size_t>(cornerY) * strideY + cornerX, distanceMeters);
                }
            }
        }
    } else {
        for (std::uint32_t cornerZ = 0U; cornerZ < cornerCount; ++cornerZ) {
            const std::size_t sliceOffset = static_cast<std::size_t>(cornerZ) * strideZ;
            for (std::uint32_t cornerX = 0U; cornerX < cornerCount; ++cornerX) {
                for (std::uint32_t cornerY = 0U; cornerY < cornerCount; ++cornerY) {
                    recordCorner(sliceOffset + static_cast<std::size_t>(cornerY) * strideY + cornerX,
                                 evaluateCornerExact(cornerX, cornerY, cornerZ));
                }
            }
        }
    }

    if (!hasSolidCorner || !hasAirCorner) {
        return false;
    }

    thread_local BrickHermiteDirtyEdgeTracker dirtyEdgeTracker{};
    dirtyEdgeTracker.prepareAndClear(sampledGridInOut, specification);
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
        if (useStrideTwoActiveShell && startPrepared.geologicalColumnStack != nullptr &&
            startPrepared.stratifiedContinuumTileCount == 0U) {
            glm::dvec3 smoothGridNormal{};
            if (tryEvaluateSmoothInteriorGridNormal(cornerDistanceData, startX, startY, startZ, endX, endY, endZ,
                                                    crossingFraction, spacingMeters, smoothGridNormal)) {
                return HermiteEdgeCrossing{
                    .positionMeters = crossingMeters, .unitNormal = smoothGridNormal, .valid = true};
            }
        }
        PreparedVolumetricColumn mixedColumnStorage{};
        const PreparedVolumetricColumn* baseColumnPointer = &startPrepared;
        const HoistedColumnVerticalProjection* precomputedProjection =
            hoistedStratifiedColumns[startSlot].fullyStratified ? nullptr : &columnProjections[startSlot];
        const terrainArchetypes::ArchetypeThreeDimensionalColumnCache* archetypeCachePointer =
            columnArchetypeCachesOut[startSlot].initialized ? &columnArchetypeCachesOut[startSlot] : nullptr;
        std::size_t dominantSlot = startSlot;
        if (startX != endX || startZ != endZ) {
            const std::size_t endSlot = static_cast<std::size_t>(endZ) * cornerCount + endX;
            mixedColumnStorage =
                mixPreparedVolumetricColumns(startPrepared, preparedColumnsOut[endSlot], crossingFraction);
            baseColumnPointer = &mixedColumnStorage;
            precomputedProjection = nullptr;
            dominantSlot = crossingFraction < 0.5 ? startSlot : endSlot;
            archetypeCachePointer =
                columnArchetypeCachesOut[dominantSlot].initialized ? &columnArchetypeCachesOut[dominantSlot] : nullptr;
        }
        const bool matchesDominantStack =
            activeStackCache.columnInvariantsValid[dominantSlot] != 0U &&
            baseColumnPointer->geologicalColumnStack == preparedColumnsOut[dominantSlot].geologicalColumnStack;
        const terrainArchetypes::detail::PreparedColumnVolumeStackInvariants* edgeInvariants =
            matchesDominantStack ? &activeStackCache.columnInvariants[dominantSlot] : nullptr;
        const std::size_t edgeRecipeColumnSlot = matchesDominantStack ? dominantSlot : volumetricBrickColumnSlotCount;
        const glm::dvec3 unitNormal = evaluateVolumetricEdgeCrossingNormal(
            columnGrid, *baseColumnPointer, crossingMeters, startMeters, endMeters, startDistance, normalStepMeters,
            precomputedProjection, archetypeCachePointer, &activeStackCache, edgeInvariants, edgeRecipeColumnSlot);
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
                    const std::size_t edgeIndex =
                        computeEdgeAlongXLinearIndex(specification, cornerX, cornerY, cornerZ);
                    sampledGridInOut.edgeCrossingsAlongX[edgeIndex] =
                        sampleSignChangingEdge(cornerX, cornerY, cornerZ, cornerX + 1U, cornerY, cornerZ,
                                               cornerDistanceData[baseIndex], cornerDistanceData[baseIndex + 1U]);
                    dirtyEdgeTracker.alongX.push_back(edgeIndex);
                }
                if (cornerY < activeCellLimit && baseSolid != cornerSolidMask[baseIndex + strideY]) {
                    const std::size_t edgeIndex =
                        computeEdgeAlongYLinearIndex(specification, cornerX, cornerY, cornerZ);
                    sampledGridInOut.edgeCrossingsAlongY[edgeIndex] =
                        sampleSignChangingEdge(cornerX, cornerY, cornerZ, cornerX, cornerY + 1U, cornerZ,
                                               cornerDistanceData[baseIndex], cornerDistanceData[baseIndex + strideY]);
                    dirtyEdgeTracker.alongY.push_back(edgeIndex);
                }
                if (cornerZ < activeCellLimit && baseSolid != cornerSolidMask[baseIndex + strideZ]) {
                    const std::size_t edgeIndex =
                        computeEdgeAlongZLinearIndex(specification, cornerX, cornerY, cornerZ);
                    sampledGridInOut.edgeCrossingsAlongZ[edgeIndex] =
                        sampleSignChangingEdge(cornerX, cornerY, cornerZ, cornerX, cornerY, cornerZ + 1U,
                                               cornerDistanceData[baseIndex], cornerDistanceData[baseIndex + strideZ]);
                    dirtyEdgeTracker.alongZ.push_back(edgeIndex);
                }
            }
        }
    }
    return true;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
