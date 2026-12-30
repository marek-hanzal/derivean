#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterLattice.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Lightweight macro geological drive wired into Layer 4 InstanceChannel clustering and sheltered vegetation
// (zero C++ 3D VolumeStack mirror; full 3D VolumeStack lives exclusively in Slang compute shaders).
struct MicroClutterGeologicalDrive {
    double fractureProximity = 0.0;
    double mantleCoverWeight = 0.0;
    double talusCoverWeight = 0.0;
    double soilMantleWeight = 0.0;
    double snowIceMantleWeight = 0.0;
    std::uint8_t surficialDepositKind = surficialDepositKindNone;
    bool fromVolumeStack = false;
};

[[nodiscard]] inline MicroClutterGeologicalDrive packMicroClutterDriveFromFields(
    double fractureProximity, double mantleCoverWeight, std::uint8_t surficialDepositKind) noexcept {
    MicroClutterGeologicalDrive drive{};
    drive.fractureProximity = sanitizeClampedUnitDouble(fractureProximity);
    drive.mantleCoverWeight = sanitizeClampedUnitDouble(mantleCoverWeight);
    drive.surficialDepositKind = surficialDepositKind;
    drive.talusCoverWeight = drive.surficialDepositKind == surficialDepositKindTalus ? drive.mantleCoverWeight : 0.0;
    drive.soilMantleWeight =
        drive.surficialDepositKind == surficialDepositKindSoilMantle ? drive.mantleCoverWeight : 0.0;
    drive.snowIceMantleWeight = (drive.surficialDepositKind == surficialDepositKindSnowMantle ||
                                 drive.surficialDepositKind == surficialDepositKindGlacialIce)
                                    ? drive.mantleCoverWeight
                                    : 0.0;
    drive.fromVolumeStack = true;
    return drive;
}

[[nodiscard]] inline MicroClutterGeologicalDrive evaluateMicroClutterGeologicalDrive(
    const core::Vector3Double& surfacePositionMeters, const core::Vector3Double& terrainNormalUnit,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    const ArchetypeVolumeSample& volumeSample, const ArchetypeCachedPointSample* cachedPoint = nullptr,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr) noexcept {
    static_cast<void>(surfacePositionMeters);
    static_cast<void>(stratigraphyState);
    if (volumeSample.fractureProximity > 0.0f || volumeSample.mantleCoverWeight > 0.0f ||
        volumeSample.surficialDepositKind != surficialDepositKindNone) {
        return packMicroClutterDriveFromFields(static_cast<double>(volumeSample.fractureProximity),
                                               static_cast<double>(volumeSample.mantleCoverWeight),
                                               volumeSample.surficialDepositKind);
    }

    const ResolvedGeologicalStackRecipe resolved =
        resolveArchetypeGeologicalStackRecipe(regionalWeights.primaryIdentifier, worldContext, regionalWeights);
    if (!resolved.active || !(resolved.activeWeight > 1.0e-5f)) {
        return {};
    }

    const double weight = std::clamp(static_cast<double>(resolved.activeWeight), 0.0, 1.0);
    const double upwardCosine =
        std::clamp(core::computeDotProduct(sanitizeUnitDirectionVector(terrainNormalUnit),
                                           sanitizeUnitDirectionVector(worldContext.unitDirection)),
                   -1.0, 1.0);
    const double slopeGradient =
        upwardCosine > 1.0e-4 ? (std::sqrt(std::max(0.0, 1.0 - upwardCosine * upwardCosine)) / upwardCosine) : 100.0;
    const double brittleDamage = sanitizeClampedUnitDouble(worldContext.brittleDamage);
    const double fractureDrive =
        resolved.recipe.conjugateJointSetCount > 0U && resolved.recipe.fractureApertureMeters > 1.0e-4
            ? std::clamp((0.35 + 0.65 * brittleDamage) * evaluateHermiteSmoothStep(0.25, 0.85, slopeGradient), 0.0, 1.0)
            : 0.0;

    GeologicalColumnMacroCoupling coupling{};
    if (cachedPoint != nullptr && cachedPoint->valid) {
        coupling = extractGeologicalColumnMacroCoupling(*cachedPoint, worldContext.elevationMeters,
                                                        worldContext.elevationMeters);
    }

    const double snowCover =
        std::max(sanitizeClampedUnitDouble(static_cast<double>(volumeSample.snowIceCoverFraction)),
                 evaluateHermiteSmoothStep(0.05, 0.35,
                                           sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter) /
                                               snowPackBulkDensityKilogramsPerCubicMeter));
    const double soilCover =
        evaluateHermiteSmoothStep(0.02, 0.25, sanitizeNonNegativeDouble(worldContext.soilThicknessMeters)) *
        (1.0 - evaluateHermiteSmoothStep(0.35, 1.10, slopeGradient)) * coupling.localSoilMantleRetentionFactor;
    const double talusCover =
        std::max(coupling.localSurfaceDebrisCoverFraction,
                 volumeSample.primaryMatterClass == surfaceExplorer::surfaceMatterClassTalusScree ? 0.85 : 0.0);

    std::uint8_t depositKind = surficialDepositKindNone;
    double mantleCover = 0.0;
    if (snowCover >= soilCover && snowCover >= talusCover && snowCover > 0.10) {
        depositKind = surficialDepositKindSnowMantle;
        mantleCover = snowCover;
    } else if (soilCover >= talusCover && soilCover > 0.10) {
        depositKind = surficialDepositKindSoilMantle;
        mantleCover = soilCover;
    } else if (talusCover > 0.10) {
        depositKind = surficialDepositKindTalus;
        mantleCover = talusCover;
    }
    return packMicroClutterDriveFromFields(fractureDrive * weight, mantleCover * weight, depositKind);
}

// Evaluates O(1) sheltered micro-pocket weight [0..1] combining organic terrain hollow pockets and leeward boulder
// shelter behind nearby planet-fixed clast cluster anchors so grass clumps around rocks & hollows rather than a grid.
[[nodiscard]] inline double evaluateShelteredGrassPocketWeight(const core::Vector3Double& surfacePositionMeters,
                                                               const core::Vector3Double& unitDirection,
                                                               const WorldArchetypeContext& worldContext,
                                                               std::uint64_t planetSeed,
                                                               std::uint64_t clastStreamSalt) noexcept {
    const double broadPocket =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(surfacePositionMeters, 14.0, planetSeed ^ 0x47524153504B31ULL);
    const double finePocket =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(surfacePositionMeters, 5.2, planetSeed ^ 0x47524153504B32ULL);
    const double hollowClumpWeight = evaluateHermiteSmoothStep(0.32, 0.72, 0.62 * broadPocket + 0.38 * finePocket);

    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const std::int64_t faceIndex = selectDominantSphereFaceIndex(unitDirection);
    double horizontalMeters = 0.0;
    double verticalMeters = 0.0;
    extractSphereFacePlaneCoordinates(core::scaleVector(unitDirection, planetRadiusMeters), faceIndex, horizontalMeters,
                                      verticalMeters);
    const double spacingMeters = microClutterClastLatticeSpacingMeters;
    const auto cellHorizontal = static_cast<std::int64_t>(std::floor(horizontalMeters / spacingMeters));
    const auto cellVertical = static_cast<std::int64_t>(std::floor(verticalMeters / spacingMeters));
    const std::uint64_t anchorSeed =
        hashLatticeCoordinates(cellHorizontal, cellVertical, faceIndex, planetSeed ^ clastStreamSalt);
    const double anchorHorizontal = (static_cast<double>(cellHorizontal) +
                                     convertBitsToUnitDouble(mixSplitMix64Bits(anchorSeed ^ 0x1111111111111111ULL))) *
                                    spacingMeters;
    const double anchorVertical = (static_cast<double>(cellVertical) +
                                   convertBitsToUnitDouble(mixSplitMix64Bits(anchorSeed ^ 0x2222222222222222ULL))) *
                                  spacingMeters;
    const double distanceToAnchorMeters =
        std::hypot(horizontalMeters - anchorHorizontal, verticalMeters - anchorVertical);
    const double leeRingShelter = evaluateHermiteSmoothStep(0.55, 1.40, distanceToAnchorMeters) *
                                  (1.0 - evaluateHermiteSmoothStep(2.40, 4.80, distanceToAnchorMeters));
    return std::clamp(std::max(hollowClumpWeight, 0.85 * leeRingShelter), 0.0, 1.0);
}

} // namespace derivean::engine::terrainArchetypes::detail
