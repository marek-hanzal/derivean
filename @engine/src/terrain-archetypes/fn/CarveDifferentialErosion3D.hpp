#pragma once

#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalArchAperture3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalDomainWarp3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalHighwayMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/StratigraphicHorizonSample.hpp"
#include "terrain-archetypes/schema/StratigraphicWarpSample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::terrainArchetypes {

// Pass 3: True 3D differential erosion carving driven by local rock hardness (Selby 1993; Peytavie et al. 2009;
// docs/credits.md). Soft horizons recess inward while resistant strata protrude outward, strictly Nyquist-gated and
// smoothly bounded inside [-pass3OuterCarveMeters, +pass3OuterAddMeters] for zero-discontinuity envelope skipping.
[[nodiscard]] inline double carveDifferentialErosion3DPrepared(
    const core::Vector3Double& worldPositionMeters, double radialLengthMeters, const core::Vector3Double& sphereMeters,
    double baseSignedDistanceMeters, const core::Vector3Double& safeGradientUnit, double upwardNormalComponent,
    double horizontalNormalComponent, const StratigraphicWarpSample& warpSample,
    const StratigraphicHorizonSample& horizonSample, const PreparedGeologicalColumnStack& preparedColumn,
    const detail::PreparedGeologicalRecipeConstants& constants, bool suppressOverhangUndercut = false,
    detail::GeologicalDomainWarpLatticeCache* latticeCache = nullptr,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants = nullptr) noexcept {
    const double safeBaseSignedDistanceMeters = detail::sanitizeFiniteDouble(baseSignedDistanceMeters, 0.0);
    const double columnCarvingGate =
        columnInvariants != nullptr
            ? columnInvariants->columnCarvingGate
            : detail::sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.localDifferentialCarvingGate)) *
                  (1.0 - detail::evaluateHermiteSmoothStep(0.04, 0.28,
                                                           detail::sanitizeClampedUnitDouble(static_cast<double>(
                                                               preparedColumn.localSurfaceFluidMask))));
    double erodedSignedDistanceMeters = safeBaseSignedDistanceMeters;
    const double hardness = detail::sanitizeClampedUnitDouble(static_cast<double>(horizonSample.layerHardness));
    const bool hasAnyHorizonDifferential =
        hardness < geologicalStackSoftBedHardnessThreshold || hardness > geologicalStackHardBedHardnessThreshold ||
        warpSample.faultPlaneProximity > 1.0e-6 || constants.precipitateLipMeters > 1.0e-6;
    if (constants.hasDifferentialCarving && columnCarvingGate > 1.0e-6 && hasAnyHorizonDifferential) {
        const double cliffExposureGate = constants.precipitateLipMeters > 1.0e-6
                                             ? detail::evaluateHermiteSmoothStep(0.18, 0.55, horizontalNormalComponent)
                                             : detail::evaluateHermiteSmoothStep(0.28, 0.65, horizontalNormalComponent);
        const double innerEnvelopeMeters = safeBaseSignedDistanceMeters >= 0.0 ? constants.passThreeInnerAddMeters
                                                                               : constants.passThreeInnerCarveMeters;
        const double outerEnvelopeMeters = safeBaseSignedDistanceMeters >= 0.0 ? constants.passThreeOuterAddMeters
                                                                               : constants.passThreeOuterCarveMeters;
        const double surfaceEnvelopeGate =
            1.0 - detail::evaluateHermiteSmoothStep(innerEnvelopeMeters, outerEnvelopeMeters,
                                                    std::abs(safeBaseSignedDistanceMeters));
        const double combinedCarvingGate =
            cliffExposureGate * surfaceEnvelopeGate * constants.nyquistCarvingGate * columnCarvingGate;

        if (combinedCarvingGate > 1.0e-6) {
            const core::Vector3Double warpedErosionPosition =
                core::addVectors(worldPositionMeters, core::scaleVector(warpSample.domainWarpWorldOffsetMeters, 0.65));
            const double effectiveWindAnisotropy =
                columnInvariants != nullptr ? columnInvariants->effectiveWindAnisotropy
                                            : std::clamp(detail::sanitizeClampedUnitDouble(static_cast<double>(
                                                             preparedColumn.windAnisotropyStrength)) *
                                                             constants.windAnisotropyErosionScale,
                                                         0.0, 1.5);
            const double effectiveFabricAnisotropy =
                columnInvariants != nullptr ? columnInvariants->effectiveFabricAnisotropy
                                            : std::clamp(detail::sanitizeClampedUnitDouble(static_cast<double>(
                                                             preparedColumn.fabricAnisotropyStrength)) *
                                                             constants.fabricAnisotropyStrengthScale,
                                                         0.0, 1.5);
            core::Vector3Double anisotropicErosionPosition = warpedErosionPosition;
            if (effectiveWindAnisotropy > 1.0e-5) {
                const double alongWindMeters =
                    core::computeDotProduct(warpedErosionPosition, preparedColumn.prevailingWindAxisUnit);
                const double crossWindMeters =
                    core::computeDotProduct(warpedErosionPosition, preparedColumn.windCrossAxisUnit);
                anisotropicErosionPosition = core::addVectors(
                    anisotropicErosionPosition,
                    core::addVectors(
                        core::scaleVector(preparedColumn.prevailingWindAxisUnit,
                                          alongWindMeters * (1.0 / (1.0 + 1.15 * effectiveWindAnisotropy) - 1.0)),
                        core::scaleVector(preparedColumn.windCrossAxisUnit,
                                          crossWindMeters * (0.45 * effectiveWindAnisotropy))));
            } else if (effectiveFabricAnisotropy > 1.0e-5) {
                const double alongFabricMeters =
                    core::computeDotProduct(warpedErosionPosition, preparedColumn.strikeAxisUnit);
                anisotropicErosionPosition = core::addVectors(
                    anisotropicErosionPosition,
                    core::scaleVector(preparedColumn.strikeAxisUnit,
                                      alongFabricMeters * (1.0 / (1.0 + 0.70 * effectiveFabricAnisotropy) - 1.0)));
            }
            const double alcoveModulation =
                0.5 + 0.5 * detail::evaluateSmoothLatticeNoiseSignedCached(
                                anisotropicErosionPosition, constants.gullyScaleMeters,
                                preparedColumn.planetSeed ^ 0x414C434F564533ULL,
                                latticeCache != nullptr ? &latticeCache->alcoveCache : nullptr);
            const double windwardFacing = std::clamp(
                -core::computeDotProduct(safeGradientUnit, preparedColumn.prevailingWindAxisUnit), -1.0, 1.0);
            const double windScourMultiplier = 1.0 + 0.24 * effectiveWindAnisotropy * windwardFacing;
            const double leewardProtectionMultiplier = 1.0 - 0.18 * effectiveWindAnisotropy * windwardFacing;

            const double steepProtrusionGate = detail::evaluateHermiteSmoothStep(0.48, 0.80, horizontalNormalComponent);
            const double verticalBrinkSafetyGate =
                safeBaseSignedDistanceMeters > 0.0
                    ? detail::evaluateHermiteSmoothStep(0.45, 0.68, upwardNormalComponent)
                    : 1.0;
            const double softnessFactor =
                (1.0 - detail::evaluateHermiteSmoothStep(0.15, geologicalStackSoftBedHardnessThreshold, hardness)) *
                (0.75 + 0.25 * alcoveModulation) * windScourMultiplier;
            const double resistanceFactor =
                detail::evaluateHermiteSmoothStep(geologicalStackHardBedHardnessThreshold, 0.90, hardness) *
                steepProtrusionGate * verticalBrinkSafetyGate * (0.78 + 0.22 * (1.0 - alcoveModulation)) *
                leewardProtectionMultiplier;
            const double faultGougeRecessMeters = detail::sanitizeClampedUnitDouble(warpSample.faultPlaneProximity) *
                                                  0.40 * constants.softRecessDepthMeters;
            const double exposureAmplifier = columnInvariants != nullptr
                                                 ? columnInvariants->exposureAmplifier
                                                 : (1.0 + 0.20 * detail::sanitizeClampedUnitDouble(static_cast<double>(
                                                                     preparedColumn.erosionExposureIntensity)));

            double precipitateDraperyOffsetMeters = 0.0;
            if (constants.precipitateLipMeters > 1.0e-6) {
                const double radialProjection =
                    core::computeDotProduct(worldPositionMeters, preparedColumn.radialUpUnit);
                const core::Vector3Double tangentialMeters = core::subtractVectors(
                    worldPositionMeters, core::scaleVector(preparedColumn.radialUpUnit, radialProjection));
                const core::Vector3Double stretchedVertical = core::addVectors(
                    tangentialMeters, core::scaleVector(preparedColumn.radialUpUnit, radialProjection * 0.14));
                const double verticalFluteWave = detail::evaluateSmoothLatticeNoiseSignedCached(
                    stretchedVertical, 7.5, preparedColumn.planetSeed ^ 0x52494D464C33ULL,
                    latticeCache != nullptr ? &latticeCache->fluteCache : nullptr);
                const double bandPhaseRadians =
                    2.0 * std::numbers::pi * static_cast<double>(horizonSample.stratigraphicBandPhase);
                const double lipWave = -detail::evaluateSingleSineHighway(bandPhaseRadians + 0.5 * std::numbers::pi);
                precipitateDraperyOffsetMeters = constants.precipitateLipMeters *
                                                 (0.52 * lipWave - 0.48 * verticalFluteWave) * verticalBrinkSafetyGate;
            }

            double differentialOffsetMeters =
                ((softnessFactor * constants.softRecessDepthMeters + faultGougeRecessMeters -
                  resistanceFactor * constants.hardProtrusionMeters) *
                     exposureAmplifier +
                 precipitateDraperyOffsetMeters) *
                combinedCarvingGate;
            if (suppressOverhangUndercut) {
                differentialOffsetMeters = std::min(0.0, differentialOffsetMeters);
            }
            erodedSignedDistanceMeters += differentialOffsetMeters;
        }
    }

    return detail::applyBasalArchApertureCarving3DPrepared(
        worldPositionMeters, radialLengthMeters, sphereMeters, erodedSignedDistanceMeters, safeBaseSignedDistanceMeters,
        upwardNormalComponent, warpSample, preparedColumn, constants, suppressOverhangUndercut);
}

} // namespace derivean::engine::terrainArchetypes
