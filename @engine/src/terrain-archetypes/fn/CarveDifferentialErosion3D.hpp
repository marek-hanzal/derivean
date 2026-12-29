#pragma once

#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalArchAperture3D.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/StratigraphicHorizonSample.hpp"
#include "terrain-archetypes/schema/StratigraphicWarpSample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes {

// Pass 3: True 3D differential erosion carving driven by local rock hardness (Selby 1993; Peytavie et al. 2009;
// docs/credits.md). Soft horizons (hardness < 0.45) recess inward (+SDF -> undercut air alcoves) while hard resistant
// strata (hardness > 0.60) protrude outward (-SDF -> true 3D overhanging caprock ledges), strictly Nyquist-gated via
// ArchetypeLodContext::horizontalFilterWidthMeters.
[[nodiscard]] inline double carveDifferentialErosion3D(
    const core::Vector3Double& worldPositionMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& baseGradientUnit, const StratigraphicWarpSample& warpSample,
    const StratigraphicHorizonSample& horizonSample, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext,
    bool suppressOverhangUndercut = false) noexcept {
    const double safeBaseSignedDistanceMeters = detail::sanitizeFiniteDouble(baseSignedDistanceMeters, 0.0);
    const core::Vector3Double safeGradientUnit = detail::sanitizeUnitDirectionVector(baseGradientUnit);
    const double upwardNormalComponent =
        std::clamp(core::computeDotProduct(safeGradientUnit, preparedColumn.radialUpUnit), -1.0, 1.0);
    const double horizontalNormalComponent =
        std::sqrt(std::max(0.0, 1.0 - upwardNormalComponent * upwardNormalComponent));

    const double softRecessDepthMeters = detail::sanitizeNonNegativeDouble(recipe.softLayerRecessDepthMeters);
    const double hardProtrusionMeters = detail::sanitizeNonNegativeDouble(recipe.hardLedgeProtrusionMeters);
    const double rimstoneLipMeters = detail::sanitizeNonNegativeDouble(recipe.carbonateRimstoneLipOverhangMeters);
    const double columnCarvingGate =
        detail::sanitizeClampedUnitDouble(preparedColumn.localDifferentialCarvingGate) *
        (1.0 - detail::evaluateHermiteSmoothStep(
                   0.04, 0.28, detail::sanitizeClampedUnitDouble(preparedColumn.localSurfaceFluidMask)));
    double erodedSignedDistanceMeters = safeBaseSignedDistanceMeters;
    if ((softRecessDepthMeters > 1.0e-6 || hardProtrusionMeters > 1.0e-6 || rimstoneLipMeters > 1.0e-6) &&
        columnCarvingGate > 1.0e-6) {
        // Strict Nyquist & Band B LOD self-gating: sub-grid overhangs vanish when coarse filter width dominates.
        const double characteristicOverhangWavelengthMeters =
            std::max(2.5 * std::max(std::min(detail::sanitizeNonNegativeDouble(recipe.subStrataScaleMeters),
                                             softRecessDepthMeters + hardProtrusionMeters + rimstoneLipMeters),
                                    0.5),
                     1.0);
        const double wavelengthNyquistWeight = detail::evaluateWavelengthNyquistWeight(
            characteristicOverhangWavelengthMeters, lodContext.horizontalFilterWidthMeters);
        const double threeDimensionalLodGate = detail::evaluateThreeDimensionalLodGate(lodContext);
        const double nyquistCarvingGate = wavelengthNyquistWeight * threeDimensionalLodGate;
        const double cliffExposureGate = rimstoneLipMeters > 1.0e-6
                                             ? detail::evaluateHermiteSmoothStep(0.18, 0.55, horizontalNormalComponent)
                                             : detail::evaluateHermiteSmoothStep(0.28, 0.65, horizontalNormalComponent);
        const double envelopeHalfWidthMeters =
            std::max(detail::sanitizeNonNegativeDouble(recipe.overhangEnvelopeVerticalMeters), 1.0);
        const double surfaceEnvelopeGate =
            1.0 - detail::evaluateHermiteSmoothStep(0.35 * envelopeHalfWidthMeters, envelopeHalfWidthMeters,
                                                    std::abs(safeBaseSignedDistanceMeters));
        const double combinedCarvingGate =
            cliffExposureGate * surfaceEnvelopeGate * nyquistCarvingGate * columnCarvingGate;

        if (combinedCarvingGate > 1.0e-6) {
            const double gullyScaleMeters =
                std::max(detail::sanitizeNonNegativeDouble(recipe.gullyIncisionScaleMeters), 1.0);
            const core::Vector3Double warpedErosionPosition =
                core::addVectors(worldPositionMeters, core::scaleVector(warpSample.domainWarpWorldOffsetMeters, 0.65));
            const double effectiveWindAnisotropy = std::clamp(
                detail::sanitizeClampedUnitDouble(preparedColumn.windAnisotropyStrength) *
                    std::clamp(detail::sanitizeNonNegativeDouble(recipe.windAnisotropyErosionScale), 0.0, 2.0),
                0.0, 1.5);
            const double effectiveFabricAnisotropy = std::clamp(
                detail::sanitizeClampedUnitDouble(preparedColumn.fabricAnisotropyStrength) *
                    std::clamp(detail::sanitizeNonNegativeDouble(recipe.fabricAnisotropyStrengthScale), 0.0, 2.0),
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
                    core::computeDotProduct(warpedErosionPosition, preparedColumn.fabricAnisotropyAxisUnit);
                anisotropicErosionPosition = core::addVectors(
                    anisotropicErosionPosition,
                    core::scaleVector(preparedColumn.fabricAnisotropyAxisUnit,
                                      alongFabricMeters * (1.0 / (1.0 + 0.70 * effectiveFabricAnisotropy) - 1.0)));
            }
            const double alcoveModulation =
                0.5 + 0.5 * detail::evaluateSmoothLatticeNoiseSigned(anisotropicErosionPosition, gullyScaleMeters,
                                                                     preparedColumn.planetSeed ^ 0x414C434F564533ULL);
            const double windwardFacing = std::clamp(
                -core::computeDotProduct(safeGradientUnit, preparedColumn.prevailingWindAxisUnit), -1.0, 1.0);
            const double windScourMultiplier = 1.0 + 0.24 * effectiveWindAnisotropy * windwardFacing;
            const double leewardProtectionMultiplier = 1.0 - 0.18 * effectiveWindAnisotropy * windwardFacing;

            const double hardness = detail::sanitizeClampedUnitDouble(static_cast<double>(horizonSample.layerHardness));
            const double steepProtrusionGate = detail::evaluateHermiteSmoothStep(0.48, 0.80, horizontalNormalComponent);
            // Prevent horizontal protrusion on steep vertical cliff brinks (> 63 deg) from projecting upward above the
            // flat rim or detaching into isolated floating summit chips, while preserving 100% protrusion at 45 deg.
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
            const double faultGougeRecessMeters =
                detail::sanitizeClampedUnitDouble(warpSample.faultPlaneProximity) * 0.40 * softRecessDepthMeters;
            const double exposureAmplifier =
                1.0 + 0.20 * detail::sanitizeClampedUnitDouble(preparedColumn.erosionExposureIntensity);

            double rimstoneDraperyOffsetMeters = 0.0;
            if (rimstoneLipMeters > 1.0e-6) {
                const double radialProjection =
                    core::computeDotProduct(worldPositionMeters, preparedColumn.radialUpUnit);
                const core::Vector3Double tangentialMeters = core::subtractVectors(
                    worldPositionMeters, core::scaleVector(preparedColumn.radialUpUnit, radialProjection));
                const core::Vector3Double stretchedVertical = core::addVectors(
                    tangentialMeters, core::scaleVector(preparedColumn.radialUpUnit, radialProjection * 0.14));
                const double verticalFluteWave = detail::evaluateSmoothLatticeNoiseSigned(
                    stretchedVertical, 7.5, preparedColumn.planetSeed ^ 0x52494D464C33ULL);
                const double bandPhaseRadians =
                    6.283185307179586 * static_cast<double>(horizonSample.stratigraphicBandPhase);
                const double lipWave = -std::cos(bandPhaseRadians);
                rimstoneDraperyOffsetMeters =
                    rimstoneLipMeters * (0.52 * lipWave - 0.48 * verticalFluteWave) * verticalBrinkSafetyGate;
            }

            double differentialOffsetMeters = ((softnessFactor * softRecessDepthMeters + faultGougeRecessMeters -
                                                resistanceFactor * hardProtrusionMeters) *
                                                   exposureAmplifier +
                                               rimstoneDraperyOffsetMeters) *
                                              combinedCarvingGate;
            if (suppressOverhangUndercut) {
                differentialOffsetMeters = std::min(0.0, differentialOffsetMeters);
            }
            erodedSignedDistanceMeters += differentialOffsetMeters;
        }
    }

    return detail::applyBasalArchApertureCarving3D(worldPositionMeters, erodedSignedDistanceMeters,
                                                   safeBaseSignedDistanceMeters, upwardNormalComponent, warpSample,
                                                   preparedColumn, recipe, lodContext, suppressOverhangUndercut);
}

} // namespace derivean::engine::terrainArchetypes
