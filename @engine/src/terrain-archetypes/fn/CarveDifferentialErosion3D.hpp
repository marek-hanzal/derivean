#pragma once

#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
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
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext) noexcept {
    const double safeBaseSignedDistanceMeters = detail::sanitizeFiniteDouble(baseSignedDistanceMeters, 0.0);
    const double softRecessDepthMeters = detail::sanitizeNonNegativeDouble(recipe.softLayerRecessDepthMeters);
    const double hardProtrusionMeters = detail::sanitizeNonNegativeDouble(recipe.hardLedgeProtrusionMeters);
    if (!(softRecessDepthMeters > 1.0e-6) && !(hardProtrusionMeters > 1.0e-6)) {
        return safeBaseSignedDistanceMeters;
    }

    // Strict Nyquist & Band B LOD self-gating: sub-grid overhangs smoothly vanish when coarse filter width dominates.
    const double characteristicOverhangWavelengthMeters =
        std::max(2.5 * std::max(std::min(detail::sanitizeNonNegativeDouble(recipe.subStrataScaleMeters),
                                         softRecessDepthMeters + hardProtrusionMeters),
                                0.5),
                 1.0);
    const double wavelengthNyquistWeight = detail::evaluateWavelengthNyquistWeight(
        characteristicOverhangWavelengthMeters, lodContext.horizontalFilterWidthMeters);
    const double threeDimensionalLodGate = detail::evaluateThreeDimensionalLodGate(lodContext);
    const double nyquistCarvingGate = wavelengthNyquistWeight * threeDimensionalLodGate;
    if (!(nyquistCarvingGate > 1.0e-6)) {
        return safeBaseSignedDistanceMeters;
    }

    // Gate lateral differential carving to sloping / cliff faces so flat plains preserve exact macro elevation.
    const core::Vector3Double safeGradientUnit = detail::sanitizeUnitDirectionVector(baseGradientUnit);
    const double upwardNormalComponent =
        std::clamp(core::computeDotProduct(safeGradientUnit, preparedColumn.radialUpUnit), -1.0, 1.0);
    const double horizontalNormalComponent =
        std::sqrt(std::max(0.0, 1.0 - upwardNormalComponent * upwardNormalComponent));
    const double cliffExposureGate = detail::evaluateHermiteSmoothStep(0.28, 0.65, horizontalNormalComponent);
    if (!(cliffExposureGate > 1.0e-6)) {
        return safeBaseSignedDistanceMeters;
    }

    // Taper differential carving smoothly outside the near-surface vertical/distance envelope.
    const double envelopeHalfWidthMeters =
        std::max(detail::sanitizeNonNegativeDouble(recipe.overhangEnvelopeVerticalMeters), 1.0);
    const double surfaceEnvelopeGate =
        1.0 - detail::evaluateHermiteSmoothStep(0.35 * envelopeHalfWidthMeters, envelopeHalfWidthMeters,
                                                std::abs(safeBaseSignedDistanceMeters));
    if (!(surfaceEnvelopeGate > 1.0e-6)) {
        return safeBaseSignedDistanceMeters;
    }

    // Organic 3D alcove / buttress modulation along the cliff face at recipe.gullyIncisionScaleMeters.
    const double gullyScaleMeters = std::max(detail::sanitizeNonNegativeDouble(recipe.gullyIncisionScaleMeters), 1.0);
    const double alcoveModulation =
        0.5 + 0.5 * detail::evaluateSmoothLatticeNoiseSigned(worldPositionMeters, gullyScaleMeters,
                                                             preparedColumn.planetSeed ^ 0x414C434F564533ULL);

    const double hardness = detail::sanitizeClampedUnitDouble(static_cast<double>(horizonSample.layerHardness));
    const double softnessFactor =
        (1.0 - detail::evaluateHermiteSmoothStep(0.15, geologicalStackSoftBedHardnessThreshold, hardness)) *
        (0.75 + 0.25 * alcoveModulation);
    const double resistanceFactor =
        detail::evaluateHermiteSmoothStep(geologicalStackHardBedHardnessThreshold, 0.90, hardness) *
        (0.78 + 0.22 * (1.0 - alcoveModulation));
    const double faultGougeRecessMeters =
        detail::sanitizeClampedUnitDouble(warpSample.faultPlaneProximity) * 0.40 * softRecessDepthMeters;
    const double exposureAmplifier =
        1.0 + 0.20 * detail::sanitizeClampedUnitDouble(preparedColumn.erosionExposureIntensity);

    const double differentialOffsetMeters =
        (softnessFactor * softRecessDepthMeters + faultGougeRecessMeters - resistanceFactor * hardProtrusionMeters) *
        exposureAmplifier * cliffExposureGate * surfaceEnvelopeGate * nyquistCarvingGate;

    return safeBaseSignedDistanceMeters + differentialOffsetMeters;
}

} // namespace derivean::engine::terrainArchetypes
