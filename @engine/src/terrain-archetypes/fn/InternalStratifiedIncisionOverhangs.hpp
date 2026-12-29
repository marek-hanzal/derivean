#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionProfile.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Shared subtle horizontal stratigraphic bedding dip undulation so Band A 3D overhanging cornices and Band A/B/C
// horizontal coloration stay locked to the exact same physical rock horizons.
[[nodiscard]] inline double evaluateStratifiedBeddingDipOffsetMeters(
    const core::Vector3Double& queryWorldPositionMeters, std::uint64_t planetSeed) noexcept {
    return 4.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 1'400.0, planetSeed ^ 0x424544444950ULL);
}

// True 3D Band A Dual Contouring overhanging resistant sandstone/carbonate cornices (< 0 outward projection) and
// recessed soft shale interbed alcoves (> 0 inward undercut) strictly Nyquist-gated per bedding wavelength with a wide
// smooth surface window so steep cliffs never pinch or flip SDF sign discontinuously.
[[nodiscard]] inline double evaluateStratifiedIncisionThreeDimensionalSignedDistanceDelta(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double nyquistPrimary = evaluateWavelengthNyquistWeight(14.0, safeFilterWidthMeters);
    if (!(nyquistPrimary > 1.0e-4)) {
        return 0.0;
    }
    const double surfaceWindow =
        1.0 - evaluateHermiteSmoothStep(3.5, 11.5, std::abs(queryElevationMeters - macroSurfaceElevationMeters));
    if (!(surfaceWindow > 1.0e-4)) {
        return 0.0;
    }

    const double vigor = computeStratifiedIncisionVigor(worldContext);
    const double totalDepthMeters = 585.0 * vigor;
    const double baseCaprockMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0) + totalDepthMeters;
    const double normalizedDepthScale = 585.0 / std::max(totalDepthMeters, 1.0);
    const double beddingDipMeters =
        evaluateStratifiedBeddingDipOffsetMeters(queryWorldPositionMeters, worldContext.planetSeed);
    const double macroCanonicalDepthMeters =
        (baseCaprockMeters + beddingDipMeters - macroSurfaceElevationMeters) * normalizedDepthScale;
    if (macroCanonicalDepthMeters < 8.0 || macroCanonicalDepthMeters > 560.0) {
        return 0.0;
    }

    // Gate overhangs strongly onto steep cliff horizons and attenuate gently across the broad basal shale bench.
    const double rimDropGate = evaluateHermiteSmoothStep(8.0, 22.0, macroCanonicalDepthMeters);
    const double floorDropGate = 1.0 - evaluateHermiteSmoothStep(530.0, 560.0, macroCanonicalDepthMeters);
    const double basalShaleBenchSoftening =
        1.0 - 0.78 * evaluateHermiteSmoothStep(352.0, 375.0, macroCanonicalDepthMeters) *
                  (1.0 - evaluateHermiteSmoothStep(420.0, 444.0, macroCanonicalDepthMeters));
    const double cliffHorizonGate = rimDropGate * floorDropGate * basalShaleBenchSoftening;
    if (!(cliffHorizonGate > 1.0e-4)) {
        return 0.0;
    }

    const double canonicalDepthMeters =
        (baseCaprockMeters + beddingDipMeters - queryElevationMeters) * normalizedDepthScale;
    const double primaryBedPhase = twoPi * (canonicalDepthMeters / 16.0);
    const double secondaryBedPhase = twoPi * (canonicalDepthMeters / 9.5);
    const double nyquistSecondary = evaluateWavelengthNyquistWeight(9.5, safeFilterWidthMeters);
    // Smooth overhanging cornice lip (|d(delta)/dy| <= 0.38): resistant sandstone projects outward (< 0), shale
    // recesses (> 0).
    const double primaryCorniceWave = std::sin(primaryBedPhase) + 0.22 * std::sin(2.0 * primaryBedPhase + 0.40);
    const double secondaryLaminaWave = nyquistSecondary * std::sin(secondaryBedPhase + 0.8);
    const double verticalJointBreak = evaluateSmoothLatticeNoiseSigned(
        core::Vector3Double{queryWorldPositionMeters.coordinateX, queryWorldPositionMeters.coordinateY * 0.25,
                            queryWorldPositionMeters.coordinateZ},
        24.0, worldContext.planetSeed ^ 0x4A4F494E5431ULL);
    const double fineBlockFracture =
        nyquistSecondary *
        evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 9.0, worldContext.planetSeed ^ 0x4A4F494E5432ULL);

    const double jointEnvelope = 0.74 + 0.26 * verticalJointBreak;
    const double rawSignedDeltaMeters =
        (-1.15 * primaryCorniceWave - 0.32 * secondaryLaminaWave + 0.25 * fineBlockFracture) * jointEnvelope;
    return std::clamp(rawSignedDeltaMeters, -2.0, 2.0) * nyquistPrimary * surfaceWindow * cliffHorizonGate;
}

struct StratifiedIncisionMatterClassAssignment {
    std::uint8_t primaryMatterClass = surfaceVolumetricTerrain::volumetricMatterSandstoneSedimentary;
    std::uint8_t secondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterCarbonateLimestone;
    float secondaryMatterBlend = 0.25f;
};

[[nodiscard]] inline StratifiedIncisionMatterClassAssignment selectStratifiedIncisionTierMatterClasses(
    double canonicalDepthMeters, float gentleSlopeBlend, float cliffBaseTalus, float coalescingFanWeight,
    float basaltBasementShare) noexcept {
    using namespace surfaceVolumetricTerrain;
    if (canonicalDepthMeters < 88.0) {
        return {
            .primaryMatterClass =
                canonicalDepthMeters < 32.0 ? volumetricMatterCarbonateLimestone : volumetricMatterSandstoneSedimentary,
            .secondaryMatterClass = volumetricMatterSandstoneSedimentary,
            .secondaryMatterBlend = 0.30f,
        };
    }
    if (canonicalDepthMeters < 220.0) {
        const bool isTalusShelf = coalescingFanWeight > 0.42f && gentleSlopeBlend > 0.45f;
        return {
            .primaryMatterClass = isTalusShelf ? volumetricMatterTalusScree
                                               : (gentleSlopeBlend > 0.55f ? volumetricMatterShaleFine
                                                                           : volumetricMatterSandstoneSedimentary),
            .secondaryMatterClass = volumetricMatterShaleFine,
            .secondaryMatterBlend = std::max(0.40f * gentleSlopeBlend, coalescingFanWeight),
        };
    }
    if (canonicalDepthMeters < 358.0) {
        return {
            .primaryMatterClass = volumetricMatterCarbonateLimestone,
            .secondaryMatterClass = volumetricMatterSandstoneSedimentary,
            .secondaryMatterBlend = 0.35f,
        };
    }
    if (canonicalDepthMeters < 438.0) {
        return {
            .primaryMatterClass = cliffBaseTalus > 0.35f ? volumetricMatterTalusScree : volumetricMatterShaleFine,
            .secondaryMatterClass = volumetricMatterTalusScree,
            .secondaryMatterBlend = cliffBaseTalus,
        };
    }
    return {
        .primaryMatterClass = volumetricMatterIgneousGranite,
        .secondaryMatterClass = volumetricMatterMaficCrystalline,
        .secondaryMatterBlend = basaltBasementShare,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
