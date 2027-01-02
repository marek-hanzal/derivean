#pragma once

#include "fast-mathematics/fn/FastPower.hpp"
#include "fast-mathematics/fn/FastSineCosine.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr std::uint64_t bolideImpactBasisSeedSalt = 0x424F4C4944454931ULL;
inline constexpr std::uint64_t bolideImpactFrameSeedSalt = 0x424F4C4944454932ULL;

// Physical geomorphology vigor scaling from authoritative brittle crustal shock damage and aridity
// (Melosh 1989 Ch. 8; Pike 1977; Howard 2007; docs/credits.md).
[[nodiscard]] inline double computeBolideImpactVigor(const WorldArchetypeContext& worldContext) noexcept {
    const double damage = sanitizeClampedUnitDouble(worldContext.brittleDamage);
    const double damageFactor = 0.76 + 0.32 * evaluateHermiteSmoothStep(0.24, 0.85, damage);
    const double drynessFactor =
        0.90 + 0.14 * (1.0 - evaluateHermiteSmoothStep(0.02, 0.16,
                                                       sanitizeClampedUnitDouble(worldContext.poreMoistureFraction)));
    return std::clamp(damageFactor * drynessFactor, 0.74, 1.12);
}

// Smooth C1 azimuthal rim-planform modulation sampled on the 3D planet-fixed rim ring (zero +-pi seam).
// Produces natural sub-polygonal rims and gentle headwall collapse scallops without razor-sharp shards.
[[nodiscard]] inline double evaluateBolideRimRadiusWarpFactor(const core::Vector3Double& craterCenterUnit,
                                                              const core::Vector3Double& radialTangentUnit,
                                                              double nominalRimRadiusMeters, double craterAgeFraction,
                                                              std::uint64_t craterSeed) noexcept {
    const core::Vector3Double ringDirection =
        core::addVectors(core::scaleVector(craterCenterUnit, 4.0), radialTangentUnit);
    const double polygonWave = evaluateSmoothLatticeNoiseSigned(ringDirection, 0.72, craterSeed ^ 0x52494D5031ULL);
    const double scallopWave = evaluateSmoothLatticeNoiseSigned(ringDirection, 0.38, craterSeed ^ 0x52494D5332ULL);
    const double complexityScale = evaluateHermiteSmoothStep(110.0, 540.0, nominalRimRadiusMeters);
    const double ageBroadening = 1.0 + 0.18 * sanitizeClampedUnitDouble(craterAgeFraction);
    const double rawOffset = (0.048 * polygonWave + 0.036 * complexityScale * scallopWave) * ageBroadening;
    return std::clamp(1.0 + rawOffset, 0.88, 1.12);
}

// Low-frequency azimuthal ejecta-lobe reach factor (0.68..1.38) creating asymmetric dramatic ejecta fingers and
// shadowed outer escarpment lobes extending unevenly across the inter-crater plains (Melosh 1989 Ch. 6).
[[nodiscard]] inline double evaluateBolideEjectaLobeReachFactor(const core::Vector3Double& craterCenterUnit,
                                                                const core::Vector3Double& radialTangentUnit,
                                                                double coneFlankStrength,
                                                                std::uint64_t craterSeed) noexcept {
    const core::Vector3Double ringDirection =
        core::addVectors(core::scaleVector(craterCenterUnit, 4.0), radialTangentUnit);
    const double broadLobeWave = evaluateSmoothLatticeNoiseSigned(ringDirection, 0.62, craterSeed ^ 0x4C4F424531ULL);
    const double secondaryLobeWave =
        evaluateSmoothLatticeNoiseSigned(ringDirection, 0.34, craterSeed ^ 0x4C4F424532ULL);
    const double rawReach = 1.0 + (0.26 + 0.14 * coneFlankStrength) * (0.68 * broadLobeWave + 0.32 * secondaryLobeWave);
    return std::clamp(rawReach, 0.66, 1.40);
}

struct BolideRadialSlumpSample {
    double outerRampartMultiplier = 1.0;
    double additiveElevationMeters = 0.0;
    double ridgeCrestMask = 0.0;
    double chuteIncisionMask = 0.0;
    double ejectaRayBrightness = 0.0;
};

// Analytical 3D crater-local continuous radial debris slumps, dendritic branching mass-wasting chutes, scalloped
// headwall spurs, and terraced blocky ejecta ridges sculpted strictly monotonically downhill from the rim crest
// (Melosh 1989 Ch. 6 & Ch. 8; Howard 2007; Musgrave, Kolb & Mace 1989; docs/credits.md).
// Bounded strictly below rim height via multiplicative rampart carving (zero alpine shark-tooth spikes above rims),
// zero +-pi branch cut, and exact physical circumferential Nyquist wavelength gating.
[[nodiscard]] inline BolideRadialSlumpSample evaluateBolideRadialSlumpField(
    const core::Vector3Double& craterCenterUnit, const core::Vector3Double& radialTangentUnit, double normalizedRadius,
    double nominalRimRadiusMeters, double rimHeightMeters, double craterAgeFraction, double coneFlankStrength,
    double horizontalFilterWidthMeters, std::uint64_t craterSeed,
    const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames) noexcept {
    BolideRadialSlumpSample output{};
    if (normalizedRadius < 0.48 || normalizedRadius > 2.65 || !(rimHeightMeters > 0.5)) {
        return output;
    }

    const double freshFactor = 1.0 - 0.42 * sanitizeClampedUnitDouble(craterAgeFraction);
    const double outwardProgress = std::max(0.0, normalizedRadius - 1.0);
    const double safeRadiusMeters = std::max(nominalRimRadiusMeters, 20.0);

    // Smooth downhill meandering warp of the radial spoke direction so gullies bend and branch naturally.
    const core::Vector3Double crossTangent =
        sanitizeUnitDirectionVector(core::computeCrossProduct(craterCenterUnit, radialTangentUnit));
    const core::Vector3Double warpProbe =
        core::addVectors(core::scaleVector(craterCenterUnit, 4.0),
                         core::addVectors(core::scaleVector(radialTangentUnit, 1.0),
                                          core::scaleVector(craterCenterUnit, 0.45 * std::log1p(outwardProgress))));
    const double bendRadians = 0.22 * evaluateSmoothLatticeNoiseSigned(warpProbe, 0.46, craterSeed ^ 0x5741525031ULL) *
                               (0.15 + 0.85 * evaluateHermiteSmoothStep(0.0, 1.25, outwardProgress));
    const auto bendAnglePair = fastMathematics::evaluateFastSineCosine(bendRadians);
    const core::Vector3Double warpedRadial =
        sanitizeUnitDirectionVector(core::addVectors(core::scaleVector(radialTangentUnit, bendAnglePair.cosine),
                                                     core::scaleVector(crossTangent, bendAnglePair.sine)));

    // Physical circumferential wavelengths (meters) for primary spurs, branching secondary chutes, and rocky rills.
    const double primaryAngularScale = std::clamp(0.36 - 0.04 * coneFlankStrength, 0.28, 0.38);
    const double secondaryAngularScale = primaryAngularScale * 0.46;
    const double fineAngularScale = primaryAngularScale * 0.22;

    const double effectiveArcRadiusMeters = safeRadiusMeters * std::max(normalizedRadius, 0.72);
    const double nyquistPrimary =
        evaluateWavelengthNyquistWeight(primaryAngularScale * effectiveArcRadiusMeters, horizontalFilterWidthMeters);
    const double nyquistSecondary =
        evaluateWavelengthNyquistWeight(secondaryAngularScale * effectiveArcRadiusMeters, horizontalFilterWidthMeters);
    const double nyquistFine =
        evaluateWavelengthNyquistWeight(fineAngularScale * effectiveArcRadiusMeters, horizontalFilterWidthMeters);
    if (!(nyquistPrimary > 1.0e-4)) {
        return output;
    }

    // 1. Continuous primary radiating buttresses & deep shadowed V-chutes anchored to the unit rim ring with
    //    slow radial drift so every gully runs unbroken from the scalloped rim down onto the ejecta apron.
    const double slowRadialDrift = 0.16 * std::log1p(outwardProgress * 1.4);
    const core::Vector3Double primaryRingCoordinate =
        core::addVectors(core::scaleVector(craterCenterUnit, 4.0 + slowRadialDrift), warpedRadial);
    const double primarySpur = evaluateSharpRidgedOctave(primaryRingCoordinate, frames[0U], primaryAngularScale, 1.38,
                                                         craterSeed ^ 0x5350555231ULL);
    const double primaryChute = fastMathematics::evaluateFastPower(std::clamp(1.0 - primarySpur, 0.0, 1.0), 1.42);

    // 2. Dendritic branching secondary chutes & fractured blocky hummock steps breaking radial regularity.
    double secondarySpur = 0.50;
    double secondaryChute = 0.0;
    double blockyStepNoise = 0.0;
    if (nyquistSecondary > 1.0e-4) {
        const core::Vector3Double secondaryRingCoordinate =
            core::addVectors(core::scaleVector(craterCenterUnit, 4.0 + 0.38 * std::log1p(outwardProgress * 1.8)),
                             core::addVectors(warpedRadial, core::scaleVector(crossTangent, 0.12 * outwardProgress)));
        secondarySpur = evaluateSharpRidgedOctave(secondaryRingCoordinate, frames[2U], secondaryAngularScale, 1.32,
                                                  craterSeed ^ 0x5350555232ULL);
        secondaryChute = fastMathematics::evaluateFastPower(std::clamp(1.0 - secondarySpur, 0.0, 1.0), 1.40);

        const core::Vector3Double radialStepCoordinate =
            core::addVectors(core::scaleVector(craterCenterUnit, 4.0 + 0.85 * outwardProgress),
                             core::scaleVector(warpedRadial, 1.0 + 0.45 * outwardProgress));
        blockyStepNoise = evaluateSmoothLatticeNoiseSigned(radialStepCoordinate, 0.24, craterSeed ^ 0x48554D4331ULL);
    }

    // 3. Fine rocky escarpment facets & incised landslide rills visible close-up (120 m - 600 m) without spires.
    double fineRillDelta = 0.0;
    if (nyquistFine > 1.0e-4) {
        const core::Vector3Double fineRingCoordinate =
            core::addVectors(core::scaleVector(craterCenterUnit, 4.0 + 0.52 * outwardProgress), warpedRadial);
        const double fineSpur = evaluateSharpRidgedOctave(fineRingCoordinate, frames[4U], fineAngularScale, 1.28,
                                                          craterSeed ^ 0x5350555233ULL);
        fineRillDelta = (fineSpur - 0.50) * nyquistFine;
    }

    const double combinedRidge = std::clamp(
        (0.56 * primarySpur + 0.32 * nyquistSecondary * secondarySpur + 0.12 * (0.5 + fineRillDelta)) * nyquistPrimary,
        0.0, 1.0);
    const double combinedChute =
        std::clamp((0.62 * primaryChute + 0.38 * nyquistSecondary * secondaryChute) * nyquistPrimary, 0.0, 1.0);

    // Outer flank rampart carving: smoothly starts just outside the circular rim crest (r = 1.00 -> 1.15) so the
    // rim crest ALWAYS crowns the edifice cleanly, while deep radial chutes carve 60-76% down into the ejecta apron.
    const double outerCarveRamp = evaluateHermiteSmoothStep(1.00, 1.15, normalizedRadius);
    const double outerFadeOut = 1.0 - evaluateHermiteSmoothStep(1.95, 2.55, normalizedRadius);
    const double outerFlankEnvelope = outerCarveRamp * outerFadeOut;
    const double chuteCarveDepth = (0.58 + 0.18 * coneFlankStrength) * freshFactor;
    const double rawRampartMultiplier = 1.0 + 0.09 * (combinedRidge - 0.45) * freshFactor +
                                        0.08 * nyquistSecondary * blockyStepNoise + 0.07 * fineRillDelta -
                                        chuteCarveDepth * combinedChute;
    output.outerRampartMultiplier = std::lerp(1.0, std::clamp(rawRampartMultiplier, 0.22, 1.09), outerCarveRamp);

    // Subtle continuous headwall scallop notches across r = 1.0 + incised inner wall talus gullies + mild outer
    // chute foot scour (zero discontinuity across r = 1.0, zero spires rising above rim height).
    const double rimNotchEnvelope = evaluateHermiteSmoothStep(0.86, 1.00, normalizedRadius) *
                                    (1.0 - evaluateHermiteSmoothStep(1.00, 1.18, normalizedRadius));
    const double rimNotchMeters =
        rimNotchEnvelope * rimHeightMeters * (0.04 * (combinedRidge - 0.5) - 0.11 * combinedChute) * freshFactor;

    const double innerWallEnvelope = evaluateHermiteSmoothStep(0.52, 0.72, normalizedRadius) *
                                     (1.0 - evaluateHermiteSmoothStep(0.92, 1.00, normalizedRadius));
    const double innerChuteMeters =
        innerWallEnvelope * rimHeightMeters * freshFactor * (0.06 * (combinedRidge - 0.5) - 0.18 * combinedChute);

    const double outerFootScourWindow = evaluateHermiteSmoothStep(1.12, 1.38, normalizedRadius) *
                                        (1.0 - evaluateHermiteSmoothStep(1.75, 2.35, normalizedRadius));
    const double outerScourMeters =
        -outerFootScourWindow * rimHeightMeters * (0.08 + 0.06 * coneFlankStrength) * freshFactor * combinedChute;

    output.additiveElevationMeters = rimNotchMeters + innerChuteMeters + outerScourMeters;

    const double rayRadialWindow = evaluateHermiteSmoothStep(1.02, 1.24, normalizedRadius) *
                                   (1.0 - evaluateHermiteSmoothStep(1.85, 2.50, normalizedRadius));
    const double rayAzimuthMask = evaluateHermiteSmoothStep(0.54, 0.86, combinedRidge);

    output.ridgeCrestMask = std::clamp((0.90 * outerFlankEnvelope + 0.40 * innerWallEnvelope) *
                                           evaluateHermiteSmoothStep(0.46, 0.82, combinedRidge),
                                       0.0, 1.0);
    output.chuteIncisionMask = std::clamp((0.86 * outerFlankEnvelope + 0.92 * innerWallEnvelope) *
                                              evaluateHermiteSmoothStep(0.28, 0.72, combinedChute),
                                          0.0, 1.0);
    output.ejectaRayBrightness = std::clamp(rayRadialWindow * rayAzimuthMask * freshFactor * freshFactor, 0.0, 1.0);
    return output;
}

// Concentric rotational slump terraces along complex/transitional crater inner walls (Melosh 1989 Ch. 8).
inline void evaluateBolideInnerSlumpTerraces(double wallProgress, const core::Vector3Double& craterCenterUnit,
                                             const core::Vector3Double& radialTangentUnit,
                                             double nominalRimRadiusMeters, double craterAgeFraction,
                                             std::uint64_t craterSeed, double horizontalFilterWidthMeters,
                                             double& terracedWallOut, double& terraceBenchMaskOut) noexcept {
    const double clampedProgress = std::clamp(wallProgress, 0.0, 1.0);
    const double complexStrength = evaluateHermiteSmoothStep(190.0, 620.0, nominalRimRadiusMeters) *
                                   (1.0 - 0.35 * sanitizeClampedUnitDouble(craterAgeFraction));
    const double terraceCount = std::lerp(2.0, 3.6, evaluateHermiteSmoothStep(240.0, 1'300.0, nominalRimRadiusMeters));
    const double terraceWidthMeters = (0.42 * nominalRimRadiusMeters) / std::max(terraceCount, 1.0);
    const double nyquistTerrace = evaluateWavelengthNyquistWeight(terraceWidthMeters, horizontalFilterWidthMeters);
    const double activeStrength = complexStrength * nyquistTerrace;

    if (!(activeStrength > 1.0e-4)) {
        terracedWallOut = fastMathematics::evaluateFastPower(clampedProgress, 1.38);
        terraceBenchMaskOut = 0.0;
        return;
    }

    const core::Vector3Double azimuthProbe =
        core::addVectors(core::scaleVector(craterCenterUnit, 4.0), core::scaleVector(radialTangentUnit, 1.4));
    const double azimuthPhaseShift =
        0.52 * evaluateSmoothLatticeNoiseSigned(azimuthProbe, 0.45, craterSeed ^ 0x5445525231ULL);
    const double blockPresence =
        0.58 + 0.42 * evaluateSmoothLatticeNoiseSigned(azimuthProbe, 0.32, craterSeed ^ 0x5445525232ULL);

    const double baseCurve = fastMathematics::evaluateFastPower(clampedProgress, 1.34);
    const double scaledStep = clampedProgress * terraceCount + azimuthPhaseShift;
    const double stepIndex = std::floor(scaledStep);
    const double stepFraction = scaledStep - stepIndex;
    const double smoothStepCurve =
        (stepIndex + evaluateHermiteSmoothStep(0.32, 0.90, stepFraction) - azimuthPhaseShift) / terraceCount;
    const double endPinch = evaluateHermiteSmoothStep(0.08, 0.24, clampedProgress) *
                            (1.0 - evaluateHermiteSmoothStep(0.84, 0.96, clampedProgress));
    const double effectiveBlend = std::clamp(0.56 * activeStrength * blockPresence * endPinch, 0.0, 0.68);

    terracedWallOut = std::clamp(std::lerp(baseCurve, std::clamp(smoothStepCurve, 0.0, 1.0), effectiveBlend), 0.0, 1.0);
    const double benchCenter = 1.0 - evaluateHermiteSmoothStep(0.28, 0.60, std::abs(stepFraction - 0.32));
    terraceBenchMaskOut = std::clamp(benchCenter * effectiveBlend * 1.4, 0.0, 1.0);
}

} // namespace derivean::engine::terrainArchetypes::detail
