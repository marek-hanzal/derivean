#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactSlumps.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

struct BolideImpactPointSample {
    double reliefMeters = 0.0;
    double rimScarpMask = 0.0;
    double centralUpliftMask = 0.0;
    double craterFloorMask = 0.0;
    double radialRidgeCrestMask = 0.0;
    double slumpChuteTalusMask = 0.0;
    double terraceBenchMask = 0.0;
    double freshEjectaRayMask = 0.0;
    double rimReferenceElevationOffsetMeters = 0.0;
};

struct BolideCraterTierSpecification {
    double cellScaleMeters = 5'400.0;
    double minimumRimRadiusMeters = 700.0;
    double maximumRimRadiusMeters = 1'450.0;
    double occupancyProbability = 0.64;
    double radiusPowerExponent = 1.35;
    double influenceMultiplier = 2.55;
    double depthToDiameterScale = 0.145;
    double rimToDiameterScale = 0.056;
    double complexTransitionRadiusMeters = 420.0;
    double maximumConeFlankStrength = 0.90;
    double nyquistAnchorWavelengthMeters = 0.0;
    std::uint64_t seedSalt = 0U;
    bool enableSlumpGullies = true;
    bool enableTerracesAndPeak = true;
    bool flattenCavityAgainstParentBase = true;
};

// Five hierarchical spatial scales (Pike 1977; Melosh 1989; Howard 2007; docs/credits.md):
// Tier 0: Giant terraced complex basins (1.4-2.9 km) with monotonically sloping radially-gullied ejecta aprons.
// Tier 1: Transitional & cone-flank craters (420-1,040 m) with deep radial debris chutes overprinting rims & plains.
// Tier 2: Intermediate crisp bowls (140-380 m) punching cleanly through ridges, ejecta lobes, and inter-crater plains.
// Tier 3-4: Varied sparse-to-clustered small fresh saturation bowls (22-122 m, Nyquist-gated).
inline constexpr std::array<BolideCraterTierSpecification, 5U> bolideCraterTierSpecifications{{
    {5'400.0, 700.0, 1'450.0, 0.64, 1.35, 2.55, 0.148, 0.056, 420.0, 0.85, 0.0, 0x424F4C5449455230ULL, true, true,
     true},
    {2'350.0, 210.0, 520.0, 0.56, 1.65, 2.45, 0.165, 0.064, 260.0, 1.00, 240.0, 0x424F4C5449455231ULL, true, true,
     false},
    {880.0, 70.0, 190.0, 0.50, 1.85, 2.20, 0.175, 0.048, 240.0, 0.25, 95.0, 0x424F4C5449455232ULL, true, false, false},
    {320.0, 23.0, 61.0, 0.36, 2.15, 2.15, 0.180, 0.042, 300.0, 0.0, 44.0, 0x424F4C5449455233ULL, false, false, false},
    {140.0, 11.0, 27.0, 0.30, 2.20, 2.05, 0.175, 0.036, 300.0, 0.0, 20.0, 0x424F4C5449455234ULL, false, false, false},
}};

struct OverlappingBolideCraterRecord {
    core::Vector3Double centerUnit{};
    core::Vector3Double radialTangentUnit{};
    double radialDistanceMeters = 0.0;
    double nominalRimRadiusMeters = 0.0;
    double craterAgeFraction = 0.0;
    double coneFlankStrength = 0.0;
    std::uint64_t craterSeed = 0U;
};

// Composites one crater's cavity, central peak, terraces, upturned rim, and bounded-below-rim dendritic radial slumps
// in oldest-to-youngest order. Cavity flattening relaxes pre-existing relief toward localCenterBaseMeters (never global
// 0 m!), so small and intermediate craters sit 100% flush inside deep basins AND across dissected ejecta aprons.
inline void compositeSingleBolideCrater(const OverlappingBolideCraterRecord& record,
                                        const BolideCraterTierSpecification& tier, double vigor, double tierNyquist,
                                        double horizontalFilterWidthMeters, double localCenterBaseMeters,
                                        const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames,
                                        BolideImpactPointSample& stateInOut) noexcept {
    const double warpFactor = tier.enableSlumpGullies
                                  ? evaluateBolideRimRadiusWarpFactor(record.centerUnit, record.radialTangentUnit,
                                                                      record.nominalRimRadiusMeters,
                                                                      record.craterAgeFraction, record.craterSeed)
                                  : 1.0;
    const double effectiveRimRadiusMeters = record.nominalRimRadiusMeters * warpFactor;
    const double normalizedRadius = record.radialDistanceMeters / std::max(effectiveRimRadiusMeters, 1.0);
    if (normalizedRadius >= tier.influenceMultiplier) {
        return;
    }

    const double diameterMeters = 2.0 * record.nominalRimRadiusMeters;
    const double freshnessFactor = 1.0 - 0.38 * record.craterAgeFraction;
    const double rimHeightMeters =
        diameterMeters * tier.rimToDiameterScale * (0.86 + 0.64 * record.coneFlankStrength) * freshnessFactor * vigor;
    const double excavationDepthMeters =
        diameterMeters * tier.depthToDiameterScale * (1.0 - 0.22 * record.craterAgeFraction) * vigor;
    const double complexFactor =
        tier.enableTerracesAndPeak
            ? evaluateHermiteSmoothStep(tier.complexTransitionRadiusMeters * 0.72,
                                        tier.complexTransitionRadiusMeters * 1.95, record.nominalRimRadiusMeters)
            : 0.0;
    const double floorRadiusFraction = std::lerp(0.18, 0.56, complexFactor);

    BolideRadialSlumpSample slump{};
    if (tier.enableSlumpGullies) {
        slump = evaluateBolideRadialSlumpField(record.centerUnit, record.radialTangentUnit, normalizedRadius,
                                               record.nominalRimRadiusMeters, rimHeightMeters, record.craterAgeFraction,
                                               record.coneFlankStrength, horizontalFilterWidthMeters, record.craterSeed,
                                               frames);
    }

    double profileOffsetMeters = 0.0;
    double localRimScarpMask = 0.0;
    double localCentralPeakMask = 0.0;
    double localFloorMask = 0.0;
    double localTerraceBenchMask = 0.0;
    double cavityResetMask = 0.0;

    if (normalizedRadius < 1.0) {
        cavityResetMask = 1.0 - evaluateHermiteSmoothStep(0.76, 0.99, normalizedRadius);
        if (normalizedRadius <= floorRadiusFraction) {
            const double floorFraction = normalizedRadius / std::max(floorRadiusFraction, 1.0e-4);
            const double concaveFloorDip = -excavationDepthMeters * (1.0 - 0.08 * floorFraction * floorFraction);
            double centralUpliftMeters = 0.0;
            if (complexFactor > 0.08) {
                const double peakRadiusFraction = std::lerp(0.17, 0.24, complexFactor);
                const double peakNormalized = normalizedRadius / peakRadiusFraction;
                if (peakNormalized < 1.0) {
                    const double spireCore = std::pow(1.0 - peakNormalized * peakNormalized, 1.55);
                    const core::Vector3Double peakCoordinate =
                        core::addVectors(core::scaleVector(record.centerUnit, 6.0),
                                         core::scaleVector(record.radialTangentUnit, 1.4 * peakNormalized));
                    const double cragModulation =
                        0.76 + 0.44 * evaluateSharpRidgedOctave(peakCoordinate, frames[3U], 0.52, 1.45,
                                                                record.craterSeed ^ 0x5045414B31ULL);
                    const double peakHeightMeters =
                        excavationDepthMeters * (0.30 + 0.18 * complexFactor) * freshnessFactor;
                    centralUpliftMeters = peakHeightMeters * spireCore * cragModulation;
                    localCentralPeakMask = evaluateHermiteSmoothStep(0.20, 0.65, spireCore * cragModulation);
                }
            }
            profileOffsetMeters = concaveFloorDip + centralUpliftMeters;
            localFloorMask = (1.0 - localCentralPeakMask) * (1.0 - evaluateHermiteSmoothStep(0.78, 1.0, floorFraction));
        } else {
            const double wallProgress =
                (normalizedRadius - floorRadiusFraction) / std::max(1.0 - floorRadiusFraction, 1.0e-4);
            double terracedCurve = 0.0;
            if (tier.enableTerracesAndPeak) {
                evaluateBolideInnerSlumpTerraces(wallProgress, record.centerUnit, record.radialTangentUnit,
                                                 record.nominalRimRadiusMeters, record.craterAgeFraction,
                                                 record.craterSeed, horizontalFilterWidthMeters, terracedCurve,
                                                 localTerraceBenchMask);
            } else {
                terracedCurve = std::pow(wallProgress, 1.62);
            }
            profileOffsetMeters = std::lerp(-excavationDepthMeters * 0.92, rimHeightMeters, terracedCurve);
            localRimScarpMask = evaluateHermiteSmoothStep(0.08, 0.34, wallProgress) *
                                (1.0 - 0.55 * localTerraceBenchMask) * freshnessFactor;
        }
    } else {
        const double lobeReach = tier.enableSlumpGullies
                                     ? evaluateBolideEjectaLobeReachFactor(record.centerUnit, record.radialTangentUnit,
                                                                           record.coneFlankStrength, record.craterSeed)
                                     : 1.0;
        const double effectiveOuterRadius = 1.0 + (normalizedRadius - 1.0) / lobeReach;
        const double ejectaExponent = std::lerp(2.60, 1.50, record.coneFlankStrength);
        const double outerDecay = std::pow(effectiveOuterRadius, -ejectaExponent);
        const double boundaryWindow = 1.0 - evaluateHermiteSmoothStep(tier.influenceMultiplier * 0.72,
                                                                      tier.influenceMultiplier, normalizedRadius);
        profileOffsetMeters = rimHeightMeters * outerDecay * boundaryWindow * slump.outerRampartMultiplier;
        localRimScarpMask = (1.0 - evaluateHermiteSmoothStep(1.0, 1.14, normalizedRadius)) * 0.85 * freshnessFactor;
    }

    const double outerTailFade =
        1.0 - evaluateHermiteSmoothStep(tier.influenceMultiplier * 0.82, tier.influenceMultiplier, normalizedRadius);
    const double effectiveContribution = tierNyquist * outerTailFade;
    const double totalDeltaMeters = (profileOffsetMeters + slump.additiveElevationMeters) * effectiveContribution;

    const double cavityAttenuation = tier.flattenCavityAgainstParentBase
                                         ? std::clamp(cavityResetMask * 0.78 * effectiveContribution, 0.0, 0.80)
                                         : 0.0;
    const double ejectaSoftening = tier.flattenCavityAgainstParentBase
                                       ? (1.0 - evaluateHermiteSmoothStep(0.96, 1.32, normalizedRadius)) *
                                             evaluateHermiteSmoothStep(0.88, 1.02, normalizedRadius) * 0.22 *
                                             effectiveContribution
                                       : 0.0;
    const double keepPreExisting = 1.0 - std::max(cavityAttenuation, ejectaSoftening);
    const double relativePreExistingMeters = stateInOut.reliefMeters - localCenterBaseMeters;

    stateInOut.reliefMeters = localCenterBaseMeters + relativePreExistingMeters * keepPreExisting + totalDeltaMeters;
    stateInOut.craterFloorMask = std::clamp(stateInOut.craterFloorMask * (1.0 - 0.72 * cavityAttenuation) +
                                                localFloorMask * effectiveContribution,
                                            0.0, 1.0);
    stateInOut.rimScarpMask =
        std::max(stateInOut.rimScarpMask * keepPreExisting, localRimScarpMask * effectiveContribution);
    stateInOut.centralUpliftMask =
        std::max(stateInOut.centralUpliftMask * keepPreExisting, localCentralPeakMask * effectiveContribution);
    stateInOut.radialRidgeCrestMask =
        std::max(stateInOut.radialRidgeCrestMask * keepPreExisting, slump.ridgeCrestMask * effectiveContribution);
    stateInOut.slumpChuteTalusMask =
        std::max(stateInOut.slumpChuteTalusMask * keepPreExisting,
                 std::max(slump.chuteIncisionMask, 0.70 * localTerraceBenchMask) * effectiveContribution);
    stateInOut.terraceBenchMask =
        std::max(stateInOut.terraceBenchMask * keepPreExisting, localTerraceBenchMask * effectiveContribution);
    stateInOut.freshEjectaRayMask = std::max(stateInOut.freshEjectaRayMask * (1.0 - 0.50 * cavityAttenuation),
                                             slump.ejectaRayBrightness * effectiveContribution);
    if (localRimScarpMask > 0.25 || localCentralPeakMask > 0.25) {
        stateInOut.rimReferenceElevationOffsetMeters =
            std::max(stateInOut.rimReferenceElevationOffsetMeters, stateInOut.reliefMeters + 0.35 * rimHeightMeters);
    }
}

} // namespace derivean::engine::terrainArchetypes::detail
