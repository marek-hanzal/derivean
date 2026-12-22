#include "crustal-impacts/fn/CraterAftermathInternal.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/EvaluatePolarAftermathFeatures.hpp"
#include "crustal-impacts/schema/PolarAftermathLayerRequest.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::crustalImpacts::detail {

void accumulateCraterAftermathPerturbations(const PreparedObliqueCraterGeometry& geometry,
                                            const CraterAftermathState& state, double warpedRadius, double cosineAngle,
                                            double sineAngle, double rawBaseHeight, double safePositiveScale,
                                            double scaledEffectiveRim, double warpOuterLimit, bool elevationOnly,
                                            AzimuthalHarmonicBasis& harmonicsInOut, bool& harmonicsExtendedInOut,
                                            double& aftermathPerturbationMetersInOut,
                                            CraterProfileEvaluation& profileInOut) noexcept {
    const auto ensureExtendedHarmonics = [&]() noexcept {
        if (!harmonicsExtendedInOut) {
            extendAzimuthalHarmonicBasisToThirteen(harmonicsInOut);
            harmonicsExtendedInOut = true;
        }
    };
    const auto mode = [&](std::size_t order, std::uint64_t bits) noexcept {
        return evaluatePhaseShiftedHarmonic(harmonicsInOut.cosines[order], harmonicsInOut.sines[order], bits);
    };

    const double reliefExposure = state.reliefExposureFraction;
    const std::uint64_t seedSecondary = state.secondaryAftermathSeed;
    const std::uint64_t seedTertiary = state.tertiaryAftermathSeed;

    // 2. Zero-net-volume perturbations on the unburied crater in (v, theta) space, weighted by radialPullbackJacobian
    //    so their physical (u, theta) area integral vanishes identically while flat complex floors stay undistorted.
    if (warpedRadius > 0.74 && warpedRadius < 1.36 && reliefExposure > 0.0) {
        const double rimBell = warpedRadius < 1.0 ? evaluateQuinticSmoothstep(0.74, 1.0, warpedRadius)
                                                  : evaluateQuinticTaper((warpedRadius - 1.0) * (1.0 / 0.36));
        const double rimCrestHarmonic = 0.075 * mode(2U, seedSecondary) + 0.068 * mode(3U, seedSecondary >> 5U) +
                                        0.064 * mode(4U, seedSecondary >> 10U) +
                                        0.052 * mode(5U, seedSecondary >> 15U) +
                                        0.040 * mode(6U, seedSecondary >> 20U) + 0.028 * mode(7U, seedSecondary >> 25U);
        aftermathPerturbationMetersInOut += scaledEffectiveRim * rimBell * reliefExposure * rimCrestHarmonic;
    }

    if (warpedRadius > 0.05 && warpedRadius < 0.98 && reliefExposure > 0.0) {
        // Place wall slump chutes strictly on the sloped inner wall (shifting outward past Pike's flat complex floor).
        const double wallStart = 0.20 + 0.34 * state.complexityBlendFraction;
        const double wallPeak = wallStart + 0.24;
        const double wallBell = evaluateQuinticSmoothstep(wallStart, wallPeak, warpedRadius) *
                                (1.0 - evaluateQuinticSmoothstep(0.84, 0.98, warpedRadius));
        if (wallBell > 0.0) {
            ensureExtendedHarmonics();
            const double chuteHarmonic = 0.35 * mode(5U, seedSecondary >> 30U) + 0.28 * mode(7U, seedSecondary >> 35U) +
                                         0.20 * mode(9U, seedSecondary >> 40U) +
                                         0.12 * mode(11U, seedSecondary >> 45U) +
                                         0.08 * mode(13U, seedSecondary >> 48U);
            aftermathPerturbationMetersInOut +=
                0.072 * state.totalReliefMeters * wallBell * reliefExposure * chuteHarmonic;
        }
        if (warpedRadius < 0.58) {
            const double floorBell =
                evaluateQuinticSmoothstep(0.05, 0.20, warpedRadius) * evaluateQuinticTaper(warpedRadius * (1.0 / 0.58));
            // Exact arithmetic progression 9, 13, 17 (step 4): replaces 3 libm sin calls with 2 sine/cosine pairs.
            const double angleFour = 4.0 * warpedRadius;
            const double angleNine = 9.0 * warpedRadius;
            const double sineFour = std::sin(angleFour);
            const double cosineFour = std::cos(angleFour);
            const double sineNine = std::sin(angleNine);
            const double cosineNine = std::cos(angleNine);
            const double sineThirteen = sineNine * cosineFour + cosineNine * sineFour;
            const double cosineThirteen = cosineNine * cosineFour - sineNine * sineFour;
            const double sineSeventeen = sineThirteen * cosineFour + cosineThirteen * sineFour;
            const double floorWave = 0.50 * sineNine * mode(2U, seedSecondary >> 50U) +
                                     0.32 * sineThirteen * mode(3U, seedSecondary >> 55U) +
                                     0.18 * sineSeventeen * mode(5U, seedTertiary >> 5U);
            aftermathPerturbationMetersInOut +=
                0.045 * state.effectiveExcavationMeters * floorBell * reliefExposure * floorWave;
        }
    }

    // 3. Melosh (1989) Ch. 6 zero-mean radial ejecta ridges, bright pulverized rays, and proximal ejecta hummocks.
    if (warpedRadius > 0.88) {
        ensureExtendedHarmonics();
        const double rayHarmonic = evaluateEjectaRayHarmonicFromBasis(harmonicsInOut, seedTertiary);
        const double basePositiveEjecta = std::max(0.0, rawBaseHeight) * safePositiveScale;
        const double apronOuterLimit = warpOuterLimit;
        const double apronEnvelope =
            evaluateQuinticSmoothstep(0.96, 1.14, warpedRadius) *
            evaluateQuinticTaper(std::clamp((warpedRadius - 1.14) / std::max(apronOuterLimit - 1.14, 0.25), 0.0, 1.0));
        if (apronEnvelope > 0.0 && reliefExposure > 0.0) {
            const double ejectaRidgeFactor = apronEnvelope * 0.96 * reliefExposure * rayHarmonic;
            // Exact arithmetic progression 15, 24, 33 (step 9 from 3*v): replaces 3 libm sin calls with 1 sine/cosine.
            const double angleThree = 3.0 * warpedRadius;
            const double sineThree = std::sin(angleThree);
            const double cosineThree = std::cos(angleThree);
            const double sineSix = 2.0 * sineThree * cosineThree;
            const double cosineSix = cosineThree * cosineThree - sineThree * sineThree;
            const double sineNine = sineSix * cosineThree + cosineSix * sineThree;
            const double cosineNine = cosineSix * cosineThree - sineSix * sineThree;
            const double sineFifteen = sineNine * cosineSix + cosineNine * sineSix;
            const double cosineFifteen = cosineNine * cosineSix - sineNine * sineSix;
            const double sineTwentyFour = sineFifteen * cosineNine + cosineFifteen * sineNine;
            const double cosineTwentyFour = cosineFifteen * cosineNine - sineFifteen * sineNine;
            const double sineThirtyThree = sineTwentyFour * cosineNine + cosineTwentyFour * sineNine;
            const double cosineThirtyThree = cosineTwentyFour * cosineNine - sineTwentyFour * sineNine;
            constexpr double cosinePhaseFirst = 0.4535961214255773;   // cos(1.1)
            constexpr double sinePhaseFirst = 0.8912073600614354;     // sin(1.1)
            constexpr double cosinePhaseSecond = -0.7373937155412454; // cos(2.4)
            constexpr double sinePhaseSecond = 0.6754631805511510;    // sin(2.4)
            constexpr double cosinePhaseThird = 0.7648421872844885;   // cos(0.7)
            constexpr double sinePhaseThird = 0.6442176872376910;     // sin(0.7)
            const double sineHummockFirst = sineFifteen * cosinePhaseFirst + cosineFifteen * sinePhaseFirst;
            const double sineHummockSecond = sineTwentyFour * cosinePhaseSecond + cosineTwentyFour * sinePhaseSecond;
            const double sineHummockThird = sineThirtyThree * cosinePhaseThird + cosineThirtyThree * sinePhaseThird;
            const double hummockWave = 0.48 * sineHummockFirst * mode(4U, seedTertiary >> 35U) +
                                       0.32 * sineHummockSecond * mode(7U, seedTertiary >> 40U) +
                                       0.20 * sineHummockThird * mode(10U, seedTertiary >> 45U);
            const double debrisHummockScale =
                0.55 * basePositiveEjecta +
                0.11 * scaledEffectiveRim * std::exp(-1.15 * std::max(warpedRadius - 1.0, 0.0));
            aftermathPerturbationMetersInOut += basePositiveEjecta * ejectaRidgeFactor +
                                                debrisHummockScale * reliefExposure * apronEnvelope * hummockWave;
            if (!elevationOnly) {
                profileInOut.ejectaThicknessMeters =
                    std::max(0.0, profileInOut.ejectaThicknessMeters * (1.0 + ejectaRidgeFactor));
            }
        }

        if (!elevationOnly && state.opticalFreshnessFraction > 0.0) {
            const double positiveRayStrength = std::clamp((rayHarmonic + 0.14) * (1.0 / 0.72), 0.0, 1.0);
            const double rayOuterEnd = 0.96 * geometry.outerMultiple;
            const double rayEnvelope =
                evaluateQuinticSmoothstep(0.88, 1.04, warpedRadius) *
                evaluateQuinticTaper(std::clamp((warpedRadius - 1.04) / std::max(rayOuterEnd - 1.04, 0.25), 0.0, 1.0));
            double obliqueRayModulation = 1.0;
            if (geometry.isOblique) {
                obliqueRayModulation =
                    std::clamp(1.0 + geometry.harmonics.dipoleCoefficient * cosineAngle -
                                   geometry.harmonics.quadrupoleCoefficient * harmonicsInOut.cosines[2U],
                               0.05, 1.85);
            }
            const double squareRootRay = std::sqrt(positiveRayStrength);
            const double fourthRootRay = std::sqrt(squareRootRay);
            const double rayPower = positiveRayStrength * squareRootRay * fourthRootRay;
            profileInOut.ejectaRayIntensity = std::clamp(state.opticalFreshnessFraction * rayEnvelope *
                                                             obliqueRayModulation * (0.22 + 0.78 * rayPower),
                                                         0.0, 1.0);
        }
    }

    // 4. Bart & Melosh (2007, 2010) strewn angular boulders + Melosh (1989) Ch. 6 cell-constant outer secondary pits.
    const double secondaryOuterLimit = 0.95 * geometry.outerMultiple;
    const double maximumPolarRadius = std::max(2.58, secondaryOuterLimit);
    if (reliefExposure > 0.0 && ((warpedRadius >= 0.16 && warpedRadius < 0.72) ||
                                 (warpedRadius >= 0.88 && warpedRadius < maximumPolarRadius))) {
        constexpr double twoPi = 2.0 * std::numbers::pi;
        constexpr double inverseTwoPi = 1.0 / twoPi;
        const double azimuthRadians = std::atan2(sineAngle, cosineAngle);
        const double wrappedAzimuth = azimuthRadians < 0.0 ? (azimuthRadians + twoPi) : azimuthRadians;
        const double normalizedAzimuthUnit = wrappedAzimuth * inverseTwoPi;
        const double maximumBoulderDiameterMeters =
            geometry.maximumBoulderDiameterMeters > 0.0
                ? geometry.maximumBoulderDiameterMeters
                : std::min(ejectedBoulderMaximumDiameterCoefficient *
                               std::pow(2.0 * geometry.rimRadiusMeters, 2.0 / 3.0),
                           ejectedBoulderMaximumRimRadiusFraction * geometry.rimRadiusMeters);

        PolarAftermathLayerRequest layerRequest{
            .craterSeed = state.craterAftermathSeed,
            .raySeed = seedTertiary,
            .normalizedRadius = warpedRadius,
            .azimuthRadians = azimuthRadians,
            .normalizedAzimuthUnit = normalizedAzimuthUnit,
            .rimRadiusMeters = geometry.rimRadiusMeters,
            .inverseRimRadiusMeters = geometry.inverseRimRadiusMeters > 0.0 ? geometry.inverseRimRadiusMeters
                                                                            : (1.0 / geometry.rimRadiusMeters),
            .effectiveRimMeters = scaledEffectiveRim > 0.0 ? scaledEffectiveRim : state.effectiveRimMeters,
            .reliefExposure = reliefExposure,
            .maximumBoulderDiameterMeters = maximumBoulderDiameterMeters,
        };
        const auto accumulateLayer = [&](const PolarAftermathLayerContribution& layer) noexcept {
            aftermathPerturbationMetersInOut += layer.elevationDeltaMeters;
            if (!elevationOnly) {
                profileInOut.boulderCoverage = std::max(profileInOut.boulderCoverage, layer.boulderCoverage);
                profileInOut.brecciaDamageBoost = std::max(profileInOut.brecciaDamageBoost, layer.brecciaBoost);
            }
        };

        if (warpedRadius >= 0.16 && warpedRadius < 0.72) {
            static const auto floorBoulderTable = buildPolarAftermathLayerTable<3U>(0.16, 0.72, 0.52, 0.42);
            layerRequest.layerSalt = 0x243F6A8885A308D3ULL;
            layerRequest.minimumNormalizedRadius = 0.16;
            layerRequest.maximumNormalizedRadius = 0.72;
            layerRequest.sizeScale = 0.68;
            layerRequest.isSecondaryPit = false;
            accumulateLayer(evaluatePolarAftermathLayerWithTable(layerRequest, floorBoulderTable));
        }
        if (warpedRadius >= 0.90 && warpedRadius < 2.58) {
            static const auto coarseBoulderTable = buildPolarAftermathLayerTable<6U>(0.90, 2.58, 0.78, 0.26);
            layerRequest.layerSalt = 0x13198A2E03707344ULL;
            layerRequest.minimumNormalizedRadius = 0.90;
            layerRequest.maximumNormalizedRadius = 2.58;
            layerRequest.sizeScale = 1.0;
            layerRequest.isSecondaryPit = false;
            accumulateLayer(evaluatePolarAftermathLayerWithTable(layerRequest, coarseBoulderTable));
        }
        if (warpedRadius >= 0.88 && warpedRadius < 2.24) {
            static const auto mediumBoulderTable = buildPolarAftermathLayerTable<10U>(0.88, 2.24, 0.68, 0.24);
            layerRequest.layerSalt = 0xA4093822299F31D0ULL;
            layerRequest.minimumNormalizedRadius = 0.88;
            layerRequest.maximumNormalizedRadius = 2.24;
            layerRequest.sizeScale = 0.62;
            layerRequest.isSecondaryPit = false;
            accumulateLayer(evaluatePolarAftermathLayerWithTable(layerRequest, mediumBoulderTable));
        }
        if (warpedRadius >= 1.32 && warpedRadius < secondaryOuterLimit) {
            layerRequest.layerSalt = 0x082EFA98EC4E6C89ULL;
            layerRequest.minimumNormalizedRadius = 1.32;
            layerRequest.maximumNormalizedRadius = secondaryOuterLimit;
            layerRequest.radialRingCount = 5U;
            layerRequest.innerOccupancy = 0.58;
            layerRequest.outerOccupancy = 0.30;
            layerRequest.sizeScale = 1.0;
            layerRequest.isSecondaryPit = true;
            if (geometry.outerMultiple == simpleEjectaOuterRadiusMultiple) {
                static const auto simpleSecondaryPitTable =
                    buildPolarAftermathLayerTable<5U>(1.32, 0.95 * simpleEjectaOuterRadiusMultiple, 0.58, 0.30);
                accumulateLayer(evaluatePolarAftermathLayerWithTable(layerRequest, simpleSecondaryPitTable));
            } else {
                accumulateLayer(evaluatePolarAftermathLayer(layerRequest));
            }
        }
    }
}

} // namespace derivean::simulation::crustalImpacts::detail
