#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalFastWaveMath.hpp"
#include "terrain-archetypes/fn/InternalOrogenicGullyWavelet.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct OrogenicErosionGullySample {
    double reliefDeltaMeters = 0.0;
    double couloirConcavity = 0.0;
    double buttressExposure = 0.0;
    double structuralBenchMask = 0.0;
    double screeChuteFactor = 0.0;
};

// Multi-scale recursive dendritic alpine gullies, steep couloirs, protruding angular rock buttresses, warped structural
// rock ledges, and couloir-mouth scree chutes driven strictly by the analytical macro massif slope gradient.
[[nodiscard]] inline OrogenicErosionGullySample evaluateOrogenicErosionGullies(
    const core::Vector3Double& unitDirection, const core::Vector3Double& sphereSurfaceMeters,
    const core::Vector3Double& warpedSurfaceMeters, const core::Vector3Double& macroTangentGradient,
    double massifSkeleton, double heightAboveTroughMeters, double vigor, double horizontalFilterWidthMeters,
    const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames, std::uint64_t planetSeed) noexcept {
    constexpr double minimumOctaveNyquistWeight = 1.0e-3;
    const double nyquistPrimaryCouloir =
        1.0 -
        evaluateHermiteSmoothStep(0.42 * 320.0, 0.90 * 320.0, sanitizeNonNegativeDouble(horizontalFilterWidthMeters));
    if (!(nyquistPrimaryCouloir > minimumOctaveNyquistWeight)) {
        return {};
    }
    const double slopeMagnitude = core::computeVectorLength(macroTangentGradient);
    const double flankSlopeGate = evaluateHermiteSmoothStep(0.18, 0.58, slopeMagnitude);
    if (!(flankSlopeGate > 1.0e-4)) {
        return {};
    }
    const core::Vector3Double uphillPrimary = core::scaleVector(macroTangentGradient, 1.0 / slopeMagnitude);
    const core::Vector3Double contourPrimary =
        sanitizeUnitDirectionVector(core::computeCrossProduct(unitDirection, uphillPrimary));

    const double summitCrestRetention = 1.0 - 0.65 * evaluateHermiteSmoothStep(0.76, 0.96, massifSkeleton);
    const double upperFlankMask = evaluateHermiteSmoothStep(65.0, 260.0, heightAboveTroughMeters);
    const double lowerFanWindow = evaluateHermiteSmoothStep(18.0, 115.0, heightAboveTroughMeters) *
                                  (1.0 - evaluateHermiteSmoothStep(210.0, 420.0, heightAboveTroughMeters));

    const double nyquistSecondaryGully = evaluateWavelengthNyquistWeight(110.0, horizontalFilterWidthMeters);
    const double nyquistFineFlute = evaluateWavelengthNyquistWeight(48.0, horizontalFilterWidthMeters);
    const bool evaluateSecondary = nyquistSecondaryGully > minimumOctaveNyquistWeight;
    const bool evaluateTertiary = nyquistFineFlute > minimumOctaveNyquistWeight;

    const OrogenicWaveletOctaveSample tierOne =
        evaluateSecondary
            ? evaluateFallLineGullyWaveletOctave<true>(sphereSurfaceMeters, contourPrimary, uphillPrimary, 400.0, 1.65,
                                                       planetSeed ^ 0x47554C4C5931ULL)
            : evaluateFallLineGullyWaveletOctave<false>(sphereSurfaceMeters, contourPrimary, uphillPrimary, 400.0, 1.65,
                                                        planetSeed ^ 0x47554C4C5931ULL);

    OrogenicWaveletOctaveSample tierTwo{};
    OrogenicWaveletOctaveSample tierThree{};
    if (evaluateSecondary) {
        const core::Vector3Double branchGradientOne = core::addVectors(
            macroTangentGradient, core::scaleVector(contourPrimary, 26.0 * vigor * tierOne.crossSlopeGradientPerMeter));
        const core::Vector3Double uphillSecondary = sanitizeUnitDirectionVector(core::subtractVectors(
            branchGradientOne,
            core::scaleVector(unitDirection, core::computeDotProduct(branchGradientOne, unitDirection))));
        const core::Vector3Double contourSecondary =
            sanitizeUnitDirectionVector(core::computeCrossProduct(unitDirection, uphillSecondary));
        tierTwo =
            evaluateTertiary
                ? evaluateFallLineGullyWaveletOctave<true>(sphereSurfaceMeters, contourSecondary, uphillSecondary,
                                                           195.0, 1.75, planetSeed ^ 0x47554C4C5932ULL)
                : evaluateFallLineGullyWaveletOctave<false>(sphereSurfaceMeters, contourSecondary, uphillSecondary,
                                                            195.0, 1.75, planetSeed ^ 0x47554C4C5932ULL);
        if (evaluateTertiary) {
            const core::Vector3Double branchGradientTwo = core::addVectors(
                branchGradientOne, core::scaleVector(contourSecondary, 12.0 * vigor * nyquistSecondaryGully *
                                                                           tierTwo.crossSlopeGradientPerMeter));
            const core::Vector3Double uphillTertiary = sanitizeUnitDirectionVector(core::subtractVectors(
                branchGradientTwo,
                core::scaleVector(unitDirection, core::computeDotProduct(branchGradientTwo, unitDirection))));
            const core::Vector3Double contourTertiary =
                sanitizeUnitDirectionVector(core::computeCrossProduct(unitDirection, uphillTertiary));
            tierThree = evaluateFallLineGullyWaveletOctave<false>(sphereSurfaceMeters, contourTertiary, uphillTertiary,
                                                                  92.0, 1.85, planetSeed ^ 0x47554C4C5933ULL);
        }
    }

    const double combinedGullyWave = 0.60 * nyquistPrimaryCouloir * tierOne.signedWave +
                                     (evaluateSecondary ? (0.27 * nyquistSecondaryGully * tierTwo.signedWave) : 0.0) +
                                     (evaluateTertiary ? (0.13 * nyquistFineFlute * tierThree.signedWave) : 0.0);
    const double couloirConcavity =
        std::clamp(flankSlopeGate * evaluateHermiteSmoothStep(0.02, 0.70, -combinedGullyWave), 0.0, 1.0);
    const double buttressExposure =
        std::clamp(flankSlopeGate * evaluateHermiteSmoothStep(0.08, 0.76, combinedGullyWave), 0.0, 1.0);

    // Strictly zero-mean, bounded flank sculpture so approaching alpine cliffs never visibly shift wall silhouettes.
    const double rawCarveMeters = flankSlopeGate * summitCrestRetention * vigor *
                                  (11.0 * nyquistPrimaryCouloir * tierOne.signedWave +
                                   (evaluateSecondary ? (4.0 * nyquistSecondaryGully * tierTwo.signedWave) : 0.0) +
                                   (evaluateTertiary ? (1.5 * nyquistFineFlute * tierThree.signedWave) : 0.0));

    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double nyquistBenchCoarse = evaluateWavelengthNyquistWeight(78.0, horizontalFilterWidthMeters);
    const double nyquistBenchFine = evaluateWavelengthNyquistWeight(34.0, horizontalFilterWidthMeters);
    double structuralBenchMeters = 0.0;
    double structuralBenchMask = 0.0;
    if (nyquistBenchCoarse > minimumOctaveNyquistWeight) {
        const core::Vector3Double rotatedStructure = rotatePositionIntoAxisFrame(warpedSurfaceMeters, frames[5U]);
        const double benchWarpMeters =
            42.0 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 210.0, planetSeed ^ 0x42454E434831ULL) +
            (nyquistBenchFine > minimumOctaveNyquistWeight
                 ? 14.0 * nyquistBenchFine *
                       evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 72.0, planetSeed ^ 0x42454E434832ULL)
                 : 0.0);
        const double dippingHeightMeters = heightAboveTroughMeters + 0.42 * rotatedStructure.coordinateX -
                                           0.28 * rotatedStructure.coordinateZ + benchWarpMeters;
        const double coarsePhase = twoPi * (dippingHeightMeters / 78.0);
        double sineCoarse = 0.0;
        double cosineCoarse = 0.0;
        evaluateFastSineCosineRadians(coarsePhase, sineCoarse, cosineCoarse);
        double sineDoubleCoarse = 0.0;
        double cosineDoubleCoarse = 0.0;
        evaluateFastSineCosineRadians(2.0 * coarsePhase + 0.45, sineDoubleCoarse, cosineDoubleCoarse);
        const double coarseStep = sineCoarse + 0.28 * sineDoubleCoarse;
        double fineStep = 0.0;
        if (nyquistBenchFine > minimumOctaveNyquistWeight) {
            double sineFine = 0.0;
            double cosineFine = 0.0;
            evaluateFastSineCosineRadians(twoPi * (dippingHeightMeters / 34.0) + 1.1, sineFine, cosineFine);
            fineStep = sineFine * nyquistBenchFine;
        }
        const double buttressModulation = evaluateHermiteSmoothStep(0.18, 0.82, buttressExposure);
        structuralBenchMeters = vigor * flankSlopeGate * summitCrestRetention * upperFlankMask * buttressModulation *
                                (4.8 * nyquistBenchCoarse * coarseStep + 1.8 * fineStep);
        structuralBenchMask =
            std::clamp(flankSlopeGate * upperFlankMask * nyquistBenchCoarse * (0.35 + 0.65 * buttressModulation) *
                           evaluateHermiteSmoothStep(0.35, 0.90, 0.5 + 0.5 * cosineCoarse),
                       0.0, 1.0);
    }

    const double screeChuteFactor = std::clamp(couloirConcavity * lowerFanWindow * nyquistPrimaryCouloir, 0.0, 1.0);
    const double ribConcavityComplement =
        std::clamp(flankSlopeGate * evaluateHermiteSmoothStep(0.02, 0.70, combinedGullyWave), 0.0, 1.0);
    // Zero-mean scree redistribution: couloir fans deposit sediment while adjacent interfluve bases recess equally.
    const double screeDepositMeters =
        14.0 * vigor * lowerFanWindow * nyquistPrimaryCouloir * (couloirConcavity - ribConcavityComplement);

    return OrogenicErosionGullySample{
        .reliefDeltaMeters =
            rawCarveMeters * (0.28 + 0.72 * upperFlankMask) + structuralBenchMeters + screeDepositMeters,
        .couloirConcavity = couloirConcavity * upperFlankMask,
        .buttressExposure = buttressExposure * (0.35 + 0.65 * upperFlankMask),
        .structuralBenchMask = structuralBenchMask,
        .screeChuteFactor = screeChuteFactor,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
