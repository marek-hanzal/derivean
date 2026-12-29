#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct OrogenicWaveletOctaveSample {
    double signedWave = 0.0;
    double crossSlopeGradientPerMeter = 0.0;
};

struct OrogenicErosionGullySample {
    double reliefDeltaMeters = 0.0;
    double couloirConcavity = 0.0;
    double buttressExposure = 0.0;
    double structuralBenchMask = 0.0;
    double screeChuteFactor = 0.0;
};

// Zero-lever-arm 3D variance-normalized C1 fall-line-aligned erosional gully/buttress wavelet octave
// (inspired by Cordonnier et al. 2016, Genevaux et al. 2013 & de Carpentier & Bidarra 2009; docs/credits.md).
[[nodiscard]] inline OrogenicWaveletOctaveSample evaluateFallLineGullyWaveletOctave(
    const core::Vector3Double& sphereSurfaceMeters, const core::Vector3Double& contourUnitTangent,
    const core::Vector3Double& uphillUnitTangent, double cellScaleMeters, double cyclesPerCell,
    std::uint64_t seed) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double inverseScale = 1.0 / cellScaleMeters;
    const double scaledX = sphereSurfaceMeters.coordinateX * inverseScale;
    const double scaledY = sphereSurfaceMeters.coordinateY * inverseScale;
    const double scaledZ = sphereSurfaceMeters.coordinateZ * inverseScale;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const std::int64_t baseX = static_cast<std::int64_t>(floorX);
    const std::int64_t baseY = static_cast<std::int64_t>(floorY);
    const std::int64_t baseZ = static_cast<std::int64_t>(floorZ);
    const double localX = std::clamp(scaledX - floorX, 0.0, 1.0);
    const double localY = std::clamp(scaledY - floorY, 0.0, 1.0);
    const double localZ = std::clamp(scaledZ - floorZ, 0.0, 1.0);

    const double smoothX = localX * localX * (3.0 - 2.0 * localX);
    const double smoothY = localY * localY * (3.0 - 2.0 * localY);
    const double smoothZ = localZ * localZ * (3.0 - 2.0 * localZ);
    const std::array<double, 2U> weightX{1.0 - smoothX, smoothX};
    const std::array<double, 2U> weightY{1.0 - smoothY, smoothY};
    const std::array<double, 2U> weightZ{1.0 - smoothZ, smoothZ};

    const double sumSquaredWeights = (weightX[0U] * weightX[0U] + weightX[1U] * weightX[1U]) *
                                     (weightY[0U] * weightY[0U] + weightY[1U] * weightY[1U]) *
                                     (weightZ[0U] * weightZ[0U] + weightZ[1U] * weightZ[1U]);
    const double inverseNorm = 1.0 / std::sqrt(std::max(sumSquaredWeights, 1.0e-12));

    double waveSum = 0.0;
    double crossSlopeDerivativeSum = 0.0;
    for (std::int64_t offsetZ = 0; offsetZ <= 1; ++offsetZ) {
        const double deltaZ = localZ - static_cast<double>(offsetZ);
        for (std::int64_t offsetY = 0; offsetY <= 1; ++offsetY) {
            const double deltaY = localY - static_cast<double>(offsetY);
            const double planeWeight =
                weightY[static_cast<std::size_t>(offsetY)] * weightZ[static_cast<std::size_t>(offsetZ)] * inverseNorm;
            for (std::int64_t offsetX = 0; offsetX <= 1; ++offsetX) {
                const double normalizedWeight = weightX[static_cast<std::size_t>(offsetX)] * planeWeight;
                if (!(normalizedWeight > 1.0e-6)) {
                    continue;
                }
                const core::Vector3Double localOffset{localX - static_cast<double>(offsetX), deltaY, deltaZ};
                const std::uint64_t hashZero =
                    hashLatticeCoordinates(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, seed);
                const std::uint64_t hashOne = mixSplitMix64Bits(hashZero ^ 0x517CC1B727220A95ULL);
                const std::uint64_t hashTwo = mixSplitMix64Bits(hashOne ^ 0x2545F4914F6CDD1DULL);
                const double phaseOffsetRadians = twoPi * convertBitsToUnitDouble(hashZero);
                const double branchTiltRadians = 0.24 * (2.0 * convertBitsToUnitDouble(hashOne) - 1.0);
                const double frequencyScale = 0.88 + 0.24 * convertBitsToUnitDouble(hashTwo);
                const double cosineTilt = std::cos(branchTiltRadians);
                const double sineTilt = std::sin(branchTiltRadians);

                const double acrossCoordinate = core::computeDotProduct(localOffset, contourUnitTangent);
                const double alongCoordinate = core::computeDotProduct(localOffset, uphillUnitTangent);
                const double tiltedAcross = acrossCoordinate * cosineTilt + 0.30 * alongCoordinate * sineTilt;
                const double angularFrequency = twoPi * cyclesPerCell * frequencyScale;
                const double wavePhase = angularFrequency * tiltedAcross + phaseOffsetRadians;
                waveSum += normalizedWeight * std::cos(wavePhase);
                crossSlopeDerivativeSum +=
                    normalizedWeight * (-angularFrequency * cosineTilt * inverseScale) * std::sin(wavePhase);
            }
        }
    }

    const double compressedWave = std::tanh(0.88 * waveSum);
    const double compressionDerivative = 0.88 * (1.0 - compressedWave * compressedWave);
    return OrogenicWaveletOctaveSample{
        .signedWave = compressedWave,
        .crossSlopeGradientPerMeter = compressionDerivative * crossSlopeDerivativeSum,
    };
}

// Multi-scale recursive dendritic alpine gullies, steep couloirs, protruding angular rock buttresses, warped structural
// rock ledges, and couloir-mouth scree chutes driven strictly by the analytical macro massif slope gradient.
[[nodiscard]] inline OrogenicErosionGullySample evaluateOrogenicErosionGullies(
    const core::Vector3Double& unitDirection, const core::Vector3Double& sphereSurfaceMeters,
    const core::Vector3Double& warpedSurfaceMeters, const core::Vector3Double& macroTangentGradient,
    double massifSkeleton, double heightAboveTroughMeters, double vigor, double horizontalFilterWidthMeters,
    const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames, std::uint64_t planetSeed) noexcept {
    const double nyquistPrimaryCouloir = evaluateWavelengthNyquistWeight(210.0, horizontalFilterWidthMeters);
    if (!(nyquistPrimaryCouloir > 1.0e-4)) {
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

    // Keep clean monumental pyramidal horns and sweeping knife-edge arêtes while carving deep couloirs into flanks.
    const double summitCrestRetention = 1.0 - 0.65 * evaluateHermiteSmoothStep(0.76, 0.96, massifSkeleton);
    const double upperFlankMask = evaluateHermiteSmoothStep(65.0, 260.0, heightAboveTroughMeters);
    const double lowerFanWindow = evaluateHermiteSmoothStep(18.0, 115.0, heightAboveTroughMeters) *
                                  (1.0 - evaluateHermiteSmoothStep(210.0, 420.0, heightAboveTroughMeters));

    const OrogenicWaveletOctaveSample tierOne = evaluateFallLineGullyWaveletOctave(
        sphereSurfaceMeters, contourPrimary, uphillPrimary, 400.0, 1.65, planetSeed ^ 0x47554C4C5931ULL);

    const double nyquistSecondaryGully = evaluateWavelengthNyquistWeight(110.0, horizontalFilterWidthMeters);
    OrogenicWaveletOctaveSample tierTwo{};
    const core::Vector3Double branchGradientOne = core::addVectors(
        macroTangentGradient, core::scaleVector(contourPrimary, 26.0 * vigor * tierOne.crossSlopeGradientPerMeter));
    if (nyquistSecondaryGully > 1.0e-4) {
        const core::Vector3Double uphillSecondary = sanitizeUnitDirectionVector(core::subtractVectors(
            branchGradientOne,
            core::scaleVector(unitDirection, core::computeDotProduct(branchGradientOne, unitDirection))));
        const core::Vector3Double contourSecondary =
            sanitizeUnitDirectionVector(core::computeCrossProduct(unitDirection, uphillSecondary));
        tierTwo = evaluateFallLineGullyWaveletOctave(sphereSurfaceMeters, contourSecondary, uphillSecondary, 195.0,
                                                     1.75, planetSeed ^ 0x47554C4C5932ULL);
    }

    const double nyquistFineFlute = evaluateWavelengthNyquistWeight(48.0, horizontalFilterWidthMeters);
    OrogenicWaveletOctaveSample tierThree{};
    if (nyquistFineFlute > 1.0e-4) {
        const core::Vector3Double contourTwoForBranch = sanitizeUnitDirectionVector(
            core::computeCrossProduct(unitDirection, sanitizeUnitDirectionVector(branchGradientOne)));
        const core::Vector3Double branchGradientTwo = core::addVectors(
            branchGradientOne, core::scaleVector(contourTwoForBranch, 12.0 * vigor * nyquistSecondaryGully *
                                                                          tierTwo.crossSlopeGradientPerMeter));
        const core::Vector3Double uphillTertiary = sanitizeUnitDirectionVector(core::subtractVectors(
            branchGradientTwo,
            core::scaleVector(unitDirection, core::computeDotProduct(branchGradientTwo, unitDirection))));
        const core::Vector3Double contourTertiary =
            sanitizeUnitDirectionVector(core::computeCrossProduct(unitDirection, uphillTertiary));
        tierThree = evaluateFallLineGullyWaveletOctave(sphereSurfaceMeters, contourTertiary, uphillTertiary, 92.0, 1.85,
                                                       planetSeed ^ 0x47554C4C5933ULL);
    }

    const double combinedGullyWave = 0.60 * nyquistPrimaryCouloir * tierOne.signedWave +
                                     0.27 * nyquistSecondaryGully * tierTwo.signedWave +
                                     0.13 * nyquistFineFlute * tierThree.signedWave;
    const double couloirConcavity =
        std::clamp(flankSlopeGate * evaluateHermiteSmoothStep(0.02, 0.70, -combinedGullyWave), 0.0, 1.0);
    const double buttressExposure =
        std::clamp(flankSlopeGate * evaluateHermiteSmoothStep(0.08, 0.76, combinedGullyWave), 0.0, 1.0);

    // Subtractive-biased erosional carving: deep sweeping concave couloirs & grounded broad-shouldered rock buttresses
    // (zero spiky stalagmite pinnacles).
    const double rawCarveMeters =
        flankSlopeGate * summitCrestRetention * vigor *
        (25.0 * nyquistPrimaryCouloir * tierOne.signedWave + 11.5 * nyquistSecondaryGully * tierTwo.signedWave +
         4.8 * nyquistFineFlute * tierThree.signedWave - 16.0 * couloirConcavity * couloirConcavity +
         4.5 * buttressExposure * buttressExposure);

    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double nyquistBenchCoarse = evaluateWavelengthNyquistWeight(78.0, horizontalFilterWidthMeters);
    const double nyquistBenchFine = evaluateWavelengthNyquistWeight(34.0, horizontalFilterWidthMeters);
    double structuralBenchMeters = 0.0;
    double structuralBenchMask = 0.0;
    if (nyquistBenchCoarse > 1.0e-4) {
        const core::Vector3Double rotatedStructure = rotatePositionIntoAxisFrame(warpedSurfaceMeters, frames[5U]);
        const double benchWarpMeters =
            42.0 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 210.0, planetSeed ^ 0x42454E434831ULL) +
            14.0 * nyquistBenchFine *
                evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 72.0, planetSeed ^ 0x42454E434832ULL);
        const double dippingHeightMeters = heightAboveTroughMeters + 0.42 * rotatedStructure.coordinateX -
                                           0.28 * rotatedStructure.coordinateZ + benchWarpMeters;
        const double coarsePhase = twoPi * (dippingHeightMeters / 78.0);
        const double coarseStep = std::sin(coarsePhase) + 0.28 * std::sin(2.0 * coarsePhase + 0.45);
        const double fineStep =
            nyquistBenchFine > 1.0e-4 ? std::sin(twoPi * (dippingHeightMeters / 34.0) + 1.1) * nyquistBenchFine : 0.0;
        const double buttressModulation = evaluateHermiteSmoothStep(0.18, 0.82, buttressExposure);
        structuralBenchMeters = vigor * flankSlopeGate * summitCrestRetention * upperFlankMask * buttressModulation *
                                (4.8 * nyquistBenchCoarse * coarseStep + 1.8 * fineStep);
        structuralBenchMask =
            std::clamp(flankSlopeGate * upperFlankMask * nyquistBenchCoarse * (0.35 + 0.65 * buttressModulation) *
                           evaluateHermiteSmoothStep(0.35, 0.90, 0.5 + 0.5 * std::cos(coarsePhase)),
                       0.0, 1.0);
    }

    const double screeChuteFactor = std::clamp(couloirConcavity * lowerFanWindow * nyquistPrimaryCouloir, 0.0, 1.0);
    const double screeDepositMeters = 28.0 * vigor * screeChuteFactor;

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
