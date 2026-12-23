#pragma once

#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "math/fn/Smoothstep.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <hwy/contrib/math/math-inl.h>
#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnHydrosphere::detail {

inline constexpr std::size_t icosahedralDirectionCount = 12U;
inline constexpr std::size_t oceanWaveComponentCount = oceanWaveSpectralBandCount * icosahedralDirectionCount;
inline constexpr double goldenRatio = 1.6180339887498948482;
inline constexpr double icosahedralInverseNorm = 0.52573111211913360602;
inline constexpr double icosahedralGoldenNorm = goldenRatio * icosahedralInverseNorm;

// 12 isotropic unit directions (6 antipodal pairs) on S^2 for polar-singularity-free global wave phase.
inline constexpr std::array<core::Vector3Double, icosahedralDirectionCount> icosahedralWaveDirections{{
    {0.0, icosahedralInverseNorm, icosahedralGoldenNorm},
    {0.0, -icosahedralInverseNorm, -icosahedralGoldenNorm},
    {0.0, -icosahedralInverseNorm, icosahedralGoldenNorm},
    {0.0, icosahedralInverseNorm, -icosahedralGoldenNorm},
    {icosahedralInverseNorm, icosahedralGoldenNorm, 0.0},
    {-icosahedralInverseNorm, -icosahedralGoldenNorm, 0.0},
    {-icosahedralInverseNorm, icosahedralGoldenNorm, 0.0},
    {icosahedralInverseNorm, -icosahedralGoldenNorm, 0.0},
    {icosahedralGoldenNorm, 0.0, icosahedralInverseNorm},
    {-icosahedralGoldenNorm, 0.0, -icosahedralInverseNorm},
    {icosahedralGoldenNorm, 0.0, -icosahedralInverseNorm},
    {-icosahedralGoldenNorm, 0.0, icosahedralInverseNorm},
}};

struct SeedWaveRotationQuaternion {
    double scalar = 1.0;
    double imaginaryX = 0.0;
    double imaginaryY = 0.0;
    double imaginaryZ = 0.0;
};

[[nodiscard]] inline std::uint64_t advanceOceanWaveSplitMix64(std::uint64_t& state) noexcept {
    state += 0x9e3779b97f4a7c15ULL;
    std::uint64_t mixed = state;
    mixed = (mixed ^ (mixed >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94d049bb133111ebULL;
    return mixed ^ (mixed >> 31U);
}

[[nodiscard]] inline double hashToSignedUnitDouble(std::uint64_t& state) noexcept {
    constexpr double inverseScale = 1.0 / 9007199254740992.0;
    return 2.0 * (static_cast<double>(advanceOceanWaveSplitMix64(state) >> 11U) * inverseScale) - 1.0;
}

[[nodiscard]] inline SeedWaveRotationQuaternion deriveSeedWaveRotationQuaternion(std::uint64_t planetSeed) noexcept {
    std::uint64_t state = planetSeed ^ 0x5761766553656564ULL;
    const double scalar = hashToSignedUnitDouble(state);
    const double imaginaryX = hashToSignedUnitDouble(state);
    const double imaginaryY = hashToSignedUnitDouble(state);
    const double imaginaryZ = hashToSignedUnitDouble(state);
    const double norm =
        std::sqrt(scalar * scalar + imaginaryX * imaginaryX + imaginaryY * imaginaryY + imaginaryZ * imaginaryZ);
    if (!(norm > 1.0e-9)) {
        return SeedWaveRotationQuaternion{};
    }
    const double inverseNorm = 1.0 / norm;
    return SeedWaveRotationQuaternion{scalar * inverseNorm, imaginaryX * inverseNorm, imaginaryY * inverseNorm,
                                      imaginaryZ * inverseNorm};
}

[[nodiscard]] inline core::Vector3Double rotateVectorBySeedQuaternion(const SeedWaveRotationQuaternion& quaternion,
                                                                      core::Vector3Double vector) noexcept {
    const core::Vector3Double imaginary{quaternion.imaginaryX, quaternion.imaginaryY, quaternion.imaginaryZ};
    const core::Vector3Double firstCross = core::computeCrossProduct(imaginary, vector);
    const core::Vector3Double secondCross = core::computeCrossProduct(imaginary, firstCross);
    return core::addVectors(vector, core::addVectors(core::scaleVector(firstCross, 2.0 * quaternion.scalar),
                                                     core::scaleVector(secondCross, 2.0)));
}

[[nodiscard]] inline double computeWaveComponentPhaseOffsetRadians(std::uint64_t planetSeed, std::size_t bandIndex,
                                                                   std::size_t directionIndex) noexcept {
    std::uint64_t state = planetSeed ^ (static_cast<std::uint64_t>(bandIndex + 1U) * 0x9e3779b97f4a7c15ULL) ^
                          (static_cast<std::uint64_t>(directionIndex + 1U) * 0xbf58476d1ce4e5b9ULL);
    constexpr double inverseScale = 1.0 / 9007199254740992.0;
    return (2.0 * std::numbers::pi) * (static_cast<double>(advanceOceanWaveSplitMix64(state) >> 11U) * inverseScale);
}

[[nodiscard]] inline double reduceWavePhaseRadians(double phaseRadians) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double inverseTwoPi = 1.0 / twoPi;
    return phaseRadians - twoPi * std::rint(phaseRadians * inverseTwoPi);
}

// Deterministic per-thread memoized table for frame-invariant wave basis axes, wavenumbers, and time phases.
struct PreparedOceanWaveFrameTable {
    bool initialized = false;
    std::uint64_t planetSeed = 0U;
    double surfaceGravityMetersPerSecondSquared = 0.0;
    double planetRadiusMeters = 0.0;
    double elapsedSeconds = 0.0;
    double minimumBandAngularFrequency = 0.0;
    double maximumBandAngularFrequency = 0.0;
    std::array<core::Vector3Double, icosahedralDirectionCount> inverseRotatedBasisAxes{};
    std::array<double, oceanWaveSpectralBandCount> bandDeepWavenumber{};
    std::array<double, oceanWaveSpectralBandCount> bandAngularFrequency{};
    std::array<double, oceanWaveComponentCount> componentScaledRadius{};
    std::array<double, oceanWaveComponentCount> componentTimePhaseRadians{};
};

inline void ensurePreparedOceanWaveFrameTable(PreparedOceanWaveFrameTable& table, std::uint64_t planetSeed,
                                              double surfaceGravityMetersPerSecondSquared, double planetRadiusMeters,
                                              double elapsedSeconds) noexcept {
    const bool sameSeed = table.initialized && table.planetSeed == planetSeed;
    const bool sameGravity =
        sameSeed && table.surfaceGravityMetersPerSecondSquared == surfaceGravityMetersPerSecondSquared;
    const bool sameRadius = sameGravity && table.planetRadiusMeters == planetRadiusMeters;
    if (sameRadius && table.elapsedSeconds == elapsedSeconds) {
        return;
    }

    if (!sameSeed) {
        const SeedWaveRotationQuaternion seedRotation = deriveSeedWaveRotationQuaternion(planetSeed);
        const SeedWaveRotationQuaternion inverseRotation{
            seedRotation.scalar,
            -seedRotation.imaginaryX,
            -seedRotation.imaginaryY,
            -seedRotation.imaginaryZ,
        };
        for (std::size_t directionIndex = 0U; directionIndex < icosahedralDirectionCount; ++directionIndex) {
            table.inverseRotatedBasisAxes[directionIndex] =
                rotateVectorBySeedQuaternion(inverseRotation, icosahedralWaveDirections[directionIndex]);
        }
    }

    constexpr double twoPi = 2.0 * std::numbers::pi;
    for (std::size_t bandIndex = 0U; bandIndex < oceanWaveSpectralBandCount; ++bandIndex) {
        const double deepWavenumber = twoPi / oceanWaveDeepWavelengthsMeters[bandIndex];
        table.bandDeepWavenumber[bandIndex] = deepWavenumber;
        table.bandAngularFrequency[bandIndex] = std::sqrt(surfaceGravityMetersPerSecondSquared * deepWavenumber);
    }
    table.minimumBandAngularFrequency = table.bandAngularFrequency.front();
    table.maximumBandAngularFrequency = table.bandAngularFrequency.back();

    for (std::size_t bandIndex = 0U; bandIndex < oceanWaveSpectralBandCount; ++bandIndex) {
        const double deepWavenumberBase = table.bandDeepWavenumber[bandIndex];
        for (std::size_t directionIndex = 0U; directionIndex < icosahedralDirectionCount; ++directionIndex) {
            // Small deterministic intra-band wavenumber dispersion eliminates standing-wave interference nodes.
            const double directionDispersionScale = 0.92 + 0.16 * (static_cast<double>(directionIndex) /
                                                                   static_cast<double>(icosahedralDirectionCount - 1U));
            const double componentWavenumber = deepWavenumberBase * directionDispersionScale;
            const double componentAngularFrequency =
                std::sqrt(surfaceGravityMetersPerSecondSquared * componentWavenumber);
            const std::size_t flatIndex = directionIndex * oceanWaveSpectralBandCount + bandIndex;
            table.componentScaledRadius[flatIndex] = componentWavenumber * planetRadiusMeters;
            table.componentTimePhaseRadians[flatIndex] =
                reduceWavePhaseRadians(computeWaveComponentPhaseOffsetRadians(planetSeed, bandIndex, directionIndex) -
                                       componentAngularFrequency * elapsedSeconds);
        }
    }

    table.initialized = true;
    table.planetSeed = planetSeed;
    table.surfaceGravityMetersPerSecondSquared = surfaceGravityMetersPerSecondSquared;
    table.planetRadiusMeters = planetRadiusMeters;
    table.elapsedSeconds = elapsedSeconds;
}

struct PreparedJonswapBandCache {
    bool initialized = false;
    double peakAngularFrequency = 0.0;
    double surfaceGravityMetersPerSecondSquared = 0.0;
    double filterWidthMeters = 0.0;
    std::array<double, oceanWaveSpectralBandCount> bandShare{};
};

inline void ensurePreparedJonswapBandCache(PreparedJonswapBandCache& cache,
                                           const PreparedOceanWaveFrameTable& frameTable, double peakAngularFrequency,
                                           double surfaceGravityMetersPerSecondSquared,
                                           double effectiveFilterWidthMeters) noexcept {
    if (cache.initialized && cache.peakAngularFrequency == peakAngularFrequency &&
        cache.surfaceGravityMetersPerSecondSquared == surfaceGravityMetersPerSecondSquared &&
        cache.filterWidthMeters == effectiveFilterWidthMeters) {
        return;
    }
    constexpr float naturalLogarithmDefaultGamma = 1.1939224684724346f;
    const double inversePeakFrequency = 1.0 / peakAngularFrequency;
    std::array<float, 8U> piersonExponents{};
    std::array<float, 8U> gaussianExponents{};
    std::array<double, oceanWaveSpectralBandCount> inverseFifthWeights{};
    std::array<double, oceanWaveSpectralBandCount> nyquistAttenuation{};
    for (std::size_t bandIndex = 0U; bandIndex < oceanWaveSpectralBandCount; ++bandIndex) {
        const double angularFrequency = frameTable.bandAngularFrequency[bandIndex];
        const double frequencyRatio = angularFrequency * inversePeakFrequency;
        const double inverseRatio = 1.0 / frequencyRatio;
        const double inverseFourth = inverseRatio * inverseRatio * inverseRatio * inverseRatio;
        inverseFifthWeights[bandIndex] = inverseFourth * inverseRatio * angularFrequency;
        piersonExponents[bandIndex] = static_cast<float>(-1.25 * inverseFourth);
        const double spectralWidth =
            frequencyRatio <= 1.0 ? jonswapSpectralWidthBelowPeak : jonswapSpectralWidthAbovePeak;
        const double normalizedOffset = (frequencyRatio - 1.0) / spectralWidth;
        gaussianExponents[bandIndex] = static_cast<float>(-0.5 * normalizedOffset * normalizedOffset);
        const double deepWavelength = oceanWaveDeepWavelengthsMeters[bandIndex];
        nyquistAttenuation[bandIndex] =
            1.0 - math::evaluateSmoothStep(0.28 * deepWavelength, 0.45 * deepWavelength, effectiveFilterWidthMeters);
    }

    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<float> floatTag;
    const std::size_t laneCount = highway::Lanes(floatTag);
    std::array<float, 8U> combinedFactors{};
    const auto naturalLogarithmGammaVector = highway::Set(floatTag, naturalLogarithmDefaultGamma);
    std::size_t index = 0U;
    for (; index + laneCount <= oceanWaveSpectralBandCount; index += laneCount) {
        const auto piersonVector = highway::Exp(floatTag, highway::LoadU(floatTag, piersonExponents.data() + index));
        const auto peakShape = highway::Exp(floatTag, highway::LoadU(floatTag, gaussianExponents.data() + index));
        const auto gammaVector = highway::Exp(floatTag, highway::Mul(naturalLogarithmGammaVector, peakShape));
        highway::StoreU(highway::Mul(piersonVector, gammaVector), floatTag, combinedFactors.data() + index);
    }
    for (; index < oceanWaveSpectralBandCount; ++index) {
        const float piersonValue = std::exp(piersonExponents[index]);
        const float peakShape = std::exp(gaussianExponents[index]);
        combinedFactors[index] = piersonValue * std::exp(naturalLogarithmDefaultGamma * peakShape);
    }

    std::array<double, oceanWaveSpectralBandCount> unfilteredEnergy{};
    double totalUnfilteredEnergy = 0.0;
    for (std::size_t bandIndex = 0U; bandIndex < oceanWaveSpectralBandCount; ++bandIndex) {
        const double bandEnergy = inverseFifthWeights[bandIndex] * static_cast<double>(combinedFactors[bandIndex]);
        unfilteredEnergy[bandIndex] = bandEnergy;
        totalUnfilteredEnergy += bandEnergy;
    }
    const double inverseTotal = totalUnfilteredEnergy > 1.0e-15 ? (1.0 / totalUnfilteredEnergy) : 0.0;
    for (std::size_t bandIndex = 0U; bandIndex < oceanWaveSpectralBandCount; ++bandIndex) {
        // Normalize against total unfiltered spectrum so coarse Nyquist filtering attenuates unresolved energy.
        cache.bandShare[bandIndex] = unfilteredEnergy[bandIndex] * inverseTotal * nyquistAttenuation[bandIndex];
    }
    cache.initialized = true;
    cache.peakAngularFrequency = peakAngularFrequency;
    cache.surfaceGravityMetersPerSecondSquared = surfaceGravityMetersPerSecondSquared;
    cache.filterWidthMeters = effectiveFilterWidthMeters;
}

} // namespace derivean::simulation::columnHydrosphere::detail
