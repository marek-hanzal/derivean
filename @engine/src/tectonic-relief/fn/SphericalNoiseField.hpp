#pragma once

#include "tectonic-relief/constant/TectonicReliefConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::tectonicRelief {

struct BasaltDuneSample {
    double elevationOffsetMeters = 0.0;
    double normalizedCrestFactor = 0.0;
};

[[nodiscard]] inline double evaluateSmoothstepUnit(double value) noexcept {
    const double clamped = std::clamp(value, 0.0, 1.0);
    return clamped * clamped * (3.0 - 2.0 * clamped);
}

[[nodiscard]] inline float evaluateCubicFadeFloat(float fraction) noexcept {
    return fraction * fraction * (3.0f - 2.0f * fraction);
}

[[nodiscard]] inline float interpolateLinearFloat(float startValue, float endValue, float fraction) noexcept {
    return startValue + fraction * (endValue - startValue);
}

[[nodiscard]] inline double interpolateLinear(double startValue, double endValue, double fraction) noexcept {
    return startValue + fraction * (endValue - startValue);
}

[[nodiscard]] inline std::uint32_t finalizeLatticeHash(std::uint32_t combinedHash) noexcept {
    combinedHash ^= combinedHash >> 13U;
    combinedHash *= 1274126177U;
    return combinedHash ^ (combinedHash >> 16U);
}

[[nodiscard]] inline float evaluateLatticeGradientDotFloat(std::uint32_t hashValue, float deltaX, float deltaY,
                                                           float deltaZ) noexcept {
    const std::uint32_t selector = hashValue & 15U;
    const float firstComponent = selector < 8U ? deltaX : deltaY;
    const float secondComponent = selector < 4U ? deltaY : ((selector == 12U || selector == 14U) ? deltaX : deltaZ);
    const float signedFirst = (selector & 1U) == 0U ? firstComponent : -firstComponent;
    const float signedSecond = (selector & 2U) == 0U ? secondComponent : -secondComponent;
    return signedFirst + signedSecond;
}

// Ultra-fast C^1 seamless 3D Cartesian world-space gradient noise with precomputed lattice axis hashes.
[[nodiscard]] inline double evaluateGradientNoise3D(const glm::dvec3& worldPositionMeters,
                                                    double inverseWavelengthMeters, std::uint32_t seedSalt) noexcept {
    const double scaledX = worldPositionMeters.x * inverseWavelengthMeters;
    const double scaledY = worldPositionMeters.y * inverseWavelengthMeters;
    const double scaledZ = worldPositionMeters.z * inverseWavelengthMeters;

    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);

    const auto integerX = static_cast<std::uint32_t>(static_cast<std::int64_t>(floorX));
    const auto integerY = static_cast<std::uint32_t>(static_cast<std::int64_t>(floorY));
    const auto integerZ = static_cast<std::uint32_t>(static_cast<std::int64_t>(floorZ));

    const float localX = static_cast<float>(scaledX - floorX);
    const float localY = static_cast<float>(scaledY - floorY);
    const float localZ = static_cast<float>(scaledZ - floorZ);
    const float localXMinusOne = localX - 1.0f;
    const float localYMinusOne = localY - 1.0f;
    const float localZMinusOne = localZ - 1.0f;

    const float fadeX = evaluateCubicFadeFloat(localX);
    const float fadeY = evaluateCubicFadeFloat(localY);
    const float fadeZ = evaluateCubicFadeFloat(localZ);

    const std::uint32_t seedTerm = seedSalt * 1597334677U;
    const std::uint32_t hashX0 = (integerX * 374761393U) ^ seedTerm;
    const std::uint32_t hashX1 = ((integerX + 1U) * 374761393U) ^ seedTerm;
    const std::uint32_t hashY0 = integerY * 668265263U;
    const std::uint32_t hashY1 = (integerY + 1U) * 668265263U;
    const std::uint32_t hashZ0 = integerZ * 2147483647U;
    const std::uint32_t hashZ1 = (integerZ + 1U) * 2147483647U;

    const std::uint32_t hashXY00 = hashX0 ^ hashY0;
    const std::uint32_t hashXY10 = hashX1 ^ hashY0;
    const std::uint32_t hashXY01 = hashX0 ^ hashY1;
    const std::uint32_t hashXY11 = hashX1 ^ hashY1;

    const float corner000 =
        evaluateLatticeGradientDotFloat(finalizeLatticeHash(hashXY00 ^ hashZ0), localX, localY, localZ);
    const float corner100 =
        evaluateLatticeGradientDotFloat(finalizeLatticeHash(hashXY10 ^ hashZ0), localXMinusOne, localY, localZ);
    const float corner010 =
        evaluateLatticeGradientDotFloat(finalizeLatticeHash(hashXY01 ^ hashZ0), localX, localYMinusOne, localZ);
    const float corner110 =
        evaluateLatticeGradientDotFloat(finalizeLatticeHash(hashXY11 ^ hashZ0), localXMinusOne, localYMinusOne, localZ);
    const float corner001 =
        evaluateLatticeGradientDotFloat(finalizeLatticeHash(hashXY00 ^ hashZ1), localX, localY, localZMinusOne);
    const float corner101 =
        evaluateLatticeGradientDotFloat(finalizeLatticeHash(hashXY10 ^ hashZ1), localXMinusOne, localY, localZMinusOne);
    const float corner011 =
        evaluateLatticeGradientDotFloat(finalizeLatticeHash(hashXY01 ^ hashZ1), localX, localYMinusOne, localZMinusOne);
    const float corner111 = evaluateLatticeGradientDotFloat(finalizeLatticeHash(hashXY11 ^ hashZ1), localXMinusOne,
                                                            localYMinusOne, localZMinusOne);

    const float edge00 = interpolateLinearFloat(corner000, corner100, fadeX);
    const float edge10 = interpolateLinearFloat(corner010, corner110, fadeX);
    const float edge01 = interpolateLinearFloat(corner001, corner101, fadeX);
    const float edge11 = interpolateLinearFloat(corner011, corner111, fadeX);

    const float face0 = interpolateLinearFloat(edge00, edge10, fadeY);
    const float face1 = interpolateLinearFloat(edge01, edge11, fadeY);
    return static_cast<double>(interpolateLinearFloat(face0, face1, fadeZ));
}

// Converts a zero-mean 3D gradient noise sample into a smooth zero-mean ridge crest without extra lattice work.
[[nodiscard]] inline double convertGradientToZeroMeanRidge(double gradientSample) noexcept {
    return 2.4 * (smoothRidgeNoiseCenterOffset - std::sqrt(gradientSample * gradientSample + 0.015));
}

// Evaluates 3-octave world-space solidified magma-ocean basalt dunes + shared regional rolling basalt plateaus.
[[nodiscard]] inline BasaltDuneSample evaluateSolidifiedBasaltDunes(const glm::dvec3& worldPositionMeters,
                                                                    double regionalNoiseSample,
                                                                    double duneAmplitudeMeters,
                                                                    double basaltCompositionFactor,
                                                                    std::uint32_t baseSeedSalt) noexcept {
    if (!(duneAmplitudeMeters > 1.0e-4)) {
        return {};
    }
    const double solidFractionScale = duneAmplitudeMeters / baseSolidCrustDuneAmplitudeMeters;
    const double macroSwell =
        evaluateGradientNoise3D(worldPositionMeters, 1.0 / solidDuneMacroWavelengthMeters, baseSeedSalt ^ 0x11A3U);
    const double ridgeBase =
        evaluateGradientNoise3D(worldPositionMeters, 1.0 / solidDuneRidgeWavelengthMeters, baseSeedSalt ^ 0x37C9U);
    const double ridgeCrest = convertGradientToZeroMeanRidge(ridgeBase);
    const double ropyBlend = 0.50 + 0.38 * std::clamp(basaltCompositionFactor, 0.0, 1.0);
    const double mesoDune = interpolateLinear(ridgeBase * 1.45, ridgeCrest, ropyBlend);

    const double rockyOutcrop =
        evaluateGradientNoise3D(worldPositionMeters, 1.0 / solidDuneOutcropWavelengthMeters, baseSeedSalt ^ 0x5B21U);

    const double localDuneNormalized = 0.50 * (macroSwell * 1.45) + 0.34 * mesoDune + 0.16 * (rockyOutcrop * 1.45);
    const double regionalOffsetMeters =
        baseSolidRegionalSwellAmplitudeMeters * solidFractionScale * regionalNoiseSample;
    return BasaltDuneSample{
        .elevationOffsetMeters = regionalOffsetMeters + duneAmplitudeMeters * localDuneNormalized,
        .normalizedCrestFactor = std::clamp(0.40 * regionalNoiseSample + 0.85 * localDuneNormalized, -1.0, 1.0),
    };
}

} // namespace derivean::engine::tectonicRelief
