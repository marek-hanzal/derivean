#pragma once

#include "surface-anchor-slot/fn/EvaluateSurfaceAnchorSlots.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>

namespace derivean::engine::test {
namespace detail {

[[nodiscard]] inline std::uint32_t referenceGpuHashSparseSdfInteger(std::uint32_t value) noexcept {
    const std::uint32_t state = value * 747796405U + 2891336453U;
    const std::uint32_t word = ((state >> ((state >> 28U) + 4U)) ^ state) * 277803737U;
    return (word >> 22U) ^ word;
}

[[nodiscard]] inline float referenceGpuEvaluateFixedTenthsNoiseSigned(const core::Vector3Double& worldPointMeters,
                                                                      int scaleTenths, std::uint64_t planetSeed,
                                                                      std::uint32_t seedSalt) noexcept {
    // Replicates GPU SparseSdfWorldLockedNoise.slang computeExactWorldLockedLatticeCoordinatesFixedTenths using exact
    // whole + fraction split at planetary radius (~6,371 km) and 32-bit float interpolation.
    const double wholeX = std::floor(worldPointMeters.coordinateX);
    const double wholeY = std::floor(worldPointMeters.coordinateY);
    const double wholeZ = std::floor(worldPointMeters.coordinateZ);
    const int anchorWholeX = static_cast<int>(wholeX);
    const int anchorWholeY = static_cast<int>(wholeY);
    const int anchorWholeZ = static_cast<int>(wholeZ);
    const float fractionX = static_cast<float>(worldPointMeters.coordinateX - wholeX);
    const float fractionY = static_cast<float>(worldPointMeters.coordinateY - wholeY);
    const float fractionZ = static_cast<float>(worldPointMeters.coordinateZ - wholeZ);
    const float exactScaleMeters = static_cast<float>(scaleTenths) * 0.1F;

    const auto reduceAxis = [scaleTenths, exactScaleMeters](int wholeMeters, float fractionMeters, int& cellOut,
                                                            float& cellFractionOut) noexcept {
        const int wholeTenths = wholeMeters * 10;
        int baseQuotient = wholeTenths / scaleTenths;
        int remainderTenths = wholeTenths - baseQuotient * scaleTenths;
        if (remainderTenths < 0) {
            baseQuotient -= 1;
            remainderTenths += scaleTenths;
        }
        const float remainderMeters = static_cast<float>(remainderTenths) * 0.1F + fractionMeters;
        const float normalizedPosition = remainderMeters / exactScaleMeters;
        const float cellAdjustment = std::floor(normalizedPosition);
        cellOut = baseQuotient + static_cast<int>(cellAdjustment);
        cellFractionOut = std::clamp(normalizedPosition - cellAdjustment, 0.0F, 1.0F);
    };

    int cellX = 0;
    int cellY = 0;
    int cellZ = 0;
    float weightFractionX = 0.0F;
    float weightFractionY = 0.0F;
    float weightFractionZ = 0.0F;
    reduceAxis(anchorWholeX, fractionX, cellX, weightFractionX);
    reduceAxis(anchorWholeY, fractionY, cellY, weightFractionY);
    reduceAxis(anchorWholeZ, fractionZ, cellZ, weightFractionZ);

    const auto quintic = [](float fraction) noexcept {
        return fraction * fraction * fraction * (fraction * (fraction * 6.0F - 15.0F) + 10.0F);
    };
    const float weightX = quintic(weightFractionX);
    const float weightY = quintic(weightFractionY);
    const float weightZ = quintic(weightFractionZ);

    const std::uint32_t seedLow = static_cast<std::uint32_t>(planetSeed & 0xFFFFFFFFULL);
    const std::uint32_t seedHigh = static_cast<std::uint32_t>(planetSeed >> 32U);
    const std::uint32_t combinedSeed = seedSalt ^ seedLow ^ seedHigh;

    const std::uint32_t hashX0 = referenceGpuHashSparseSdfInteger(static_cast<std::uint32_t>(cellX) ^ combinedSeed);
    const std::uint32_t hashX1 = referenceGpuHashSparseSdfInteger(static_cast<std::uint32_t>(cellX + 1) ^ combinedSeed);
    const std::uint32_t y0Term = static_cast<std::uint32_t>(cellY) * 374761393U;
    const std::uint32_t y1Term = static_cast<std::uint32_t>(cellY + 1) * 374761393U;
    const std::uint32_t z0Term = static_cast<std::uint32_t>(cellZ) * 668265263U;
    const std::uint32_t z1Term = static_cast<std::uint32_t>(cellZ + 1) * 668265263U;

    const std::uint32_t hash00 = referenceGpuHashSparseSdfInteger(hashX0 ^ y0Term);
    const std::uint32_t hash10 = referenceGpuHashSparseSdfInteger(hashX1 ^ y0Term);
    const std::uint32_t hash01 = referenceGpuHashSparseSdfInteger(hashX0 ^ y1Term);
    const std::uint32_t hash11 = referenceGpuHashSparseSdfInteger(hashX1 ^ y1Term);

    constexpr float scale = 2.0F / 16777215.0F;
    const auto decodeCorner = [](std::uint32_t mixedHash) noexcept {
        return static_cast<float>(referenceGpuHashSparseSdfInteger(mixedHash) & 0x00FFFFFFU) * scale - 1.0F;
    };
    const float blendX00 = std::lerp(decodeCorner(hash00 ^ z0Term), decodeCorner(hash10 ^ z0Term), weightX);
    const float blendX10 = std::lerp(decodeCorner(hash01 ^ z0Term), decodeCorner(hash11 ^ z0Term), weightX);
    const float blendX01 = std::lerp(decodeCorner(hash00 ^ z1Term), decodeCorner(hash10 ^ z1Term), weightX);
    const float blendX11 = std::lerp(decodeCorner(hash01 ^ z1Term), decodeCorner(hash11 ^ z1Term), weightX);
    const float blendY0 = std::lerp(blendX00, blendX10, weightY);
    const float blendY1 = std::lerp(blendX01, blendX11, weightY);
    return std::lerp(blendY0, blendY1, weightZ);
}

[[nodiscard]] inline float referenceGpuNaturalRestWeight(const core::Vector3Double& worldPointMeters,
                                                         std::uint64_t planetSeed) noexcept {
    const float broadWave = referenceGpuEvaluateFixedTenthsNoiseSigned(worldPointMeters, 420, planetSeed, 0x52455354U);
    const float mediumWave = referenceGpuEvaluateFixedTenthsNoiseSigned(worldPointMeters, 190, planetSeed, 0x52455332U);
    const float combined = 0.5F + 0.85F * (0.72F * broadWave + 0.28F * mediumWave);
    const float normalized = std::clamp((combined - 0.26F) / (0.80F - 0.26F), 0.0F, 1.0F);
    return normalized * normalized * (3.0F - 2.0F * normalized);
}

} // namespace detail

// Verifies CPU evaluateSurfaceAnchorNaturalRestWeight matches GPU EvaluateSurfaceAnchorSlotCommon.slang across
// planetary-radius ECEF coordinates (~6,371 km) and 64-bit seeds with non-zero upper 32 bits (< 1e-5 drift).
[[nodiscard]] inline bool checkNaturalRestCpuGpuHashParityAtPlanetaryRadius() {
    constexpr std::uint64_t seeds[3] = {42ULL, 0xA5C3910712345678ULL, 0xFFFFFFFF00001337ULL};
    float maximumAbsoluteDifference = 0.0F;
    float minimumObserved = 1.0F;
    float maximumObserved = 0.0F;

    for (std::uint64_t planetSeed : seeds) {
        for (int sampleIndex = 0; sampleIndex < 96; ++sampleIndex) {
            const double angleA = static_cast<double>(sampleIndex) * 0.4173;
            const double angleB = static_cast<double>(sampleIndex) * 0.2911 - 1.1;
            const double cosineB = std::cos(angleB);
            const core::Vector3Double planetaryPoint{
                6'371'000.0 * cosineB * std::cos(angleA) + static_cast<double>(sampleIndex) * 3.17,
                6'371'000.0 * std::sin(angleB) - static_cast<double>(sampleIndex) * 1.43,
                6'371'000.0 * cosineB * std::sin(angleA) + static_cast<double>(sampleIndex) * 2.29,
            };
            const float cpuRestWeight =
                surfaceAnchorSlot::evaluateSurfaceAnchorNaturalRestWeight(planetaryPoint, planetSeed);
            const float gpuRestWeight = detail::referenceGpuNaturalRestWeight(planetaryPoint, planetSeed);
            const float absoluteDifference = std::abs(cpuRestWeight - gpuRestWeight);
            maximumAbsoluteDifference = std::max(maximumAbsoluteDifference, absoluteDifference);
            minimumObserved = std::min(minimumObserved, cpuRestWeight);
            maximumObserved = std::max(maximumObserved, cpuRestWeight);
        }
    }

    const bool parityPassed = maximumAbsoluteDifference < 1.0e-5F && (maximumObserved - minimumObserved) > 0.60F;
    std::printf("  [surface-anchor-slot] cpuGpuPcgParity maxDiff=%.2e range=[%.3f, %.3f] %s\n",
                maximumAbsoluteDifference, minimumObserved, maximumObserved, parityPassed ? "PASS" : "FAIL");
    return parityPassed;
}

} // namespace derivean::engine::test
