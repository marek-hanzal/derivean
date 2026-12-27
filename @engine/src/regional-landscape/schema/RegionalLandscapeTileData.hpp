#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::engine::regionalLandscape {

[[nodiscard]] inline std::uint16_t packRegionalUnitWeight(double unitWeight) noexcept {
    const double clamped = std::isfinite(unitWeight) ? std::clamp(unitWeight, 0.0, 1.0) : 0.0;
    return static_cast<std::uint16_t>(std::lround(clamped * 65'535.0));
}

[[nodiscard]] inline float unpackRegionalUnitWeight(std::uint16_t packedWeight) noexcept {
    constexpr float inverseMaximum = 1.0f / 65'535.0f;
    return static_cast<float>(packedWeight) * inverseMaximum;
}

// Compact 48-byte solved node storing full-precision float elevation deltas and depths plus 16-bit unit material
// weights.
struct alignas(16) RegionalLandscapeNode {
    float elevationDeltaMeters = 0.0f;
    float constructiveVolcanicDeltaMeters = 0.0f;
    float fluvialIncisionDeltaMeters = 0.0f;
    float glacialReliefDeltaMeters = 0.0f;
    float drainageAreaLog = 0.0f;
    float sedimentAlluviumDepthMeters = 0.0f;
    float talusDepthMeters = 0.0f;
    float lakeWaterDepthMeters = 0.0f;
    std::uint16_t exposedBedrockResistanceNormalized = 32'768U;
    std::uint16_t exposedBedrockWeightNormalized = 0U;
    std::uint16_t valleyChannelWeightNormalized = 0U;
    std::uint16_t faultFractureWeightNormalized = 0U;
    std::uint16_t glacialTroughWeightNormalized = 0U;
    std::uint16_t volcanicConeWeightNormalized = 0U;
    std::uint16_t volcanicCalderaWeightNormalized = 0U;
    // 0 = dry node; >= 1 indexes (lakeBasinIndexPlusOne - 1) in
    // RegionalLandscapeTileData::lakeBasinSurfaceElevationsMeters.
    std::uint16_t lakeBasinIndexPlusOne = 0U;
};

static_assert(sizeof(RegionalLandscapeNode) == 48U);

// Immutable cached solved regional tile (224x224 nodes = 160x160 core + 32-cell apron on each side).
// When uniformZero is true, nodes remains empty to minimize memory across abyssal ocean and molten magma domains.
struct RegionalLandscapeTileData {
    bool uniformZero = true;
    std::uint32_t gridSide = 0U;
    std::uint32_t coreOffset = 0U;
    std::uint32_t coreCells = 0U;
    double nodeSpacingMeters = 0.0;
    std::vector<RegionalLandscapeNode> nodes;
    std::vector<float> lakeBasinSurfaceElevationsMeters;
};

} // namespace derivean::engine::regionalLandscape
