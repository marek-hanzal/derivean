#pragma once

#include <bit>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::archetypeInstances {

// Compact 64-byte aligned GPU instance record shared bit-for-bit with ArchetypeInstance.vert.slang:
//   word 0: (chartEastMeters, elevationMeters, chartSouthMeters, scaleMeters)
//   word 1: (surfaceNormalChartEast, surfaceNormalChartUp, surfaceNormalChartSouth, yawRadians)
//   word 2: (linearAlbedoRed, linearAlbedoGreen, linearAlbedoBlue, roughness)
//   word 3: (temperatureKelvin, packedCategoryAndSeedSafeFloat, fadeStartDistanceMeters, fadeEndDistanceMeters)
struct alignas(16) ArchetypeInstanceGpuRecord {
    glm::vec4 chartPositionElevationAndScale{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 surfaceNormalAndYaw{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 linearAlbedoAndRoughness{0.42f, 0.42f, 0.42f, 0.85f};
    glm::vec4 temperatureSeedAndFadeParameters{288.15f, 0.0f, 100.0f, 160.0f};
};

static_assert(sizeof(ArchetypeInstanceGpuRecord) == 64U);
static_assert(alignof(ArchetypeInstanceGpuRecord) == 16U);

// Per-category instanced draw uniform payload pushed to vertex uniform slot 1.
struct alignas(16) ArchetypeInstanceBatchUniforms {
    std::uint32_t firstInstanceOffset = 0U;
    std::uint32_t categoryCode = 0U;
    float observerChartEastMeters = 0.0f;
    float observerChartSouthMeters = 0.0f;
    float observerAltitudeMeters = 0.0f;
    float reservedZero = 0.0f;
    float reservedOne = 0.0f;
    float reservedTwo = 0.0f;
};

static_assert(sizeof(ArchetypeInstanceBatchUniforms) == 32U);
static_assert(alignof(ArchetypeInstanceBatchUniforms) == 16U);

// Encodes 4-bit category code (bits 24..27) and 24-bit deterministic seed (bits 0..23) inside a strictly finite,
// non-subnormal IEEE-754 float (exponent bias in [64..79] via 0x20000000 tag) so Metal and DXIL preserve exact bits.
[[nodiscard]] constexpr float packArchetypeInstanceCategoryAndSeed(std::uint16_t categoryCode,
                                                                   std::uint64_t deterministicSeed) noexcept {
    const std::uint32_t foldedSeed = static_cast<std::uint32_t>(
        (deterministicSeed ^ (deterministicSeed >> 24U) ^ (deterministicSeed >> 48U)) & 0x00FFFFFFU);
    const std::uint32_t categoryBits = (static_cast<std::uint32_t>(categoryCode) & 0x0FU) << 24U;
    const std::uint32_t safeFiniteBits = 0x20000000U | categoryBits | foldedSeed;
    return std::bit_cast<float>(safeFiniteBits);
}

[[nodiscard]] constexpr std::uint16_t unpackArchetypeInstanceCategoryCode(float packedFloat) noexcept {
    const std::uint32_t rawBits = std::bit_cast<std::uint32_t>(packedFloat);
    return static_cast<std::uint16_t>((rawBits >> 24U) & 0x0FU);
}

[[nodiscard]] constexpr std::uint32_t unpackArchetypeInstanceSeed(float packedFloat) noexcept {
    const std::uint32_t rawBits = std::bit_cast<std::uint32_t>(packedFloat);
    return rawBits & 0x00FFFFFFU;
}

} // namespace derivean::render::archetypeInstances
