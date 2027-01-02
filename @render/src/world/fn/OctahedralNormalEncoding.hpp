#pragma once

// Canonical C++23 Cigolle et al. (JCGT 2014) octahedral unit-vector encoder/decoder matching
// @render/shader/world/OctahedralNormalEncoding.slang bit-for-bit (+Y radial-up convention, docs/credits.md).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

[[nodiscard]] inline glm::vec2 encodeOctahedralNormalSigned(const glm::vec3& unitNormal) noexcept {
    const float componentAbsoluteSum = std::abs(unitNormal.x) + std::abs(unitNormal.y) + std::abs(unitNormal.z);
    if (!(componentAbsoluteSum > 1.0e-7f) || !std::isfinite(componentAbsoluteSum)) {
        return {0.0f, 0.0f};
    }
    const glm::vec3 projected = unitNormal / componentAbsoluteSum;
    glm::vec2 octahedralCoordinate{projected.x, projected.z};
    if (projected.y < 0.0f) {
        octahedralCoordinate = {
            (1.0f - std::abs(octahedralCoordinate.y)) * (octahedralCoordinate.x >= 0.0f ? 1.0f : -1.0f),
            (1.0f - std::abs(octahedralCoordinate.x)) * (octahedralCoordinate.y >= 0.0f ? 1.0f : -1.0f),
        };
    }
    return {
        std::clamp(octahedralCoordinate.x, -1.0f, 1.0f),
        std::clamp(octahedralCoordinate.y, -1.0f, 1.0f),
    };
}

[[nodiscard]] inline glm::vec3 decodeOctahedralNormalSigned(const glm::vec2& octahedralCoordinate) noexcept {
    const float clampedX = std::clamp(octahedralCoordinate.x, -1.0f, 1.0f);
    const float clampedY = std::clamp(octahedralCoordinate.y, -1.0f, 1.0f);
    glm::vec3 normal{clampedX, 1.0f - std::abs(clampedX) - std::abs(clampedY), clampedY};
    if (normal.y < 0.0f) {
        const float foldedX = (1.0f - std::abs(normal.z)) * (normal.x >= 0.0f ? 1.0f : -1.0f);
        const float foldedZ = (1.0f - std::abs(normal.x)) * (normal.z >= 0.0f ? 1.0f : -1.0f);
        normal.x = foldedX;
        normal.z = foldedZ;
    }
    const float lengthSquared = glm::dot(normal, normal);
    return lengthSquared > 1.0e-12f ? (normal / std::sqrt(lengthSquared)) : glm::vec3{0.0f, 1.0f, 0.0f};
}

[[nodiscard]] inline std::uint32_t packOctahedralNormalSnorm16x2(const glm::vec3& unitNormal) noexcept {
    const glm::vec2 octahedralCoordinate = encodeOctahedralNormalSigned(unitNormal);
    const auto quantizedX = static_cast<std::int32_t>(std::lround(octahedralCoordinate.x * 32767.0f));
    const auto quantizedY = static_cast<std::int32_t>(std::lround(octahedralCoordinate.y * 32767.0f));
    return (static_cast<std::uint32_t>(quantizedX) & 0xFFFFU) |
           ((static_cast<std::uint32_t>(quantizedY) & 0xFFFFU) << 16U);
}

[[nodiscard]] inline glm::vec3 unpackOctahedralNormalSnorm16x2(std::uint32_t packedNormalWord) noexcept {
    const auto signedX = static_cast<std::int16_t>(packedNormalWord & 0xFFFFU);
    const auto signedY = static_cast<std::int16_t>((packedNormalWord >> 16U) & 0xFFFFU);
    return decodeOctahedralNormalSigned(
        {static_cast<float>(signedX) * (1.0f / 32767.0f), static_cast<float>(signedY) * (1.0f / 32767.0f)});
}

[[nodiscard]] inline std::uint32_t packOctahedralNormalSnorm8x2(const glm::vec3& unitNormal) noexcept {
    const glm::vec2 octahedralCoordinate = encodeOctahedralNormalSigned(unitNormal);
    const auto quantizedX = static_cast<std::int32_t>(std::lround(octahedralCoordinate.x * 127.0f));
    const auto quantizedY = static_cast<std::int32_t>(std::lround(octahedralCoordinate.y * 127.0f));
    return (static_cast<std::uint32_t>(quantizedX) & 0xFFU) | ((static_cast<std::uint32_t>(quantizedY) & 0xFFU) << 8U);
}

[[nodiscard]] inline glm::vec3 unpackOctahedralNormalSnorm8x2(std::uint32_t packedLowSixteenBits) noexcept {
    const auto signedX = static_cast<std::int8_t>(packedLowSixteenBits & 0xFFU);
    const auto signedY = static_cast<std::int8_t>((packedLowSixteenBits >> 8U) & 0xFFU);
    return decodeOctahedralNormalSigned(
        {static_cast<float>(signedX) * (1.0f / 127.0f), static_cast<float>(signedY) * (1.0f / 127.0f)});
}

[[nodiscard]] inline glm::vec3 decodeOctahedralNormalUnorm8x2Bytes(std::uint8_t redByte,
                                                                   std::uint8_t greenByte) noexcept {
    return decodeOctahedralNormalSigned({
        (static_cast<float>(redByte) * (1.0f / 255.0f)) * 2.0f - 1.0f,
        (static_cast<float>(greenByte) * (1.0f / 255.0f)) * 2.0f - 1.0f,
    });
}

} // namespace derivean::render::world
