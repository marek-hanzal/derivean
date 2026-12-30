#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceExplorer {

// Compact 48 x 32 x 48 @ 0.5 m (73,728 binary16 samples = 144 KiB) GPU-evaluated signed-distance collision bubble
// covering 24 x 16 x 24 m around the walking player with zero C++ VolumeStack mirror.
inline constexpr std::uint32_t localCollisionFieldSamplesX = 48U;
inline constexpr std::uint32_t localCollisionFieldSamplesY = 32U;
inline constexpr std::uint32_t localCollisionFieldSamplesZ = 48U;
inline constexpr std::uint32_t localCollisionFieldTotalSampleCount =
    localCollisionFieldSamplesX * localCollisionFieldSamplesY * localCollisionFieldSamplesZ;
inline constexpr std::size_t localCollisionFieldByteSize =
    static_cast<std::size_t>(localCollisionFieldTotalSampleCount) * sizeof(std::uint16_t);
inline constexpr double localCollisionFieldVoxelSpacingMeters = 0.5;
inline constexpr double localCollisionFieldExtentEastMeters =
    static_cast<double>(localCollisionFieldSamplesX - 1U) * localCollisionFieldVoxelSpacingMeters;
inline constexpr double localCollisionFieldExtentElevationMeters =
    static_cast<double>(localCollisionFieldSamplesY - 1U) * localCollisionFieldVoxelSpacingMeters;
inline constexpr double localCollisionFieldExtentSouthMeters =
    static_cast<double>(localCollisionFieldSamplesZ - 1U) * localCollisionFieldVoxelSpacingMeters;
inline constexpr double localCollisionFieldPrefetchTriggerMeters = 4.5;

static_assert(localCollisionFieldTotalSampleCount == 73'728U);
static_assert(localCollisionFieldByteSize == 147'456U);

// Exact IEEE-754 binary16 <-> binary32 conversion (zero hardware F16C assumption, 100% portable C++23).
[[nodiscard]] inline float decodeBinary16ToFloat(std::uint16_t halfBits) noexcept {
    const std::uint32_t rawBits = static_cast<std::uint32_t>(halfBits);
    const std::uint32_t signBit = (rawBits & 0x8000U) << 16U;
    const std::uint32_t exponent = (rawBits >> 10U) & 0x1FU;
    const std::uint32_t mantissa = rawBits & 0x03FFU;
    if (exponent == 0U) {
        if (mantissa == 0U) {
            return std::bit_cast<float>(signBit);
        }
        float normalized = std::ldexp(static_cast<float>(mantissa), -24);
        return (signBit != 0U) ? -normalized : normalized;
    }
    if (exponent == 31U) {
        const std::uint32_t infinityOrNan = signBit | 0x7F800000U | (mantissa << 13U);
        return std::bit_cast<float>(infinityOrNan);
    }
    const std::uint32_t floatBits = signBit | ((exponent + 112U) << 23U) | (mantissa << 13U);
    return std::bit_cast<float>(floatBits);
}

[[nodiscard]] inline std::uint16_t encodeFloatToBinary16(float value) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(value);
    const std::uint16_t signBit = static_cast<std::uint16_t>((bits >> 16U) & 0x8000U);
    const std::int32_t exponent = static_cast<std::int32_t>((bits >> 23U) & 0xFFU) - 127 + 15;
    const std::uint32_t mantissa = bits & 0x007FFFFFU;
    if (exponent <= 0) {
        if (exponent < -10) {
            return signBit;
        }
        const std::uint32_t shifted = (mantissa | 0x00800000U) >> static_cast<std::uint32_t>(14 - exponent);
        return static_cast<std::uint16_t>(signBit | ((shifted + 1U) >> 1U));
    }
    if (exponent >= 31) {
        return static_cast<std::uint16_t>(signBit | 0x7BFFU);
    }
    const std::uint32_t rounded = ((mantissa + 0x00001000U) >> 13U);
    if (rounded == 0x0400U) {
        return static_cast<std::uint16_t>(signBit | (static_cast<std::uint32_t>(exponent + 1) << 10U));
    }
    return static_cast<std::uint16_t>(signBit | (static_cast<std::uint32_t>(exponent) << 10U) | rounded);
}

struct LocalSignedDistanceCollisionField {
    glm::dvec3 originChartMeters{0.0, 0.0, 0.0};
    glm::dvec3 chartUp{0.0, 1.0, 0.0};
    glm::dvec3 chartEast{1.0, 0.0, 0.0};
    double planetRadiusMeters = 0.0;
    double voxelSpacingMeters = localCollisionFieldVoxelSpacingMeters;
    std::uint32_t samplesX = localCollisionFieldSamplesX;
    std::uint32_t samplesY = localCollisionFieldSamplesY;
    std::uint32_t samplesZ = localCollisionFieldSamplesZ;
    std::uint64_t fieldRevision = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t liveOverlayRevision = 0U;
    std::vector<std::uint16_t> signedDistanceHalfValues;
    bool valid = false;

    [[nodiscard]] std::size_t expectedSampleCount() const noexcept {
        return static_cast<std::size_t>(samplesX) * static_cast<std::size_t>(samplesY) *
               static_cast<std::size_t>(samplesZ);
    }

    [[nodiscard]] bool isReady() const noexcept {
        return valid && samplesX >= 2U && samplesY >= 2U && samplesZ >= 2U && voxelSpacingMeters > 1.0e-4 &&
               signedDistanceHalfValues.size() == expectedSampleCount();
    }

    [[nodiscard]] bool matchesContext(const glm::dvec3& expectedChartUp, const glm::dvec3& expectedChartEast,
                                      double expectedPlanetRadiusMeters, std::uint64_t expectedSourceMatterRevision,
                                      std::uint64_t expectedLiveOverlayRevision) const noexcept {
        if (!isReady()) {
            return false;
        }
        if (planetRadiusMeters > 0.0 && std::abs(planetRadiusMeters - expectedPlanetRadiusMeters) > 1.0) {
            return false;
        }
        if (glm::dot(chartUp, expectedChartUp) < 1.0 - 1.0e-12 ||
            glm::dot(chartEast, expectedChartEast) < 1.0 - 1.0e-12) {
            return false;
        }
        return sourceMatterRevision == expectedSourceMatterRevision &&
               liveOverlayRevision == expectedLiveOverlayRevision;
    }

    [[nodiscard]] float sampleGridCornerMeters(std::uint32_t indexX, std::uint32_t indexY,
                                               std::uint32_t indexZ) const noexcept {
        const std::size_t flatIndex =
            (static_cast<std::size_t>(indexZ) * static_cast<std::size_t>(samplesY) + static_cast<std::size_t>(indexY)) *
                static_cast<std::size_t>(samplesX) +
            static_cast<std::size_t>(indexX);
        return decodeBinary16ToFloat(signedDistanceHalfValues[flatIndex]);
    }

    [[nodiscard]] bool containsChartPoint(glm::dvec3 chartPointMeters, double marginMeters = 1.5) const noexcept {
        if (!isReady()) {
            return false;
        }
        const glm::dvec3 local = chartPointMeters - originChartMeters;
        const double maximumEast = static_cast<double>(samplesX - 1U) * voxelSpacingMeters;
        const double maximumElevation = static_cast<double>(samplesY - 1U) * voxelSpacingMeters;
        const double maximumSouth = static_cast<double>(samplesZ - 1U) * voxelSpacingMeters;
        return local.x >= marginMeters && local.x <= maximumEast - marginMeters && local.y >= marginMeters &&
               local.y <= maximumElevation - marginMeters && local.z >= marginMeters &&
               local.z <= maximumSouth - marginMeters;
    }

    [[nodiscard]] double sampleSignedDistanceMeters(glm::dvec3 chartPointMeters) const noexcept {
        if (!isReady()) {
            return 1.0;
        }
        const glm::dvec3 gridCoordinate = (chartPointMeters - originChartMeters) / voxelSpacingMeters;
        const double clampedX = std::clamp(gridCoordinate.x, 0.0, static_cast<double>(samplesX - 1U) - 1.0e-6);
        const double clampedY = std::clamp(gridCoordinate.y, 0.0, static_cast<double>(samplesY - 1U) - 1.0e-6);
        const double clampedZ = std::clamp(gridCoordinate.z, 0.0, static_cast<double>(samplesZ - 1U) - 1.0e-6);
        const auto cellX = static_cast<std::uint32_t>(std::floor(clampedX));
        const auto cellY = static_cast<std::uint32_t>(std::floor(clampedY));
        const auto cellZ = static_cast<std::uint32_t>(std::floor(clampedZ));
        const double fractionX = clampedX - static_cast<double>(cellX);
        const double fractionY = clampedY - static_cast<double>(cellY);
        const double fractionZ = clampedZ - static_cast<double>(cellZ);

        const double value000 = static_cast<double>(sampleGridCornerMeters(cellX, cellY, cellZ));
        const double value100 = static_cast<double>(sampleGridCornerMeters(cellX + 1U, cellY, cellZ));
        const double value010 = static_cast<double>(sampleGridCornerMeters(cellX, cellY + 1U, cellZ));
        const double value110 = static_cast<double>(sampleGridCornerMeters(cellX + 1U, cellY + 1U, cellZ));
        const double value001 = static_cast<double>(sampleGridCornerMeters(cellX, cellY, cellZ + 1U));
        const double value101 = static_cast<double>(sampleGridCornerMeters(cellX + 1U, cellY, cellZ + 1U));
        const double value011 = static_cast<double>(sampleGridCornerMeters(cellX, cellY + 1U, cellZ + 1U));
        const double value111 = static_cast<double>(sampleGridCornerMeters(cellX + 1U, cellY + 1U, cellZ + 1U));

        const double x00 = std::lerp(value000, value100, fractionX);
        const double x10 = std::lerp(value010, value110, fractionX);
        const double x01 = std::lerp(value001, value101, fractionX);
        const double x11 = std::lerp(value011, value111, fractionX);
        return std::lerp(std::lerp(x00, x10, fractionY), std::lerp(x01, x11, fractionY), fractionZ);
    }
};

} // namespace derivean::engine::surfaceExplorer
