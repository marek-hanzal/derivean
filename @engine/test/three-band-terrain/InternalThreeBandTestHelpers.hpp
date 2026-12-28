#pragma once

#include "analytical-contouring/schema/AnalyticalConvexSolid.hpp"

#include <bit>
#include <cstdint>
#include <glm/vec3.hpp>
#include <tuple>

namespace derivean::engine::test::threeBandDetail {

#if defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer) || __has_feature(undefined_behavior_sanitizer)
inline constexpr bool enforceReleaseLatencyBudget = false;
#else
inline constexpr bool enforceReleaseLatencyBudget = true;
#endif
#elif defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
inline constexpr bool enforceReleaseLatencyBudget = false;
#else
inline constexpr bool enforceReleaseLatencyBudget = true;
#endif

struct QuantizedPositionKey {
    std::uint32_t eastBits = 0U;
    std::uint32_t elevationBits = 0U;
    std::uint32_t southBits = 0U;

    [[nodiscard]] bool operator<(const QuantizedPositionKey& other) const noexcept {
        return std::tie(eastBits, elevationBits, southBits) <
               std::tie(other.eastBits, other.elevationBits, other.southBits);
    }

    [[nodiscard]] bool operator==(const QuantizedPositionKey& other) const noexcept = default;
};

[[nodiscard]] inline QuantizedPositionKey encodeVertexPosition(glm::vec3 positionMeters) noexcept {
    const auto encodeFloat = [](float value) noexcept {
        return value == 0.0f ? 0U : std::bit_cast<std::uint32_t>(value);
    };
    return QuantizedPositionKey{
        .eastBits = encodeFloat(positionMeters.x),
        .elevationBits = encodeFloat(positionMeters.y),
        .southBits = encodeFloat(positionMeters.z),
    };
}

[[nodiscard]] inline analyticalContouring::AnalyticalConvexSolid makeAxisAlignedBoxSolid(glm::dvec3 lowerMeters,
                                                                                         glm::dvec3 upperMeters) {
    using analyticalContouring::AnalyticalConvexSolid;
    using analyticalContouring::AnalyticalHalfSpacePlane;
    return AnalyticalConvexSolid{
        .boundaryPlanes =
            {
                AnalyticalHalfSpacePlane{.anchorPointMeters = upperMeters, .outwardUnitNormal = {1.0, 0.0, 0.0}},
                AnalyticalHalfSpacePlane{.anchorPointMeters = lowerMeters, .outwardUnitNormal = {-1.0, 0.0, 0.0}},
                AnalyticalHalfSpacePlane{.anchorPointMeters = upperMeters, .outwardUnitNormal = {0.0, 1.0, 0.0}},
                AnalyticalHalfSpacePlane{.anchorPointMeters = lowerMeters, .outwardUnitNormal = {0.0, -1.0, 0.0}},
                AnalyticalHalfSpacePlane{.anchorPointMeters = upperMeters, .outwardUnitNormal = {0.0, 0.0, 1.0}},
                AnalyticalHalfSpacePlane{.anchorPointMeters = lowerMeters, .outwardUnitNormal = {0.0, 0.0, -1.0}},
            },
    };
}

} // namespace derivean::engine::test::threeBandDetail
