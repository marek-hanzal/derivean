#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceFlowPatch {
namespace {

struct CubeFaceBasis {
    glm::dvec3 normalAxis;
    glm::dvec3 horizontalAxis;
    glm::dvec3 verticalAxis;
};

constexpr std::array<CubeFaceBasis, 6> cubeFaceBases{{
    {.normalAxis = {1.0, 0.0, 0.0}, .horizontalAxis = {0.0, 0.0, -1.0}, .verticalAxis = {0.0, -1.0, 0.0}},
    {.normalAxis = {-1.0, 0.0, 0.0}, .horizontalAxis = {0.0, 0.0, 1.0}, .verticalAxis = {0.0, -1.0, 0.0}},
    {.normalAxis = {0.0, 1.0, 0.0}, .horizontalAxis = {1.0, 0.0, 0.0}, .verticalAxis = {0.0, 0.0, 1.0}},
    {.normalAxis = {0.0, -1.0, 0.0}, .horizontalAxis = {1.0, 0.0, 0.0}, .verticalAxis = {0.0, 0.0, -1.0}},
    {.normalAxis = {0.0, 0.0, 1.0}, .horizontalAxis = {1.0, 0.0, 0.0}, .verticalAxis = {0.0, -1.0, 0.0}},
    {.normalAxis = {0.0, 0.0, -1.0}, .horizontalAxis = {-1.0, 0.0, 0.0}, .verticalAxis = {0.0, -1.0, 0.0}},
}};

[[nodiscard]] std::uint8_t selectCubeFaceIndex(glm::dvec3 direction) noexcept {
    const double absoluteX = std::abs(direction.x);
    const double absoluteY = std::abs(direction.y);
    const double absoluteZ = std::abs(direction.z);
    if (absoluteX >= absoluteY && absoluteX >= absoluteZ) {
        return direction.x >= 0.0 ? 0U : 1U;
    }
    if (absoluteY >= absoluteZ) {
        return direction.y >= 0.0 ? 2U : 3U;
    }
    return direction.z >= 0.0 ? 4U : 5U;
}

} // namespace

WorldSurfaceFlowTileKey quantizeWorldSurfaceFlowTileKey(std::uint64_t sourceRunIdentity,
                                                        std::uint64_t sourceMatterRevision, glm::dvec3 unitDirection,
                                                        double planetRadiusMeters, double tileStrideMeters) noexcept {
    const double directionLength = glm::length(unitDirection);
    const glm::dvec3 normalizedDirection = (std::isfinite(directionLength) && directionLength > 0.0)
                                               ? (unitDirection / directionLength)
                                               : glm::dvec3{0.0, 1.0, 0.0};
    const std::uint8_t faceIndex = selectCubeFaceIndex(normalizedDirection);
    const auto& basis = cubeFaceBases[faceIndex];

    const double normalComponent = std::max(glm::dot(normalizedDirection, basis.normalAxis), 1.0e-12);
    const double horizontalAngleRadians =
        std::atan(glm::dot(normalizedDirection, basis.horizontalAxis) / normalComponent);
    const double verticalAngleRadians = std::atan(glm::dot(normalizedDirection, basis.verticalAxis) / normalComponent);

    const double safeRadius =
        (std::isfinite(planetRadiusMeters) && planetRadiusMeters > 0.0) ? planetRadiusMeters : 1.0;
    const double safeStride = (std::isfinite(tileStrideMeters) && tileStrideMeters > 0.0) ? tileStrideMeters : 1.0;
    const auto horizontalIndex =
        static_cast<std::int64_t>(std::llround((horizontalAngleRadians * safeRadius) / safeStride));
    const auto verticalIndex =
        static_cast<std::int64_t>(std::llround((verticalAngleRadians * safeRadius) / safeStride));

    return WorldSurfaceFlowTileKey{
        .sourceRunIdentity = sourceRunIdentity,
        .sourceMatterRevision = sourceMatterRevision,
        .cubeFaceIndex = faceIndex,
        .tileHorizontalIndex = horizontalIndex,
        .tileVerticalIndex = verticalIndex,
    };
}

glm::dvec3 computeWorldSurfaceFlowTileCenterDirection(const WorldSurfaceFlowTileKey& tileKey, double planetRadiusMeters,
                                                      double tileStrideMeters) noexcept {
    const std::uint8_t safeFace = tileKey.cubeFaceIndex < cubeFaceBases.size() ? tileKey.cubeFaceIndex : 0U;
    const auto& basis = cubeFaceBases[safeFace];
    const double safeRadius =
        (std::isfinite(planetRadiusMeters) && planetRadiusMeters > 0.0) ? planetRadiusMeters : 1.0;
    const double safeStride = (std::isfinite(tileStrideMeters) && tileStrideMeters > 0.0) ? tileStrideMeters : 1.0;

    // Keep reconstructed centers strictly inside the owning cube face so quantize(center(key)) == key.
    constexpr double maximumFaceAngleRadians = 0.25 * std::numbers::pi - 1.0e-9;
    const double horizontalAngleRadians =
        std::clamp((static_cast<double>(tileKey.tileHorizontalIndex) * safeStride) / safeRadius,
                   -maximumFaceAngleRadians, maximumFaceAngleRadians);
    const double verticalAngleRadians =
        std::clamp((static_cast<double>(tileKey.tileVerticalIndex) * safeStride) / safeRadius, -maximumFaceAngleRadians,
                   maximumFaceAngleRadians);

    const glm::dvec3 direction = basis.normalAxis + std::tan(horizontalAngleRadians) * basis.horizontalAxis +
                                 std::tan(verticalAngleRadians) * basis.verticalAxis;
    return glm::normalize(direction);
}

void buildCanonicalLocalTangentFrame(glm::dvec3 centerDirectionUnit, glm::dvec3& eastAxisUnitOut,
                                     glm::dvec3& southAxisUnitOut) noexcept {
    const glm::dvec3 upAxis = glm::normalize(centerDirectionUnit);
    const glm::dvec3 referenceAxis = std::abs(upAxis.y) < 0.92 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    eastAxisUnitOut = glm::normalize(glm::cross(referenceAxis, upAxis));
    southAxisUnitOut = glm::normalize(glm::cross(eastAxisUnitOut, upAxis));
}

} // namespace derivean::engine::surfaceFlowPatch
