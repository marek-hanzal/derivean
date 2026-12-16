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

[[nodiscard]] glm::dvec3 normalizeOrDefaultDirection(glm::dvec3 direction) noexcept {
    const double directionLength = glm::length(direction);
    return (std::isfinite(directionLength) && directionLength > 0.0) ? (direction / directionLength)
                                                                     : glm::dvec3{0.0, 1.0, 0.0};
}

} // namespace

WorldSurfaceFlowTileKey quantizeWorldSurfaceFlowTileKey(std::uint64_t sourceRunIdentity,
                                                        std::uint64_t sourceMatterRevision, glm::dvec3 unitDirection,
                                                        double planetRadiusMeters, double tileStrideMeters) noexcept {
    const glm::dvec3 normalizedDirection = normalizeOrDefaultDirection(unitDirection);
    const std::uint8_t faceIndex = selectCubeFaceIndex(normalizedDirection);
    const auto& basis = cubeFaceBases[faceIndex];

    const double normalComponent = std::max(glm::dot(normalizedDirection, basis.normalAxis), 1.0e-12);
    const double horizontalAngleRadians =
        std::atan(glm::dot(normalizedDirection, basis.horizontalAxis) / normalComponent);
    const double verticalAngleRadians = std::atan(glm::dot(normalizedDirection, basis.verticalAxis) / normalComponent);

    const double safeRadius =
        (std::isfinite(planetRadiusMeters) && planetRadiusMeters > 0.0) ? planetRadiusMeters : 1.0;
    const double safeStride = (std::isfinite(tileStrideMeters) && tileStrideMeters > 0.0) ? tileStrideMeters : 1.0;
    // Half-open [k - 0.5, k + 0.5) partition guarantees every sphere coordinate has exactly one canonical owner.
    const auto horizontalIndex =
        static_cast<std::int64_t>(std::floor((horizontalAngleRadians * safeRadius) / safeStride + 0.5));
    const auto verticalIndex =
        static_cast<std::int64_t>(std::floor((verticalAngleRadians * safeRadius) / safeStride + 0.5));

    return WorldSurfaceFlowTileKey{
        .sourceRunIdentity = sourceRunIdentity,
        .sourceMatterRevision = sourceMatterRevision,
        .cubeFaceIndex = faceIndex,
        .tileHorizontalIndex = horizontalIndex,
        .tileVerticalIndex = verticalIndex,
    };
}

glm::dvec3 computeWorldSurfaceFlowTileDirectionAtFractions(const WorldSurfaceFlowTileKey& tileKey,
                                                           double horizontalFraction, double verticalFraction,
                                                           double planetRadiusMeters,
                                                           double tileStrideMeters) noexcept {
    const std::uint8_t safeFace = tileKey.cubeFaceIndex < cubeFaceBases.size() ? tileKey.cubeFaceIndex : 0U;
    const auto& basis = cubeFaceBases[safeFace];
    const double safeRadius =
        (std::isfinite(planetRadiusMeters) && planetRadiusMeters > 0.0) ? planetRadiusMeters : 1.0;
    const double safeStride = (std::isfinite(tileStrideMeters) && tileStrideMeters > 0.0) ? tileStrideMeters : 1.0;

    // Keep reconstructed tangent coordinates well away from the +/-90 degree gnomonic singularity while allowing
    // cube-face seam tiles that straddle +/-45 degrees to maintain non-degenerate cell geometry across the seam.
    constexpr double maximumProjectionAngleRadians = 0.45 * std::numbers::pi;
    const double horizontalMeters =
        (static_cast<double>(tileKey.tileHorizontalIndex) - 0.5 + horizontalFraction) * safeStride;
    const double verticalMeters =
        (static_cast<double>(tileKey.tileVerticalIndex) - 0.5 + verticalFraction) * safeStride;
    const double horizontalAngleRadians =
        std::clamp(horizontalMeters / safeRadius, -maximumProjectionAngleRadians, maximumProjectionAngleRadians);
    const double verticalAngleRadians =
        std::clamp(verticalMeters / safeRadius, -maximumProjectionAngleRadians, maximumProjectionAngleRadians);

    const glm::dvec3 direction = basis.normalAxis + std::tan(horizontalAngleRadians) * basis.horizontalAxis +
                                 std::tan(verticalAngleRadians) * basis.verticalAxis;
    return glm::normalize(direction);
}

glm::dvec3 computeWorldSurfaceFlowTileCenterDirection(const WorldSurfaceFlowTileKey& tileKey, double planetRadiusMeters,
                                                      double tileStrideMeters) noexcept {
    return computeWorldSurfaceFlowTileDirectionAtFractions(tileKey, 0.5, 0.5, planetRadiusMeters, tileStrideMeters);
}

glm::dvec3 computeWorldSurfaceFlowTileCellDirection(const WorldSurfaceFlowTileKey& tileKey, std::uint32_t row,
                                                    std::uint32_t column, std::uint32_t gridSideCells,
                                                    double planetRadiusMeters, double tileStrideMeters) noexcept {
    const double safeSide = static_cast<double>(std::max(gridSideCells, 1U));
    const double horizontalFraction = (static_cast<double>(column) + 0.5) / safeSide;
    const double verticalFraction = (static_cast<double>(row) + 0.5) / safeSide;
    return computeWorldSurfaceFlowTileDirectionAtFractions(tileKey, horizontalFraction, verticalFraction,
                                                           planetRadiusMeters, tileStrideMeters);
}

bool projectDirectionOntoWorldSurfaceFlowTile(const WorldSurfaceFlowTileKey& tileKey, glm::dvec3 unitDirection,
                                              double planetRadiusMeters, double& horizontalFractionOut,
                                              double& verticalFractionOut, double tileStrideMeters) noexcept {
    const std::uint8_t safeFace = tileKey.cubeFaceIndex < cubeFaceBases.size() ? tileKey.cubeFaceIndex : 0U;
    const auto& basis = cubeFaceBases[safeFace];
    const glm::dvec3 normalizedDirection = normalizeOrDefaultDirection(unitDirection);
    const double normalComponent = glm::dot(normalizedDirection, basis.normalAxis);
    if (!(normalComponent > 1.0e-12)) {
        return false;
    }
    const double safeRadius =
        (std::isfinite(planetRadiusMeters) && planetRadiusMeters > 0.0) ? planetRadiusMeters : 1.0;
    const double safeStride = (std::isfinite(tileStrideMeters) && tileStrideMeters > 0.0) ? tileStrideMeters : 1.0;
    const double horizontalAngleRadians =
        std::atan(glm::dot(normalizedDirection, basis.horizontalAxis) / normalComponent);
    const double verticalAngleRadians = std::atan(glm::dot(normalizedDirection, basis.verticalAxis) / normalComponent);
    horizontalFractionOut =
        (horizontalAngleRadians * safeRadius) / safeStride - (static_cast<double>(tileKey.tileHorizontalIndex) - 0.5);
    verticalFractionOut =
        (verticalAngleRadians * safeRadius) / safeStride - (static_cast<double>(tileKey.tileVerticalIndex) - 0.5);
    return true;
}

void buildCanonicalWorldTileTangentFrame(const WorldSurfaceFlowTileKey& tileKey, glm::dvec3 centerDirectionUnit,
                                         glm::dvec3& eastAxisUnitOut, glm::dvec3& southAxisUnitOut) noexcept {
    const std::uint8_t safeFace = tileKey.cubeFaceIndex < cubeFaceBases.size() ? tileKey.cubeFaceIndex : 0U;
    const auto& basis = cubeFaceBases[safeFace];
    const glm::dvec3 upAxis = normalizeOrDefaultDirection(centerDirectionUnit);
    const glm::dvec3 projectedHorizontal = basis.horizontalAxis - glm::dot(basis.horizontalAxis, upAxis) * upAxis;
    eastAxisUnitOut = glm::normalize(projectedHorizontal);
    southAxisUnitOut = glm::normalize(glm::cross(eastAxisUnitOut, upAxis));
}

void readCubeFaceBasisAxes(std::uint8_t cubeFaceIndex, glm::dvec3& normalAxisOut, glm::dvec3& horizontalAxisOut,
                           glm::dvec3& verticalAxisOut) noexcept {
    const std::uint8_t safeFace = cubeFaceIndex < cubeFaceBases.size() ? cubeFaceIndex : 0U;
    const auto& basis = cubeFaceBases[safeFace];
    normalAxisOut = basis.normalAxis;
    horizontalAxisOut = basis.horizontalAxis;
    verticalAxisOut = basis.verticalAxis;
}

void buildCanonicalLocalTangentFrame(glm::dvec3 centerDirectionUnit, glm::dvec3& eastAxisUnitOut,
                                     glm::dvec3& southAxisUnitOut) noexcept {
    const glm::dvec3 upAxis = normalizeOrDefaultDirection(centerDirectionUnit);
    const glm::dvec3 referenceAxis = std::abs(upAxis.y) < 0.92 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    eastAxisUnitOut = glm::normalize(glm::cross(referenceAxis, upAxis));
    southAxisUnitOut = glm::normalize(glm::cross(eastAxisUnitOut, upAxis));
}

} // namespace derivean::engine::surfaceFlowPatch
