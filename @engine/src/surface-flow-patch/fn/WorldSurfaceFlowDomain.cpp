#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] constexpr std::int64_t floorDivide(std::int64_t dividend, std::int64_t divisor) noexcept {
    if (dividend >= 0) {
        return dividend / divisor;
    }
    return -((-dividend + divisor - 1) / divisor);
}

[[nodiscard]] FixedSurfaceFlowTileKeyBuffer resolveCanonicalDomainFixedBuffer(const WorldSurfaceFlowTileKey& tileKey,
                                                                              double planetRadiusMeters,
                                                                              double tileStrideMeters) noexcept {
    FixedSurfaceFlowTileKeyBuffer buffer{};
    const std::int64_t maximumIndex = maximumCubeFaceTileIndex(planetRadiusMeters, tileStrideMeters);
    const std::int64_t absoluteHorizontal = std::abs(tileKey.tileHorizontalIndex);
    const std::int64_t absoluteVertical = std::abs(tileKey.tileVerticalIndex);
    if (tileKey.cubeFaceIndex >= 6U || absoluteHorizontal > maximumIndex || absoluteVertical > maximumIndex) {
        buffer.keys[0U] = tileKey;
        buffer.count = 1U;
        return buffer;
    }

    if (absoluteHorizontal < maximumIndex && absoluteVertical < maximumIndex) {
        const std::int64_t domainHorizontal =
            floorDivide(tileKey.tileHorizontalIndex + 1, defaultLocalFlowDomainSideTiles);
        const std::int64_t domainVertical = floorDivide(tileKey.tileVerticalIndex + 1, defaultLocalFlowDomainSideTiles);
        const std::int64_t interiorLimit = maximumIndex - 1;
        const std::int64_t horizontalBegin =
            std::max(-interiorLimit, domainHorizontal * defaultLocalFlowDomainSideTiles - 1);
        const std::int64_t horizontalEnd =
            std::min(interiorLimit, domainHorizontal * defaultLocalFlowDomainSideTiles + 1);
        const std::int64_t verticalBegin =
            std::max(-interiorLimit, domainVertical * defaultLocalFlowDomainSideTiles - 1);
        const std::int64_t verticalEnd = std::min(interiorLimit, domainVertical * defaultLocalFlowDomainSideTiles + 1);
        for (std::int64_t horizontal = horizontalBegin; horizontal <= horizontalEnd; ++horizontal) {
            for (std::int64_t vertical = verticalBegin; vertical <= verticalEnd; ++vertical) {
                WorldSurfaceFlowTileKey member = tileKey;
                member.tileHorizontalIndex = horizontal;
                member.tileVerticalIndex = vertical;
                buffer.keys[buffer.count++] = member;
            }
        }
    } else if (absoluteHorizontal == maximumIndex && absoluteVertical == maximumIndex) {
        glm::dvec3 normalAxis{};
        glm::dvec3 horizontalAxis{};
        glm::dvec3 verticalAxis{};
        readCubeFaceBasisAxes(tileKey.cubeFaceIndex, normalAxis, horizontalAxis, verticalAxis);
        const glm::dvec3 cornerDirection = normalAxis +
                                           (tileKey.tileHorizontalIndex > 0 ? horizontalAxis : -horizontalAxis) +
                                           (tileKey.tileVerticalIndex > 0 ? verticalAxis : -verticalAxis);
        for (std::uint8_t faceIndex = 0U; faceIndex < 6U; ++faceIndex) {
            glm::dvec3 candidateNormal{};
            glm::dvec3 candidateHorizontal{};
            glm::dvec3 candidateVertical{};
            readCubeFaceBasisAxes(faceIndex, candidateNormal, candidateHorizontal, candidateVertical);
            if (glm::dot(candidateNormal, cornerDirection) <= 0.5) {
                continue;
            }
            WorldSurfaceFlowTileKey member = tileKey;
            member.cubeFaceIndex = faceIndex;
            member.tileHorizontalIndex =
                glm::dot(candidateHorizontal, cornerDirection) >= 0.0 ? maximumIndex : -maximumIndex;
            member.tileVerticalIndex =
                glm::dot(candidateVertical, cornerDirection) >= 0.0 ? maximumIndex : -maximumIndex;
            buffer.keys[buffer.count++] = member;
        }
    } else {
        const TileBorderSide edgeSide =
            (tileKey.tileHorizontalIndex == -maximumIndex)
                ? TileBorderSide::West
                : ((tileKey.tileHorizontalIndex == maximumIndex)
                       ? TileBorderSide::East
                       : ((tileKey.tileVerticalIndex == -maximumIndex) ? TileBorderSide::North
                                                                       : TileBorderSide::South));
        const CrossFaceNeighborMapping partner = resolveCrossFaceBorderNeighbor(tileKey, edgeSide, maximumIndex);
        buffer.keys[0U] = tileKey;
        buffer.keys[1U] = partner.neighborKey;
        buffer.count = 2U;
    }

    auto* const beginIterator = buffer.keys.data();
    auto* const endIterator = beginIterator + buffer.count;
    std::sort(beginIterator, endIterator);
    buffer.count = static_cast<std::size_t>(std::unique(beginIterator, endIterator) - beginIterator);
    return buffer;
}

} // namespace

std::int64_t maximumCubeFaceTileIndex(double planetRadiusMeters, double tileStrideMeters) noexcept {
    const double safeRadius =
        (std::isfinite(planetRadiusMeters) && planetRadiusMeters > 0.0) ? planetRadiusMeters : 1.0;
    const double safeStride = (std::isfinite(tileStrideMeters) && tileStrideMeters > 0.0) ? tileStrideMeters : 1.0;
    const auto computed =
        static_cast<std::int64_t>(std::floor((0.25 * std::numbers::pi * safeRadius) / safeStride + 0.5));
    return std::max<std::int64_t>(1, computed);
}

FixedSurfaceFlowTileKeyBuffer resolveCanonicalDomainTileKeysFixed(const WorldSurfaceFlowTileKey& tileKey,
                                                                  double planetRadiusMeters,
                                                                  double tileStrideMeters) noexcept {
    return resolveCanonicalDomainFixedBuffer(tileKey, planetRadiusMeters, tileStrideMeters);
}

std::vector<WorldSurfaceFlowTileKey> resolveCanonicalDomainTileKeys(const WorldSurfaceFlowTileKey& tileKey,
                                                                    double planetRadiusMeters,
                                                                    double tileStrideMeters) {
    const FixedSurfaceFlowTileKeyBuffer buffer =
        resolveCanonicalDomainFixedBuffer(tileKey, planetRadiusMeters, tileStrideMeters);
    return {buffer.keys.begin(), buffer.keys.begin() + static_cast<std::ptrdiff_t>(buffer.count)};
}

WorldSurfaceFlowTileKey canonicalDomainIdentityKey(const WorldSurfaceFlowTileKey& tileKey, double planetRadiusMeters,
                                                   double tileStrideMeters) noexcept {
    const FixedSurfaceFlowTileKeyBuffer buffer =
        resolveCanonicalDomainFixedBuffer(tileKey, planetRadiusMeters, tileStrideMeters);
    return buffer.count > 0U ? buffer.keys[0U] : tileKey;
}

bool areTilesInSameCanonicalDomain(const WorldSurfaceFlowTileKey& firstKey, const WorldSurfaceFlowTileKey& secondKey,
                                   double planetRadiusMeters, double tileStrideMeters) noexcept {
    if (firstKey.sourceRunIdentity != secondKey.sourceRunIdentity ||
        firstKey.sourceMatterRevision != secondKey.sourceMatterRevision) {
        return false;
    }
    return canonicalDomainIdentityKey(firstKey, planetRadiusMeters, tileStrideMeters) ==
           canonicalDomainIdentityKey(secondKey, planetRadiusMeters, tileStrideMeters);
}

} // namespace derivean::engine::surfaceFlowPatch
