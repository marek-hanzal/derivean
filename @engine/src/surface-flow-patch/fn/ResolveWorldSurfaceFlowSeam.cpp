#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"

#include <array>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::uint8_t findCubeFaceIndexByNormal(glm::dvec3 targetNormalAxis) noexcept {
    for (std::uint8_t faceIndex = 0U; faceIndex < 6U; ++faceIndex) {
        glm::dvec3 normalAxis{};
        glm::dvec3 horizontalAxis{};
        glm::dvec3 verticalAxis{};
        readCubeFaceBasisAxes(faceIndex, normalAxis, horizontalAxis, verticalAxis);
        if (glm::dot(normalAxis, targetNormalAxis) > 0.5) {
            return faceIndex;
        }
    }
    return 0U;
}

} // namespace

CrossFaceNeighborMapping resolveCrossFaceBorderNeighbor(const WorldSurfaceFlowTileKey& tileKey,
                                                        TileBorderSide borderSide, std::int64_t maximumIndex) noexcept {
    glm::dvec3 firstNormal{};
    glm::dvec3 firstHorizontal{};
    glm::dvec3 firstVertical{};
    readCubeFaceBasisAxes(tileKey.cubeFaceIndex, firstNormal, firstHorizontal, firstVertical);

    glm::dvec3 outwardNormal{};
    glm::dvec3 firstAlongAxis{};
    std::int64_t firstAlongIndex = 0;
    switch (borderSide) {
    case TileBorderSide::West:
        outwardNormal = -firstHorizontal;
        firstAlongAxis = firstVertical;
        firstAlongIndex = tileKey.tileVerticalIndex;
        break;
    case TileBorderSide::East:
        outwardNormal = firstHorizontal;
        firstAlongAxis = firstVertical;
        firstAlongIndex = tileKey.tileVerticalIndex;
        break;
    case TileBorderSide::North:
        outwardNormal = -firstVertical;
        firstAlongAxis = firstHorizontal;
        firstAlongIndex = tileKey.tileHorizontalIndex;
        break;
    case TileBorderSide::South:
        outwardNormal = firstVertical;
        firstAlongAxis = firstHorizontal;
        firstAlongIndex = tileKey.tileHorizontalIndex;
        break;
    }

    const std::uint8_t secondFaceIndex = findCubeFaceIndexByNormal(outwardNormal);
    glm::dvec3 secondNormal{};
    glm::dvec3 secondHorizontal{};
    glm::dvec3 secondVertical{};
    readCubeFaceBasisAxes(secondFaceIndex, secondNormal, secondHorizontal, secondVertical);

    const double horizontalProjection = glm::dot(firstNormal, secondHorizontal);
    const double verticalProjection = glm::dot(firstNormal, secondVertical);

    TileBorderSide secondBorderSide = TileBorderSide::North;
    std::int64_t secondFixedIndex = -maximumIndex;
    glm::dvec3 secondAlongAxis = secondHorizontal;
    bool secondFixedIsHorizontal = false;
    if (horizontalProjection > 0.5) {
        secondBorderSide = TileBorderSide::East;
        secondFixedIndex = maximumIndex;
        secondAlongAxis = secondVertical;
        secondFixedIsHorizontal = true;
    } else if (horizontalProjection < -0.5) {
        secondBorderSide = TileBorderSide::West;
        secondFixedIndex = -maximumIndex;
        secondAlongAxis = secondVertical;
        secondFixedIsHorizontal = true;
    } else if (verticalProjection > 0.5) {
        secondBorderSide = TileBorderSide::South;
        secondFixedIndex = maximumIndex;
        secondAlongAxis = secondHorizontal;
        secondFixedIsHorizontal = false;
    }

    const std::int64_t tangentSign = glm::dot(firstAlongAxis, secondAlongAxis) >= 0.0 ? 1 : -1;
    const std::int64_t secondAlongIndex = tangentSign * firstAlongIndex;

    WorldSurfaceFlowTileKey neighborKey = tileKey;
    neighborKey.cubeFaceIndex = secondFaceIndex;
    neighborKey.tileHorizontalIndex = secondFixedIsHorizontal ? secondFixedIndex : secondAlongIndex;
    neighborKey.tileVerticalIndex = secondFixedIsHorizontal ? secondAlongIndex : secondFixedIndex;

    return CrossFaceNeighborMapping{
        .neighborKey = neighborKey,
        .neighborBorderSide = secondBorderSide,
        .reverseSecondTileSlotOrder = tangentSign < 0,
        .outwardNormalAxis = outwardNormal,
    };
}

WorldSurfaceFlowTileKey resolveCardinalNeighborTileKey(const WorldSurfaceFlowTileKey& tileKey,
                                                       TileBorderSide borderSide, double planetRadiusMeters,
                                                       double tileStrideMeters) noexcept {
    const std::int64_t maximumIndex = maximumCubeFaceTileIndex(planetRadiusMeters, tileStrideMeters);
    switch (borderSide) {
    case TileBorderSide::West:
        if (tileKey.tileHorizontalIndex <= -maximumIndex) {
            return resolveCrossFaceBorderNeighbor(tileKey, borderSide, maximumIndex).neighborKey;
        }
        return WorldSurfaceFlowTileKey{tileKey.sourceRunIdentity, tileKey.sourceMatterRevision, tileKey.cubeFaceIndex,
                                       tileKey.tileHorizontalIndex - 1, tileKey.tileVerticalIndex};
    case TileBorderSide::East:
        if (tileKey.tileHorizontalIndex >= maximumIndex) {
            return resolveCrossFaceBorderNeighbor(tileKey, borderSide, maximumIndex).neighborKey;
        }
        return WorldSurfaceFlowTileKey{tileKey.sourceRunIdentity, tileKey.sourceMatterRevision, tileKey.cubeFaceIndex,
                                       tileKey.tileHorizontalIndex + 1, tileKey.tileVerticalIndex};
    case TileBorderSide::North:
        if (tileKey.tileVerticalIndex <= -maximumIndex) {
            return resolveCrossFaceBorderNeighbor(tileKey, borderSide, maximumIndex).neighborKey;
        }
        return WorldSurfaceFlowTileKey{tileKey.sourceRunIdentity, tileKey.sourceMatterRevision, tileKey.cubeFaceIndex,
                                       tileKey.tileHorizontalIndex, tileKey.tileVerticalIndex - 1};
    case TileBorderSide::South:
        if (tileKey.tileVerticalIndex >= maximumIndex) {
            return resolveCrossFaceBorderNeighbor(tileKey, borderSide, maximumIndex).neighborKey;
        }
        return WorldSurfaceFlowTileKey{tileKey.sourceRunIdentity, tileKey.sourceMatterRevision, tileKey.cubeFaceIndex,
                                       tileKey.tileHorizontalIndex, tileKey.tileVerticalIndex + 1};
    }
    return tileKey;
}

std::optional<WorldSurfaceFlowSeamDescriptor> resolveSharedTileSeamDescriptor(const WorldSurfaceFlowTileKey& firstKey,
                                                                              const WorldSurfaceFlowTileKey& secondKey,
                                                                              double planetRadiusMeters,
                                                                              double tileStrideMeters) noexcept {
    if (firstKey.sourceRunIdentity != secondKey.sourceRunIdentity ||
        firstKey.sourceMatterRevision != secondKey.sourceMatterRevision || !(firstKey < secondKey)) {
        return std::nullopt;
    }

    if (firstKey.cubeFaceIndex == secondKey.cubeFaceIndex) {
        glm::dvec3 normalAxis{};
        glm::dvec3 horizontalAxis{};
        glm::dvec3 verticalAxis{};
        readCubeFaceBasisAxes(firstKey.cubeFaceIndex, normalAxis, horizontalAxis, verticalAxis);
        if (secondKey.tileHorizontalIndex == firstKey.tileHorizontalIndex + 1 &&
            secondKey.tileVerticalIndex == firstKey.tileVerticalIndex) {
            return WorldSurfaceFlowSeamDescriptor{
                .seamKey = {.firstTileKey = firstKey, .secondTileKey = secondKey},
                .firstTileBorderSide = TileBorderSide::East,
                .secondTileBorderSide = TileBorderSide::West,
                .reverseSecondTileSlotOrder = false,
                .crossesCubeFaceBoundary = false,
                .firstToSecondNormalAxis = horizontalAxis,
            };
        }
        if (secondKey.tileVerticalIndex == firstKey.tileVerticalIndex + 1 &&
            secondKey.tileHorizontalIndex == firstKey.tileHorizontalIndex) {
            return WorldSurfaceFlowSeamDescriptor{
                .seamKey = {.firstTileKey = firstKey, .secondTileKey = secondKey},
                .firstTileBorderSide = TileBorderSide::South,
                .secondTileBorderSide = TileBorderSide::North,
                .reverseSecondTileSlotOrder = false,
                .crossesCubeFaceBoundary = false,
                .firstToSecondNormalAxis = verticalAxis,
            };
        }
        return std::nullopt;
    }

    const std::int64_t maximumIndex = maximumCubeFaceTileIndex(planetRadiusMeters, tileStrideMeters);
    constexpr std::array<TileBorderSide, 4> allBorders{TileBorderSide::West, TileBorderSide::East,
                                                       TileBorderSide::North, TileBorderSide::South};
    for (const TileBorderSide borderSide : allBorders) {
        const bool isOnBorder = (borderSide == TileBorderSide::West && firstKey.tileHorizontalIndex == -maximumIndex) ||
                                (borderSide == TileBorderSide::East && firstKey.tileHorizontalIndex == maximumIndex) ||
                                (borderSide == TileBorderSide::North && firstKey.tileVerticalIndex == -maximumIndex) ||
                                (borderSide == TileBorderSide::South && firstKey.tileVerticalIndex == maximumIndex);
        if (!isOnBorder) {
            continue;
        }
        const CrossFaceNeighborMapping mapped = resolveCrossFaceBorderNeighbor(firstKey, borderSide, maximumIndex);
        if (mapped.neighborKey == secondKey) {
            return WorldSurfaceFlowSeamDescriptor{
                .seamKey = {.firstTileKey = firstKey, .secondTileKey = secondKey},
                .firstTileBorderSide = borderSide,
                .secondTileBorderSide = mapped.neighborBorderSide,
                .reverseSecondTileSlotOrder = mapped.reverseSecondTileSlotOrder,
                .crossesCubeFaceBoundary = true,
                .firstToSecondNormalAxis = mapped.outwardNormalAxis,
            };
        }
    }
    return std::nullopt;
}

} // namespace derivean::engine::surfaceFlowPatch
