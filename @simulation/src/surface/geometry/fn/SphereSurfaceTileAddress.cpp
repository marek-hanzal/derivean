#include "surface/geometry/fn/SphereSurfaceTileAddress.hpp"

#include "surface/geometry/fn/SphereSurfaceGrid.hpp"
#include "surface/geometry/fn/SphereSurfaceTopology.hpp"

namespace derivean::simulation::surface {
namespace {

SphereSurfaceTileSample sampleOnTile(
    SphereSurfaceFaceCoordinate coordinate, SphereSurfaceTileKey key, std::uint32_t halfCellOffset
) noexcept {
    return {
        key,
        static_cast<std::uint32_t>(2 * (coordinate.coordinateU - std::uint64_t{key.tileCoordinateU} * kSphereSurfaceCellsPerTile)) +
            halfCellOffset,
        static_cast<std::uint32_t>(2 * (coordinate.coordinateV - std::uint64_t{key.tileCoordinateV} * kSphereSurfaceCellsPerTile)) +
            halfCellOffset,
    };
}

std::uint32_t lowestTileContainingVertex(std::uint64_t vertexCoordinate) noexcept {
    return static_cast<std::uint32_t>((vertexCoordinate - (vertexCoordinate > 0)) / kSphereSurfaceCellsPerTile);
}

} // namespace

std::optional<SphereSurfaceTileSample> sphereSurfaceCellTileSample(
    SphereSurfaceFaceCoordinate cell, std::uint32_t tilesPerFace
) noexcept {
    const auto cellsPerFace = std::uint64_t{tilesPerFace} * kSphereSurfaceCellsPerTile;
    if (cell.coordinateU >= cellsPerFace || cell.coordinateV >= cellsPerFace) {
        return std::nullopt;
    }
    const SphereSurfaceTileKey key{
        static_cast<std::uint32_t>(cell.coordinateU / kSphereSurfaceCellsPerTile),
        static_cast<std::uint32_t>(cell.coordinateV / kSphereSurfaceCellsPerTile),
        cell.cubeFaceIndex,
    };
    return isSphereSurfaceTileKey(key, tilesPerFace) ? std::optional{sampleOnTile(cell, key, 1)} : std::nullopt;
}

std::optional<SphereSurfaceTileSample> sphereSurfaceVertexTileSample(
    SphereSurfaceFaceCoordinate vertex, std::uint32_t tilesPerFace
) noexcept {
    if (!isSphereSurfaceTileResolution(tilesPerFace)) {
        return std::nullopt;
    }
    const auto cellsPerFace = std::uint64_t{tilesPerFace} * kSphereSurfaceCellsPerTile;
    const auto canonical = canonicalSphereSurfaceVertex(vertex, cellsPerFace);
    if (!canonical) {
        return std::nullopt;
    }
    return sampleOnTile(*canonical, {lowestTileContainingVertex(canonical->coordinateU),
        lowestTileContainingVertex(canonical->coordinateV), canonical->cubeFaceIndex}, 0);
}

std::optional<std::array<SphereSurfaceTileSample, 2>> sphereSurfaceEdgeTileSamples(
    SphereSurfaceEdge edge, std::uint32_t tilesPerFace
) noexcept {
    if (!isSphereSurfaceTileResolution(tilesPerFace)) {
        return std::nullopt;
    }
    const auto cellsPerFace = std::uint64_t{tilesPerFace} * kSphereSurfaceCellsPerTile;
    const auto canonical = canonicalSphereSurfaceEdge(edge.firstVertex, edge.secondVertex, cellsPerFace);
    if (!canonical) {
        return std::nullopt;
    }
    const auto edgeCells = sphereSurfaceEdgeCells(*canonical, cellsPerFace);
    const auto owner = sphereSurfaceCellTileSample((*edgeCells)[0], tilesPerFace);
    return std::array{sampleOnTile(canonical->firstVertex, owner->key, 0), sampleOnTile(canonical->secondVertex, owner->key, 0)};
}

} // namespace derivean::simulation::surface
