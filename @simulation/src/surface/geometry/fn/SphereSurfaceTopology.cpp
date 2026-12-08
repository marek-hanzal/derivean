#include "surface/geometry/fn/SphereSurfaceTopology.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "surface/geometry/constant/SphereSurfaceFaceFrames.hpp"
#include "surface/geometry/constant/SphereSurfaceFaceTransitions.hpp"
#include "surface/geometry/fn/SphereSurfaceGrid.hpp"

#include <algorithm>

namespace derivean::simulation::surface {

namespace {

constexpr auto kMaximumCellsPerFace = std::uint64_t{kSphereSurfaceMaximumTilesPerFace} * kSphereSurfaceCellsPerTile;

bool isVertex(SphereSurfaceFaceCoordinate vertex, std::uint64_t cellsPerFace) noexcept {
    return cellsPerFace > 0 && cellsPerFace <= kMaximumCellsPerFace &&
        vertex.cubeFaceIndex < kSphereSurfaceFaceFrames.size() &&
        vertex.coordinateU <= cellsPerFace && vertex.coordinateV <= cellsPerFace;
}

// Twice the centered cube coordinates. Signed binary64 arithmetic is exact on this integer lattice.
math::Vector3Double cubePoint(SphereSurfaceFaceCoordinate vertex, std::uint64_t cellsPerFace) noexcept {
    const auto& [normal, axisU, axisV] = kSphereSurfaceFaceFrames[vertex.cubeFaceIndex];
    const double width = static_cast<double>(cellsPerFace);
    return math::addVectors(math::scaleVector(normal, width), math::addVectors(
        math::scaleVector(axisU, 2.0 * static_cast<double>(vertex.coordinateU) - width),
        math::scaleVector(axisV, 2.0 * static_cast<double>(vertex.coordinateV) - width)
    ));
}

SphereSurfaceFaceCoordinate vertexOnFace(
    const math::Vector3Double& point, std::uint32_t faceIndex, std::uint64_t cellsPerFace
) noexcept {
    const auto& [normal, axisU, axisV] = kSphereSurfaceFaceFrames[faceIndex];
    const double width = static_cast<double>(cellsPerFace);
    return {
        static_cast<std::uint64_t>((width + math::computeDotProduct(point, axisU)) * 0.5),
        static_cast<std::uint64_t>((width + math::computeDotProduct(point, axisV)) * 0.5),
        faceIndex,
    };
}

std::uint32_t commonOwner(
    const math::Vector3Double& first, const math::Vector3Double& second, std::uint32_t source,
    std::uint64_t cellsPerFace
) noexcept {
    const double width = static_cast<double>(cellsPerFace);
    for (std::uint32_t faceIndex = 0; faceIndex < source; ++faceIndex) {
        const auto& normal = kSphereSurfaceFaceFrames[faceIndex][0];
        if (math::computeDotProduct(first, normal) == width && math::computeDotProduct(second, normal) == width) {
            return faceIndex;
        }
    }
    return source;
}

} // namespace

std::optional<SphereSurfaceFaceCoordinate> crossSphereSurfaceCellRing(
    std::uint32_t cubeFaceIndex, SphereSurfaceFaceSide side, std::uint64_t alongSide,
    std::uint64_t inwardRing, std::uint64_t cellsPerFace
) noexcept {
    const auto sideIndex = static_cast<std::size_t>(side);
    if (cubeFaceIndex >= kSphereSurfaceFaceTransitions.size() || sideIndex >= 4 ||
        cellsPerFace > kMaximumCellsPerFace || alongSide >= cellsPerFace || inwardRing >= cellsPerFace) {
        return std::nullopt;
    }
    const auto& transition = kSphereSurfaceFaceTransitions[cubeFaceIndex][sideIndex];
    const std::uint64_t lastCell = cellsPerFace - 1;
    const std::uint64_t along = transition.reverseAlongSide ? lastCell - alongSide : alongSide;
    switch (transition.incidentSide) {
    case SphereSurfaceFaceSide::MinimumU: return SphereSurfaceFaceCoordinate{inwardRing, along, transition.cubeFaceIndex};
    case SphereSurfaceFaceSide::MaximumU: return SphereSurfaceFaceCoordinate{lastCell - inwardRing, along, transition.cubeFaceIndex};
    case SphereSurfaceFaceSide::MinimumV: return SphereSurfaceFaceCoordinate{along, inwardRing, transition.cubeFaceIndex};
    case SphereSurfaceFaceSide::MaximumV: return SphereSurfaceFaceCoordinate{along, lastCell - inwardRing, transition.cubeFaceIndex};
    }
    return std::nullopt;
}

std::optional<SphereSurfaceFaceCoordinate> canonicalSphereSurfaceVertex(
    SphereSurfaceFaceCoordinate vertex, std::uint64_t cellsPerFace
) noexcept {
    if (!isVertex(vertex, cellsPerFace)) {
        return std::nullopt;
    }
    if (vertex.coordinateU > 0 && vertex.coordinateU < cellsPerFace &&
        vertex.coordinateV > 0 && vertex.coordinateV < cellsPerFace) {
        return vertex;
    }
    const auto point = cubePoint(vertex, cellsPerFace);
    return vertexOnFace(point, commonOwner(point, point, vertex.cubeFaceIndex, cellsPerFace), cellsPerFace);
}

std::optional<SphereSurfaceEdge> canonicalSphereSurfaceEdge(
    SphereSurfaceFaceCoordinate firstVertex, SphereSurfaceFaceCoordinate secondVertex, std::uint64_t cellsPerFace
) noexcept {
    if (!isVertex(firstVertex, cellsPerFace) || !isVertex(secondVertex, cellsPerFace) ||
        firstVertex.cubeFaceIndex != secondVertex.cubeFaceIndex) {
        return std::nullopt;
    }
    const auto differenceU = std::max(firstVertex.coordinateU, secondVertex.coordinateU) -
        std::min(firstVertex.coordinateU, secondVertex.coordinateU);
    const auto differenceV = std::max(firstVertex.coordinateV, secondVertex.coordinateV) -
        std::min(firstVertex.coordinateV, secondVertex.coordinateV);
    if (differenceU + differenceV != 1) {
        return std::nullopt;
    }
    const auto firstPoint = cubePoint(firstVertex, cellsPerFace);
    const auto secondPoint = cubePoint(secondVertex, cellsPerFace);
    const auto owner = commonOwner(firstPoint, secondPoint, firstVertex.cubeFaceIndex, cellsPerFace);
    firstVertex = vertexOnFace(firstPoint, owner, cellsPerFace);
    secondVertex = vertexOnFace(secondPoint, owner, cellsPerFace);
    if (firstVertex.coordinateU > secondVertex.coordinateU || firstVertex.coordinateV > secondVertex.coordinateV) {
        std::swap(firstVertex, secondVertex);
    }
    return SphereSurfaceEdge{firstVertex, secondVertex};
}

std::optional<std::array<SphereSurfaceFaceCoordinate, 2>> sphereSurfaceEdgeCells(
    SphereSurfaceEdge edge, std::uint64_t cellsPerFace
) noexcept {
    const auto canonical = canonicalSphereSurfaceEdge(edge.firstVertex, edge.secondVertex, cellsPerFace);
    if (!canonical) {
        return std::nullopt;
    }
    const auto& [coordinateU, coordinateV, faceIndex] = canonical->firstVertex;
    const bool constantU = coordinateU == canonical->secondVertex.coordinateU;
    const std::uint64_t perpendicular = constantU ? coordinateU : coordinateV;
    if (perpendicular > 0 && perpendicular < cellsPerFace) {
        return std::array{
            SphereSurfaceFaceCoordinate{coordinateU - constantU, coordinateV - !constantU, faceIndex},
            canonical->firstVertex,
        };
    }
    const bool maximumSide = perpendicular == cellsPerFace;
    const auto side = constantU
        ? (maximumSide ? SphereSurfaceFaceSide::MaximumU : SphereSurfaceFaceSide::MinimumU)
        : (maximumSide ? SphereSurfaceFaceSide::MaximumV : SphereSurfaceFaceSide::MinimumV);
    const auto along = constantU ? coordinateV : coordinateU;
    const SphereSurfaceFaceCoordinate ownerCell{
        coordinateU - (constantU && maximumSide), coordinateV - (!constantU && maximumSide), faceIndex,
    };
    return std::array{ownerCell, *crossSphereSurfaceCellRing(faceIndex, side, along, 0, cellsPerFace)};
}

} // namespace derivean::simulation::surface
