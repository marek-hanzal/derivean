#include "breakline-meshlets/fn/BuildInitialStitchedMesh.hpp"

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/fn/InternalInitialQuadricAccumulator.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::breaklineMeshlets {
namespace {

constexpr std::uint8_t boundaryMaskWest = 1U << 0U;
constexpr std::uint8_t boundaryMaskEast = 1U << 1U;
constexpr std::uint8_t boundaryMaskNorth = 1U << 2U;
constexpr std::uint8_t boundaryMaskSouth = 1U << 3U;

[[nodiscard]] std::uint32_t sanitizeBorderStepCells(std::uint32_t requestedStepCells,
                                                    std::uint32_t sideCellCount) noexcept {
    if (requestedStepCells == 0U || sideCellCount == 0U || requestedStepCells > sideCellCount) {
        return 1U;
    }
    return (sideCellCount % requestedStepCells == 0U) ? requestedStepCells : 1U;
}

[[nodiscard]] std::size_t gridNodeIndex(std::uint32_t eastIndex, std::uint32_t southIndex,
                                        std::uint32_t countEast) noexcept {
    return static_cast<std::size_t>(southIndex) * static_cast<std::size_t>(countEast) +
           static_cast<std::size_t>(eastIndex);
}

void appendMeshTriangle(SimplificationMeshState& meshState, std::uint32_t firstVertex, std::uint32_t secondVertex,
                        std::uint32_t thirdVertex) {
    if (firstVertex == secondVertex || secondVertex == thirdVertex || thirdVertex == firstVertex) {
        return;
    }
    const auto triangleIndex = static_cast<std::uint32_t>(meshState.triangleVertices.size());
    meshState.triangleVertices.push_back({firstVertex, secondVertex, thirdVertex});
    meshState.triangleAliveFlags.push_back(1U);
    meshState.vertexIncidentTriangles[firstVertex].pushBack(triangleIndex);
    meshState.vertexIncidentTriangles[secondVertex].pushBack(triangleIndex);
    meshState.vertexIncidentTriangles[thirdVertex].pushBack(triangleIndex);
    ++meshState.aliveTriangleCount;
}

template <typename OuterVertexResolver, typename InnerVertexResolver>
void emitSingleConformalBorderRibbon(SimplificationMeshState& meshState, std::uint32_t sideCellCount,
                                     std::uint32_t borderStepCells, bool reverseWinding,
                                     const OuterVertexResolver& resolveOuterVertex,
                                     const InnerVertexResolver& resolveInnerVertex) {
    const auto emitOriented = [&](std::uint32_t firstVertex, std::uint32_t secondVertex, std::uint32_t thirdVertex) {
        if (reverseWinding) {
            appendMeshTriangle(meshState, firstVertex, thirdVertex, secondVertex);
        } else {
            appendMeshTriangle(meshState, firstVertex, secondVertex, thirdVertex);
        }
    };

    for (std::uint32_t segmentStart = 0U; segmentStart < sideCellCount; segmentStart += borderStepCells) {
        const std::uint32_t segmentEnd = segmentStart + borderStepCells;
        const std::uint32_t innerStart = std::max(1U, segmentStart);
        const std::uint32_t innerEnd = std::min(sideCellCount - 1U, segmentEnd);
        const std::uint32_t innerMidpoint = (innerStart + innerEnd) / 2U;
        const std::uint32_t outerStartVertex = resolveOuterVertex(segmentStart);
        const std::uint32_t outerEndVertex = resolveOuterVertex(segmentEnd);

        for (std::uint32_t innerIndex = innerStart; innerIndex < innerMidpoint; ++innerIndex) {
            emitOriented(outerStartVertex, resolveInnerVertex(innerIndex), resolveInnerVertex(innerIndex + 1U));
        }
        emitOriented(outerStartVertex, resolveInnerVertex(innerMidpoint), outerEndVertex);
        for (std::uint32_t innerIndex = innerMidpoint; innerIndex < innerEnd; ++innerIndex) {
            emitOriented(outerEndVertex, resolveInnerVertex(innerIndex), resolveInnerVertex(innerIndex + 1U));
        }
    }
}

} // namespace

void buildInitialStitchedMeshInto(const StratifiedReliefTileInput& tileInput,
                                  const ExtractedTileBreaklines& extractedBreaklines,
                                  const BreaklineMeshletCompileOptions& compileOptions,
                                  SimplificationMeshState& meshState) {
    meshState.tileReferenceCenterMeters = glm::dvec3{0.0, 0.0, 0.0};
    meshState.triangleVertices.clear();
    meshState.triangleAliveFlags.clear();
    meshState.initialTriangleCount = 0U;
    meshState.aliveTriangleCount = 0U;
    const std::uint32_t countEast = tileInput.gridPointCountEast;
    const std::uint32_t countSouth = tileInput.gridPointCountSouth;
    const std::size_t nodeCount = static_cast<std::size_t>(countEast) * static_cast<std::size_t>(countSouth);
    if (countEast < 3U || countSouth < 3U || extractedBreaklines.vertexPositionsMeters.size() != nodeCount) {
        meshState.vertexPositionsMeters.clear();
        meshState.vertexAliveFlags.clear();
        return;
    }

    const std::uint32_t cellCountEast = countEast - 1U;
    const std::uint32_t cellCountSouth = countSouth - 1U;
    const std::uint32_t westStep =
        sanitizeBorderStepCells(compileOptions.boundaryStitch.westBorderStepCells, cellCountSouth);
    const std::uint32_t eastStep =
        sanitizeBorderStepCells(compileOptions.boundaryStitch.eastBorderStepCells, cellCountSouth);
    const std::uint32_t northStep =
        sanitizeBorderStepCells(compileOptions.boundaryStitch.northBorderStepCells, cellCountEast);
    const std::uint32_t southStep =
        sanitizeBorderStepCells(compileOptions.boundaryStitch.southBorderStepCells, cellCountEast);

    meshState.vertexPositionsMeters.assign(extractedBreaklines.vertexPositionsMeters.begin(),
                                           extractedBreaklines.vertexPositionsMeters.end());
    detail::applyBorderElevationOverrides(compileOptions.boundaryStitch, cellCountEast, cellCountSouth, westStep,
                                          eastStep, northStep, southStep, countEast, meshState.vertexPositionsMeters);
    meshState.initialVertexPositionsMeters.assign(meshState.vertexPositionsMeters.begin(),
                                                  meshState.vertexPositionsMeters.end());
    meshState.vertexQuadrics.assign(nodeCount, SymmetricQuadricMatrix{});
    meshState.vertexFeatureMask.assign(extractedBreaklines.vertexFeatureMask.begin(),
                                       extractedBreaklines.vertexFeatureMask.end());
    meshState.vertexBoundaryMask.assign(nodeCount, 0U);
    meshState.vertexBreaklineChainIdentifier.assign(extractedBreaklines.vertexBreaklineChainIdentifier.begin(),
                                                    extractedBreaklines.vertexBreaklineChainIdentifier.end());
    meshState.vertexGeneration.assign(nodeCount, 0U);
    meshState.vertexAliveFlags.assign(nodeCount, 0U);
    meshState.vertexIncidentTriangles.resize(nodeCount);
    for (auto& incidentList : meshState.vertexIncidentTriangles) {
        incidentList.clear();
    }

    glm::dvec3 centerAccumulator{};
    for (const glm::dvec3& positionMeters : meshState.vertexPositionsMeters) {
        centerAccumulator += positionMeters;
    }
    meshState.tileReferenceCenterMeters = centerAccumulator / static_cast<double>(nodeCount);

    for (std::uint32_t southIndex = 0U; southIndex < countSouth; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < countEast; ++eastIndex) {
            const std::size_t index = gridNodeIndex(eastIndex, southIndex, countEast);
            const std::uint8_t boundaryMask = static_cast<std::uint8_t>(
                (eastIndex == 0U ? boundaryMaskWest : 0U) | (eastIndex == cellCountEast ? boundaryMaskEast : 0U) |
                (southIndex == 0U ? boundaryMaskNorth : 0U) | (southIndex == cellCountSouth ? boundaryMaskSouth : 0U));
            meshState.vertexBoundaryMask[index] = boundaryMask;
            meshState.vertexAliveFlags[index] = boundaryMask == 0U ? 1U : 0U;
        }
    }

    for (std::uint32_t southIndex = 0U; southIndex <= cellCountSouth; southIndex += westStep) {
        meshState.vertexAliveFlags[gridNodeIndex(0U, southIndex, countEast)] = 1U;
    }
    for (std::uint32_t southIndex = 0U; southIndex <= cellCountSouth; southIndex += eastStep) {
        meshState.vertexAliveFlags[gridNodeIndex(cellCountEast, southIndex, countEast)] = 1U;
    }
    for (std::uint32_t eastIndex = 0U; eastIndex <= cellCountEast; eastIndex += northStep) {
        meshState.vertexAliveFlags[gridNodeIndex(eastIndex, 0U, countEast)] = 1U;
    }
    for (std::uint32_t eastIndex = 0U; eastIndex <= cellCountEast; eastIndex += southStep) {
        meshState.vertexAliveFlags[gridNodeIndex(eastIndex, cellCountSouth, countEast)] = 1U;
    }

    meshState.triangleVertices.reserve(static_cast<std::size_t>(cellCountEast) *
                                       static_cast<std::size_t>(cellCountSouth) * 2U);
    meshState.triangleAliveFlags.reserve(meshState.triangleVertices.capacity());

    const auto vertexAt = [countEast](std::uint32_t eastIndex, std::uint32_t southIndex) noexcept {
        return static_cast<std::uint32_t>(gridNodeIndex(eastIndex, southIndex, countEast));
    };

    for (std::uint32_t southIndex = 1U; southIndex + 1U < cellCountSouth; ++southIndex) {
        for (std::uint32_t eastIndex = 1U; eastIndex + 1U < cellCountEast; ++eastIndex) {
            const std::uint32_t northWest = vertexAt(eastIndex, southIndex);
            const std::uint32_t northEast = vertexAt(eastIndex + 1U, southIndex);
            const std::uint32_t southWest = vertexAt(eastIndex, southIndex + 1U);
            const std::uint32_t southEast = vertexAt(eastIndex + 1U, southIndex + 1U);
            const std::uint32_t northWestChain = meshState.vertexBreaklineChainIdentifier[northWest];
            const std::uint32_t northEastChain = meshState.vertexBreaklineChainIdentifier[northEast];
            const std::uint32_t southWestChain = meshState.vertexBreaklineChainIdentifier[southWest];
            const std::uint32_t southEastChain = meshState.vertexBreaklineChainIdentifier[southEast];

            const bool primaryBreakline =
                (northWestChain != 0U && northWestChain == southEastChain) ||
                (meshState.vertexFeatureMask[northWest] != 0U && meshState.vertexFeatureMask[southEast] != 0U &&
                 (meshState.vertexFeatureMask[northEast] == 0U || meshState.vertexFeatureMask[southWest] == 0U));
            const bool secondaryBreakline =
                (northEastChain != 0U && northEastChain == southWestChain) ||
                (meshState.vertexFeatureMask[northEast] != 0U && meshState.vertexFeatureMask[southWest] != 0U &&
                 (meshState.vertexFeatureMask[northWest] == 0U || meshState.vertexFeatureMask[southEast] == 0U));

            const double primaryDelta =
                std::abs(meshState.vertexPositionsMeters[northWest].y - meshState.vertexPositionsMeters[southEast].y);
            const double secondaryDelta =
                std::abs(meshState.vertexPositionsMeters[northEast].y - meshState.vertexPositionsMeters[southWest].y);
            if (primaryBreakline != secondaryBreakline ? primaryBreakline : (primaryDelta <= secondaryDelta)) {
                appendMeshTriangle(meshState, northWest, southWest, southEast);
                appendMeshTriangle(meshState, northWest, southEast, northEast);
            } else {
                appendMeshTriangle(meshState, northWest, southWest, northEast);
                appendMeshTriangle(meshState, northEast, southWest, southEast);
            }
        }
    }

    emitSingleConformalBorderRibbon(
        meshState, cellCountEast, northStep, false,
        [&](std::uint32_t eastIndex) noexcept {
            return vertexAt(eastIndex, 0U);
        },
        [&](std::uint32_t eastIndex) noexcept {
            return vertexAt(eastIndex, 1U);
        });
    emitSingleConformalBorderRibbon(
        meshState, cellCountEast, southStep, true,
        [&](std::uint32_t eastIndex) noexcept {
            return vertexAt(eastIndex, cellCountSouth);
        },
        [&](std::uint32_t eastIndex) noexcept {
            return vertexAt(eastIndex, cellCountSouth - 1U);
        });
    emitSingleConformalBorderRibbon(
        meshState, cellCountSouth, westStep, true,
        [&](std::uint32_t southIndex) noexcept {
            return vertexAt(0U, southIndex);
        },
        [&](std::uint32_t southIndex) noexcept {
            return vertexAt(1U, southIndex);
        });
    emitSingleConformalBorderRibbon(
        meshState, cellCountSouth, eastStep, false,
        [&](std::uint32_t southIndex) noexcept {
            return vertexAt(cellCountEast, southIndex);
        },
        [&](std::uint32_t southIndex) noexcept {
            return vertexAt(cellCountEast - 1U, southIndex);
        });

    meshState.initialTriangleCount = meshState.aliveTriangleCount;
    detail::accumulateInitialMeshQuadrics(meshState, extractedBreaklines);
}

SimplificationMeshState buildInitialStitchedMesh(const StratifiedReliefTileInput& tileInput,
                                                 const ExtractedTileBreaklines& extractedBreaklines,
                                                 const BreaklineMeshletCompileOptions& compileOptions) {
    SimplificationMeshState meshState{};
    buildInitialStitchedMeshInto(tileInput, extractedBreaklines, compileOptions, meshState);
    return meshState;
}

} // namespace derivean::engine::breaklineMeshlets
