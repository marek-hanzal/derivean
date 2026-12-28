#include "breakline-meshlets/fn/QuadricSurfaceSimplifier.hpp"

#include "breakline-meshlets/fn/InternalCollapseValidation.hpp"
#include "breakline-meshlets/fn/SymmetricQuadricOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::engine::breaklineMeshlets {
namespace {

using detail::EdgeCollapseCandidate;

struct EdgeCollapsePriorityCompare {
    [[nodiscard]] bool operator()(const EdgeCollapseCandidate& first,
                                  const EdgeCollapseCandidate& second) const noexcept {
        if (first.errorSquareMeters != second.errorSquareMeters) {
            return first.errorSquareMeters > second.errorSquareMeters;
        }
        if (first.keepVertexIndex != second.keepVertexIndex) {
            return first.keepVertexIndex > second.keepVertexIndex;
        }
        return first.removeVertexIndex > second.removeVertexIndex;
    }
};

[[nodiscard]] bool evaluateCollapseCandidate(const SimplificationMeshState& meshState, std::uint32_t firstVertex,
                                             std::uint32_t secondVertex, EdgeCollapseCandidate& candidate) noexcept {
    if (firstVertex == secondVertex || meshState.vertexAliveFlags[firstVertex] == 0U ||
        meshState.vertexAliveFlags[secondVertex] == 0U) {
        return false;
    }
    const bool firstBorder = meshState.vertexBoundaryMask[firstVertex] != 0U;
    const bool secondBorder = meshState.vertexBoundaryMask[secondVertex] != 0U;
    if (firstBorder && secondBorder) {
        return false;
    }

    const bool firstBreakline = meshState.vertexFeatureMask[firstVertex] != 0U;
    const bool secondBreakline = meshState.vertexFeatureMask[secondVertex] != 0U;
    std::uint32_t keepVertex = std::min(firstVertex, secondVertex);
    std::uint32_t removeVertex = std::max(firstVertex, secondVertex);
    bool pinToKeepPosition = false;

    if (firstBorder) {
        if (secondBreakline && !firstBreakline) {
            return false;
        }
        keepVertex = firstVertex;
        removeVertex = secondVertex;
        pinToKeepPosition = true;
    } else if (secondBorder) {
        if (firstBreakline && !secondBreakline) {
            return false;
        }
        keepVertex = secondVertex;
        removeVertex = firstVertex;
        pinToKeepPosition = true;
    } else if (firstBreakline && !secondBreakline) {
        keepVertex = firstVertex;
        removeVertex = secondVertex;
        pinToKeepPosition = true;
    } else if (secondBreakline && !firstBreakline) {
        keepVertex = secondVertex;
        removeVertex = firstVertex;
        pinToKeepPosition = true;
    } else if (firstBreakline && secondBreakline) {
        if (!detail::isBreaklineEdgePair(meshState, firstVertex, secondVertex)) {
            return false;
        }
        pinToKeepPosition = true;
    }

    const SymmetricQuadricMatrix combinedQuadric =
        addQuadricMatrices(meshState.vertexQuadrics[keepVertex], meshState.vertexQuadrics[removeVertex]);
    const glm::dvec3 keepLocalMeters =
        meshState.vertexPositionsMeters[keepVertex] - meshState.tileReferenceCenterMeters;
    const glm::dvec3 removeLocalMeters =
        meshState.vertexPositionsMeters[removeVertex] - meshState.tileReferenceCenterMeters;

    glm::dvec3 targetLocalMeters = keepLocalMeters;
    double errorSquareMeters = 0.0;
    if (pinToKeepPosition) {
        errorSquareMeters = evaluateQuadricErrorSquareMeters(combinedQuadric, keepLocalMeters);
        if (firstBreakline && secondBreakline && !firstBorder && !secondBorder) {
            const double removeErrorSquareMeters = evaluateQuadricErrorSquareMeters(combinedQuadric, removeLocalMeters);
            if (removeErrorSquareMeters < errorSquareMeters) {
                std::swap(keepVertex, removeVertex);
                targetLocalMeters = removeLocalMeters;
                errorSquareMeters = removeErrorSquareMeters;
            }
        }
    } else {
        targetLocalMeters =
            solveOptimalQuadricPosition(combinedQuadric, keepLocalMeters, removeLocalMeters, errorSquareMeters);
    }

    candidate = EdgeCollapseCandidate{
        .errorSquareMeters = errorSquareMeters,
        .keepVertexIndex = keepVertex,
        .removeVertexIndex = removeVertex,
        .keepGeneration = meshState.vertexGeneration[keepVertex],
        .removeGeneration = meshState.vertexGeneration[removeVertex],
        .targetPositionMeters = meshState.tileReferenceCenterMeters + targetLocalMeters,
    };
    return true;
}

} // namespace

void simplifyBreaklineMeshState(SimplificationMeshState& meshState,
                                const BreaklineMeshletCompileOptions& compileOptions) {
    if (meshState.initialTriangleCount == 0U) {
        return;
    }

    const double clampedRetention = std::clamp(compileOptions.minimumTriangleRetentionFraction, 0.01, 1.0);
    const std::uint32_t minimumTriangleCount = std::max(
        4U,
        static_cast<std::uint32_t>(std::ceil(static_cast<double>(meshState.initialTriangleCount) * clampedRetention)));
    const double errorCeilingSquareMeters = std::max(0.0, compileOptions.maximumQuadricErrorSquareMeters);

    thread_local std::vector<EdgeCollapseCandidate> candidateHeap;
    thread_local std::vector<std::uint32_t> keepNeighbors;
    thread_local std::vector<std::uint32_t> removeNeighbors;
    candidateHeap.clear();
    keepNeighbors.clear();
    removeNeighbors.clear();
    keepNeighbors.reserve(16U);
    removeNeighbors.reserve(16U);
    constexpr EdgeCollapsePriorityCompare heapCompare{};

    for (std::uint32_t vertexIndex = 0U; vertexIndex < meshState.vertexAliveFlags.size(); ++vertexIndex) {
        if (meshState.vertexAliveFlags[vertexIndex] == 0U) {
            continue;
        }
        detail::collectUniqueNeighbors(meshState, vertexIndex, keepNeighbors);
        for (const std::uint32_t neighborVertex : keepNeighbors) {
            if (neighborVertex <= vertexIndex) {
                continue;
            }
            EdgeCollapseCandidate candidate{};
            if (evaluateCollapseCandidate(meshState, vertexIndex, neighborVertex, candidate) &&
                candidate.errorSquareMeters <= errorCeilingSquareMeters) {
                candidateHeap.push_back(candidate);
            }
        }
    }
    std::make_heap(candidateHeap.begin(), candidateHeap.end(), heapCompare);

    while (!candidateHeap.empty() && meshState.aliveTriangleCount > minimumTriangleCount) {
        std::pop_heap(candidateHeap.begin(), candidateHeap.end(), heapCompare);
        const EdgeCollapseCandidate best = candidateHeap.back();
        candidateHeap.pop_back();
        if (best.errorSquareMeters > errorCeilingSquareMeters) {
            break;
        }
        if (meshState.vertexAliveFlags[best.keepVertexIndex] == 0U ||
            meshState.vertexAliveFlags[best.removeVertexIndex] == 0U ||
            meshState.vertexGeneration[best.keepVertexIndex] != best.keepGeneration ||
            meshState.vertexGeneration[best.removeVertexIndex] != best.removeGeneration) {
            continue;
        }
        if (!detail::validateCollapseTopologyAndOrientation(meshState, best, keepNeighbors, removeNeighbors)) {
            continue;
        }

        const std::uint32_t keepVertex = best.keepVertexIndex;
        const std::uint32_t removeVertex = best.removeVertexIndex;
        meshState.vertexPositionsMeters[keepVertex] = best.targetPositionMeters;
        meshState.vertexQuadrics[keepVertex] =
            addQuadricMatrices(meshState.vertexQuadrics[keepVertex], meshState.vertexQuadrics[removeVertex]);
        meshState.vertexFeatureMask[keepVertex] |= meshState.vertexFeatureMask[removeVertex];
        if (meshState.vertexBreaklineChainIdentifier[keepVertex] == 0U) {
            meshState.vertexBreaklineChainIdentifier[keepVertex] =
                meshState.vertexBreaklineChainIdentifier[removeVertex];
        }
        meshState.vertexAliveFlags[removeVertex] = 0U;
        ++meshState.vertexGeneration[keepVertex];

        auto& keepTriangles = meshState.vertexIncidentTriangles[keepVertex];
        meshState.vertexIncidentTriangles[removeVertex].forEach([&](std::uint32_t triangleIndex) {
            if (meshState.triangleAliveFlags[triangleIndex] == 0U) {
                return;
            }
            auto& corners = meshState.triangleVertices[triangleIndex];
            if (corners[0] == keepVertex || corners[1] == keepVertex || corners[2] == keepVertex) {
                meshState.triangleAliveFlags[triangleIndex] = 0U;
                --meshState.aliveTriangleCount;
            } else {
                for (std::uint32_t& corner : corners) {
                    if (corner == removeVertex) {
                        corner = keepVertex;
                    }
                }
                keepTriangles.pushBack(triangleIndex);
            }
        });
        meshState.vertexIncidentTriangles[removeVertex].clear();
        keepTriangles.removeDeadTriangles(meshState.triangleAliveFlags);

        detail::collectUniqueNeighbors(meshState, keepVertex, keepNeighbors);
        for (const std::uint32_t neighborVertex : keepNeighbors) {
            EdgeCollapseCandidate candidate{};
            if (evaluateCollapseCandidate(meshState, keepVertex, neighborVertex, candidate) &&
                candidate.errorSquareMeters <= errorCeilingSquareMeters) {
                candidateHeap.push_back(candidate);
                std::push_heap(candidateHeap.begin(), candidateHeap.end(), heapCompare);
            }
        }
    }
}

} // namespace derivean::engine::breaklineMeshlets
