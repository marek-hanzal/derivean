#pragma once

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/schema/SimplificationMeshState.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::breaklineMeshlets::detail {

struct EdgeCollapseCandidate {
    double errorSquareMeters = 0.0;
    std::uint32_t keepVertexIndex = 0U;
    std::uint32_t removeVertexIndex = 0U;
    std::uint32_t keepGeneration = 0U;
    std::uint32_t removeGeneration = 0U;
    glm::dvec3 targetPositionMeters{};
};

[[nodiscard]] inline double computePlanformDoubleAreaSquareMeters(glm::dvec3 vertexZero, glm::dvec3 vertexOne,
                                                                  glm::dvec3 vertexTwo) noexcept {
    const double deltaOneX = vertexOne.x - vertexZero.x;
    const double deltaOneZ = vertexOne.z - vertexZero.z;
    const double deltaTwoX = vertexTwo.x - vertexZero.x;
    const double deltaTwoZ = vertexTwo.z - vertexZero.z;
    return deltaOneZ * deltaTwoX - deltaOneX * deltaTwoZ;
}

[[nodiscard]] inline bool isBreaklineEdgePair(const SimplificationMeshState& meshState, std::uint32_t firstVertex,
                                              std::uint32_t secondVertex) noexcept {
    if (meshState.vertexFeatureMask[firstVertex] == 0U || meshState.vertexFeatureMask[secondVertex] == 0U) {
        return false;
    }
    const std::uint32_t firstChain = meshState.vertexBreaklineChainIdentifier[firstVertex];
    const std::uint32_t secondChain = meshState.vertexBreaklineChainIdentifier[secondVertex];
    if (firstChain != 0U || secondChain != 0U) {
        return firstChain != 0U && firstChain == secondChain;
    }
    return (meshState.vertexFeatureMask[firstVertex] & meshState.vertexFeatureMask[secondVertex]) != 0U;
}

inline void collectUniqueNeighbors(const SimplificationMeshState& meshState, std::uint32_t vertexIndex,
                                   std::vector<std::uint32_t>& neighborVertices) {
    neighborVertices.clear();
    meshState.vertexIncidentTriangles[vertexIndex].forEach([&](std::uint32_t triangleIndex) {
        if (meshState.triangleAliveFlags[triangleIndex] == 0U) {
            return;
        }
        for (const std::uint32_t cornerVertex : meshState.triangleVertices[triangleIndex]) {
            if (cornerVertex != vertexIndex) {
                neighborVertices.push_back(cornerVertex);
            }
        }
    });
    std::sort(neighborVertices.begin(), neighborVertices.end());
    neighborVertices.erase(std::unique(neighborVertices.begin(), neighborVertices.end()), neighborVertices.end());
}

[[nodiscard]] inline std::uint32_t countBreaklineDegree(const SimplificationMeshState& meshState,
                                                        std::uint32_t vertexIndex,
                                                        const std::vector<std::uint32_t>& neighbors) noexcept {
    std::uint32_t degree = 0U;
    for (const std::uint32_t neighbor : neighbors) {
        if (isBreaklineEdgePair(meshState, vertexIndex, neighbor)) {
            ++degree;
        }
    }
    return degree;
}

[[nodiscard]] inline bool validateCollapseTopologyAndOrientation(const SimplificationMeshState& meshState,
                                                                 const EdgeCollapseCandidate& candidate,
                                                                 std::vector<std::uint32_t>& keepNeighbors,
                                                                 std::vector<std::uint32_t>& removeNeighbors) {
    const std::uint32_t keepVertex = candidate.keepVertexIndex;
    const std::uint32_t removeVertex = candidate.removeVertexIndex;

    std::uint32_t sharedTriangleCount = 0U;
    meshState.vertexIncidentTriangles[keepVertex].forEach([&](std::uint32_t triangleIndex) noexcept {
        if (meshState.triangleAliveFlags[triangleIndex] == 0U) {
            return;
        }
        const auto& corners = meshState.triangleVertices[triangleIndex];
        if (corners[0] == removeVertex || corners[1] == removeVertex || corners[2] == removeVertex) {
            ++sharedTriangleCount;
        }
    });
    if (sharedTriangleCount != 2U) {
        return false;
    }

    collectUniqueNeighbors(meshState, keepVertex, keepNeighbors);
    collectUniqueNeighbors(meshState, removeVertex, removeNeighbors);

    std::uint32_t commonNeighborCount = 0U;
    std::size_t keepIterator = 0U;
    std::size_t removeIterator = 0U;
    while (keepIterator < keepNeighbors.size() && removeIterator < removeNeighbors.size()) {
        if (keepNeighbors[keepIterator] == removeNeighbors[removeIterator]) {
            ++commonNeighborCount;
            ++keepIterator;
            ++removeIterator;
        } else if (keepNeighbors[keepIterator] < removeNeighbors[removeIterator]) {
            ++keepIterator;
        } else {
            ++removeIterator;
        }
    }
    if (commonNeighborCount != sharedTriangleCount) {
        return false;
    }

    if (meshState.vertexFeatureMask[removeVertex] != 0U &&
        countBreaklineDegree(meshState, removeVertex, removeNeighbors) != 2U) {
        return false;
    }

    const auto checkIncidentRing = [&](std::uint32_t ringVertex) noexcept {
        bool validRing = true;
        meshState.vertexIncidentTriangles[ringVertex].forEach([&](std::uint32_t triangleIndex) noexcept {
            if (!validRing || meshState.triangleAliveFlags[triangleIndex] == 0U) {
                return;
            }
            const auto& corners = meshState.triangleVertices[triangleIndex];
            const bool touchesKeep = (corners[0] == keepVertex || corners[1] == keepVertex || corners[2] == keepVertex);
            const bool touchesRemove =
                (corners[0] == removeVertex || corners[1] == removeVertex || corners[2] == removeVertex);
            if (touchesKeep && touchesRemove) {
                return;
            }
            const glm::dvec3 oldPointZero = meshState.vertexPositionsMeters[corners[0]];
            const glm::dvec3 oldPointOne = meshState.vertexPositionsMeters[corners[1]];
            const glm::dvec3 oldPointTwo = meshState.vertexPositionsMeters[corners[2]];
            const glm::dvec3 newPointZero = (corners[0] == keepVertex || corners[0] == removeVertex)
                                                ? candidate.targetPositionMeters
                                                : oldPointZero;
            const glm::dvec3 newPointOne =
                (corners[1] == keepVertex || corners[1] == removeVertex) ? candidate.targetPositionMeters : oldPointOne;
            const glm::dvec3 newPointTwo =
                (corners[2] == keepVertex || corners[2] == removeVertex) ? candidate.targetPositionMeters : oldPointTwo;

            const double doubleArea = computePlanformDoubleAreaSquareMeters(newPointZero, newPointOne, newPointTwo);
            if (!(doubleArea > 2.0 * minimumValidPlanformTriangleAreaSquareMeters)) {
                validRing = false;
                return;
            }
            const glm::dvec3 oldNormal = glm::cross(oldPointOne - oldPointZero, oldPointTwo - oldPointZero);
            const glm::dvec3 newNormal = glm::cross(newPointOne - newPointZero, newPointTwo - newPointZero);
            if (glm::dot(oldNormal, newNormal) <= 0.0) {
                validRing = false;
            }
        });
        return validRing;
    };

    return checkIncidentRing(keepVertex) && checkIncidentRing(removeVertex);
}

} // namespace derivean::engine::breaklineMeshlets::detail
