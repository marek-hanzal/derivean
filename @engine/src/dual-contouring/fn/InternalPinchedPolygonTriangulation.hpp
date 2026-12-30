#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::dualContouring::detail {

// Triangulate a subdivided dual quad (N in [5..8]) produced when one or more sides cross a pinched saddle face.
// Midpoint vertices are strictly preferred as fan pivots so diagonals never duplicate edges shared with twin dual quads
// across the saddle face (preserving 2-manifoldness); non-convex multi-pinch polygons fall back to ear clipping.
inline void emitSubdividedPinchedPolygon(const std::array<std::uint32_t, 8>& polygonVertices,
                                         std::size_t polygonVertexCount, std::size_t preferredPivotIndex,
                                         std::uint8_t midpointVertexBitmask,
                                         const std::vector<glm::dvec3>& sharedVertexPositionsMeters,
                                         std::vector<std::uint32_t>& sharedTriangleIndices) {
    glm::dvec3 polygonNormal{0.0, 0.0, 0.0};
    for (std::size_t vertexIndex = 0U; vertexIndex < polygonVertexCount; ++vertexIndex) {
        const glm::dvec3& current = sharedVertexPositionsMeters[polygonVertices[vertexIndex]];
        const glm::dvec3& next = sharedVertexPositionsMeters[polygonVertices[(vertexIndex + 1U) % polygonVertexCount]];
        polygonNormal += glm::cross(current, next);
    }
    const double normalLength = glm::length(polygonNormal);
    if (!(normalLength > 1.0e-18) || polygonVertexCount < 4U) {
        const std::uint32_t pivotVertex = polygonVertices[preferredPivotIndex];
        for (std::size_t stepIndex = 1U; stepIndex + 1U < polygonVertexCount; ++stepIndex) {
            sharedTriangleIndices.insert(
                sharedTriangleIndices.end(),
                {pivotVertex, polygonVertices[(preferredPivotIndex + stepIndex) % polygonVertexCount],
                 polygonVertices[(preferredPivotIndex + stepIndex + 1U) % polygonVertexCount]});
        }
        return;
    }
    const glm::dvec3 unitPolygonNormal = polygonNormal / normalLength;

    // 1. A 5-vertex singly pinched quad has exactly one midpoint vertex M; fanning from M only creates diagonals
    //    incident to M (never between original quad corners), mathematically guaranteeing 2-manifoldness across twin
    //    dual quads even on flat coplanar surfaces (Schaefer, Ju, and Warren 2007).
    if (polygonVertexCount <= 5U) {
        const std::uint32_t pivotVertex = polygonVertices[preferredPivotIndex];
        for (std::size_t stepIndex = 1U; stepIndex + 1U < polygonVertexCount; ++stepIndex) {
            sharedTriangleIndices.insert(
                sharedTriangleIndices.end(),
                {pivotVertex, polygonVertices[(preferredPivotIndex + stepIndex) % polygonVertexCount],
                 polygonVertices[(preferredPivotIndex + stepIndex + 1U) % polygonVertexCount]});
        }
        return;
    }

    const auto evaluateFanMinimumSignedArea = [&](std::size_t candidatePivot, double& minimumSignedAreaOut) noexcept {
        const glm::dvec3& pivotPosition = sharedVertexPositionsMeters[polygonVertices[candidatePivot]];
        double minimumSignedArea = std::numeric_limits<double>::infinity();
        for (std::size_t stepIndex = 1U; stepIndex + 1U < polygonVertexCount; ++stepIndex) {
            const glm::dvec3& firstPosition =
                sharedVertexPositionsMeters[polygonVertices[(candidatePivot + stepIndex) % polygonVertexCount]];
            const glm::dvec3& secondPosition =
                sharedVertexPositionsMeters[polygonVertices[(candidatePivot + stepIndex + 1U) % polygonVertexCount]];
            const double signedArea =
                glm::dot(glm::cross(firstPosition - pivotPosition, secondPosition - pivotPosition), unitPolygonNormal);
            minimumSignedArea = std::min(minimumSignedArea, signedArea);
            if (signedArea < -1.0e-12) {
                minimumSignedAreaOut = minimumSignedArea;
                return false;
            }
        }
        minimumSignedAreaOut = minimumSignedArea;
        return true;
    };

    const auto emitFanFromPivot = [&](std::size_t chosenPivot) {
        const std::uint32_t pivotVertex = polygonVertices[chosenPivot];
        for (std::size_t stepIndex = 1U; stepIndex + 1U < polygonVertexCount; ++stepIndex) {
            sharedTriangleIndices.insert(sharedTriangleIndices.end(),
                                         {pivotVertex, polygonVertices[(chosenPivot + stepIndex) % polygonVertexCount],
                                          polygonVertices[(chosenPivot + stepIndex + 1U) % polygonVertexCount]});
        }
    };

    // 1. Always prefer the first pinched-face midpoint vertex when its star fan is strictly positive-area.
    double preferredMinimumArea = 0.0;
    if (evaluateFanMinimumSignedArea(preferredPivotIndex, preferredMinimumArea)) {
        emitFanFromPivot(preferredPivotIndex);
        return;
    }

    // 2. Otherwise search remaining midpoint vertices (never quad corners, avoiding shared saddle-corner diagonals).
    std::size_t bestMidpointPivot = polygonVertexCount;
    double bestMidpointMinimumArea = -std::numeric_limits<double>::infinity();
    for (std::size_t candidatePivot = 0U; candidatePivot < polygonVertexCount; ++candidatePivot) {
        if (candidatePivot == preferredPivotIndex || (midpointVertexBitmask & (1U << candidatePivot)) == 0U) {
            continue;
        }
        double candidateMinimumArea = 0.0;
        if (evaluateFanMinimumSignedArea(candidatePivot, candidateMinimumArea) &&
            candidateMinimumArea > bestMidpointMinimumArea) {
            bestMidpointMinimumArea = candidateMinimumArea;
            bestMidpointPivot = candidatePivot;
        }
    }
    if (bestMidpointPivot < polygonVertexCount) {
        emitFanFromPivot(bestMidpointPivot);
        return;
    }

    // 3. Ear-clipping fallback for genuinely reflex multi-pinch polygons (N <= 8), preferring diagonals that touch
    //    at least one midpoint vertex to preserve manifoldness across twin dual quads.
    std::array<std::uint32_t, 8> ring = polygonVertices;
    std::array<bool, 8> ringIsMidpoint{};
    for (std::size_t vertexIndex = 0U; vertexIndex < polygonVertexCount; ++vertexIndex) {
        ringIsMidpoint[vertexIndex] = (midpointVertexBitmask & (1U << vertexIndex)) != 0U;
    }
    std::size_t remaining = polygonVertexCount;
    while (remaining > 3U) {
        std::size_t chosenEar = 0U;
        bool chosenDiagonalTouchesMidpoint = false;
        double bestEarScore = -std::numeric_limits<double>::infinity();
        for (std::size_t index = 0U; index < remaining; ++index) {
            const std::size_t previousSlot = (index + remaining - 1U) % remaining;
            const std::size_t nextSlot = (index + 1U) % remaining;
            const glm::dvec3& pointA = sharedVertexPositionsMeters[ring[previousSlot]];
            const glm::dvec3& pointB = sharedVertexPositionsMeters[ring[index]];
            const glm::dvec3& pointC = sharedVertexPositionsMeters[ring[nextSlot]];
            const double signedArea = glm::dot(glm::cross(pointB - pointA, pointC - pointA), unitPolygonNormal);
            if (!(signedArea > 0.0)) {
                continue;
            }
            bool containsInteriorVertex = false;
            for (std::size_t otherIndex = 0U; otherIndex < remaining; ++otherIndex) {
                if (otherIndex == index || otherIndex == previousSlot || otherIndex == nextSlot) {
                    continue;
                }
                const glm::dvec3& testPoint = sharedVertexPositionsMeters[ring[otherIndex]];
                if (glm::dot(glm::cross(pointB - pointA, testPoint - pointA), unitPolygonNormal) >= 0.0 &&
                    glm::dot(glm::cross(pointC - pointB, testPoint - pointB), unitPolygonNormal) >= 0.0 &&
                    glm::dot(glm::cross(pointA - pointC, testPoint - pointC), unitPolygonNormal) >= 0.0) {
                    containsInteriorVertex = true;
                    break;
                }
            }
            if (containsInteriorVertex) {
                continue;
            }
            const bool diagonalTouchesMidpoint = ringIsMidpoint[previousSlot] || ringIsMidpoint[nextSlot];
            if ((diagonalTouchesMidpoint && !chosenDiagonalTouchesMidpoint) ||
                (diagonalTouchesMidpoint == chosenDiagonalTouchesMidpoint && signedArea > bestEarScore)) {
                chosenDiagonalTouchesMidpoint = diagonalTouchesMidpoint;
                bestEarScore = signedArea;
                chosenEar = index;
            }
        }
        sharedTriangleIndices.insert(
            sharedTriangleIndices.end(),
            {ring[(chosenEar + remaining - 1U) % remaining], ring[chosenEar], ring[(chosenEar + 1U) % remaining]});
        for (std::size_t shiftIndex = chosenEar; shiftIndex + 1U < remaining; ++shiftIndex) {
            ring[shiftIndex] = ring[shiftIndex + 1U];
            ringIsMidpoint[shiftIndex] = ringIsMidpoint[shiftIndex + 1U];
        }
        --remaining;
    }
    sharedTriangleIndices.insert(sharedTriangleIndices.end(), {ring[0U], ring[1U], ring[2U]});
}

} // namespace derivean::engine::dualContouring::detail
