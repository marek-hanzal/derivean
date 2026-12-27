#pragma once

#include "dual-contouring/fn/InternalPinchedFaceResolution.hpp"
#include "dual-contouring/fn/SolveQuadricErrorFunction.hpp"
#include "dual-contouring/schema/QuadricErrorFunction.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::dualContouring::detail {

// Select the quad diagonal (0-2 versus 1-3) that avoids folded triangles, prevents degenerate slivers, and preserves
// sharp quadric creases (Ju et al. 2002; Schaefer and Warren 2002, TR02-408).
[[nodiscard]] inline bool chooseFirstQuadDiagonal(
    const std::array<glm::dvec3, 4>& positionsMeters,
    const std::array<const QuadricErrorFunction*, 4>& cellQuadrics) noexcept {
    const glm::dvec3 firstSplitCrossZero =
        glm::cross(positionsMeters[1] - positionsMeters[0], positionsMeters[2] - positionsMeters[0]);
    const glm::dvec3 firstSplitCrossOne =
        glm::cross(positionsMeters[2] - positionsMeters[0], positionsMeters[3] - positionsMeters[0]);
    const glm::dvec3 secondSplitCrossZero =
        glm::cross(positionsMeters[1] - positionsMeters[0], positionsMeters[3] - positionsMeters[0]);
    const glm::dvec3 secondSplitCrossOne =
        glm::cross(positionsMeters[2] - positionsMeters[1], positionsMeters[3] - positionsMeters[1]);

    const glm::dvec3 quadNewellNormal = firstSplitCrossZero + firstSplitCrossOne;
    const bool firstSplitNonFolded =
        glm::dot(firstSplitCrossZero, quadNewellNormal) > 0.0 && glm::dot(firstSplitCrossOne, quadNewellNormal) > 0.0;
    const bool secondSplitNonFolded =
        glm::dot(secondSplitCrossZero, quadNewellNormal) > 0.0 && glm::dot(secondSplitCrossOne, quadNewellNormal) > 0.0;
    if (firstSplitNonFolded != secondSplitNonFolded) {
        return firstSplitNonFolded;
    }

    const double firstSplitAreaZero = 0.5 * glm::length(firstSplitCrossZero);
    const double firstSplitAreaOne = 0.5 * glm::length(firstSplitCrossOne);
    const double secondSplitAreaZero = 0.5 * glm::length(secondSplitCrossZero);
    const double secondSplitAreaOne = 0.5 * glm::length(secondSplitCrossOne);
    const double firstSplitMinimumArea = std::min(firstSplitAreaZero, firstSplitAreaOne);
    const double secondSplitMinimumArea = std::min(secondSplitAreaZero, secondSplitAreaOne);
    const double totalAreaScale =
        std::max(firstSplitAreaZero + firstSplitAreaOne, secondSplitAreaZero + secondSplitAreaOne);
    const double sliverAreaThreshold = 0.05 * totalAreaScale;
    const bool firstAvoidsSliver = firstSplitMinimumArea >= sliverAreaThreshold;
    const bool secondAvoidsSliver = secondSplitMinimumArea >= sliverAreaThreshold;
    if (firstAvoidsSliver != secondAvoidsSliver) {
        return firstAvoidsSliver;
    }

    const glm::dvec3 firstDiagonalMidpoint = 0.5 * (positionsMeters[0] + positionsMeters[2]);
    const glm::dvec3 secondDiagonalMidpoint = 0.5 * (positionsMeters[1] + positionsMeters[3]);
    double firstDiagonalResidual = 0.0;
    double secondDiagonalResidual = 0.0;
    for (const QuadricErrorFunction* cellQuadric : cellQuadrics) {
        firstDiagonalResidual += evaluateQuadricResidualSquareMeters(*cellQuadric, firstDiagonalMidpoint);
        secondDiagonalResidual += evaluateQuadricResidualSquareMeters(*cellQuadric, secondDiagonalMidpoint);
    }

    const double residualScale = std::max({1.0, firstDiagonalResidual, secondDiagonalResidual});
    if (std::abs(firstDiagonalResidual - secondDiagonalResidual) > 1.0e-12 * residualScale) {
        return firstDiagonalResidual < secondDiagonalResidual;
    }

    return firstSplitMinimumArea >= secondSplitMinimumArea;
}

[[nodiscard]] inline std::uint32_t findPinchedFaceArcMidpoint(const std::vector<PinchedFaceArcEntry>& pinchedFaceArcs,
                                                              QuadCellEndpoint firstEndpoint,
                                                              QuadCellEndpoint secondEndpoint) noexcept {
    if (pinchedFaceArcs.empty()) {
        return invalidDualVertexIndex;
    }
    const bool firstIsLower = firstEndpoint.cellLinearIndex < secondEndpoint.cellLinearIndex;
    const PinchedFaceArcEntry searchKey{
        .lowerCellLinearIndex = firstIsLower ? firstEndpoint.cellLinearIndex : secondEndpoint.cellLinearIndex,
        .upperCellLinearIndex = firstIsLower ? secondEndpoint.cellLinearIndex : firstEndpoint.cellLinearIndex,
        .lowerCellLocalEdgeSlot = firstIsLower ? firstEndpoint.localEdgeSlot : secondEndpoint.localEdgeSlot,
    };
    const auto iterator =
        std::lower_bound(pinchedFaceArcs.begin(), pinchedFaceArcs.end(), searchKey, comparePinchedFaceArcEntries);
    if (iterator == pinchedFaceArcs.end() || iterator->lowerCellLinearIndex != searchKey.lowerCellLinearIndex ||
        iterator->upperCellLinearIndex != searchKey.upperCellLinearIndex ||
        iterator->lowerCellLocalEdgeSlot != searchKey.lowerCellLocalEdgeSlot) {
        return invalidDualVertexIndex;
    }
    return iterator->midpointVertexIndex;
}

// Emit an outward-oriented dual quad (or a manifold subdivided polygon when one or more sides cross a pinched
// four-crossing saddle face, following Schaefer, Ju, and Warren 2007).
inline void emitOrientedDualQuad(const std::array<QuadCellEndpoint, 4>& rawEndpoints, bool solidAtLowerEndpoint,
                                 const std::vector<std::uint32_t>& cellToActiveSlot,
                                 const std::vector<std::array<std::uint32_t, 12>>& activeCellEdgeVertices,
                                 const std::vector<PinchedFaceArcEntry>& pinchedFaceArcs,
                                 const std::vector<glm::dvec3>& sharedVertexPositionsMeters,
                                 const std::vector<QuadricErrorFunction>& dualVertexQuadrics,
                                 std::vector<std::uint32_t>& sharedTriangleIndices, std::uint32_t& emittedQuadCount) {
    const std::array<QuadCellEndpoint, 4> orderedEndpoints =
        solidAtLowerEndpoint
            ? rawEndpoints
            : std::array<QuadCellEndpoint, 4>{rawEndpoints[0], rawEndpoints[3], rawEndpoints[2], rawEndpoints[1]};

    std::array<std::uint32_t, 4> vertexIndices{};
    std::array<glm::dvec3, 4> positionsMeters{};
    std::array<const QuadricErrorFunction*, 4> cellQuadrics{};
    for (std::size_t cornerSlot = 0U; cornerSlot < 4U; ++cornerSlot) {
        const std::uint32_t activeSlot = cellToActiveSlot[orderedEndpoints[cornerSlot].cellLinearIndex];
        if (activeSlot == invalidDualVertexIndex) {
            return;
        }
        const std::uint32_t dualVertexIndex =
            activeCellEdgeVertices[activeSlot][orderedEndpoints[cornerSlot].localEdgeSlot];
        if (dualVertexIndex == invalidDualVertexIndex) {
            return;
        }
        vertexIndices[cornerSlot] = dualVertexIndex;
        positionsMeters[cornerSlot] = sharedVertexPositionsMeters[dualVertexIndex];
        cellQuadrics[cornerSlot] = &dualVertexQuadrics[dualVertexIndex];
    }

    if (!pinchedFaceArcs.empty()) {
        std::array<std::uint32_t, 8> polygonVertices{};
        std::size_t polygonVertexCount = 0U;
        std::size_t fanPivotIndex = 0U;
        bool hasSubdividedSide = false;
        for (std::size_t sideIndex = 0U; sideIndex < 4U; ++sideIndex) {
            polygonVertices[polygonVertexCount++] = vertexIndices[sideIndex];
            const std::uint32_t midpointVertexIndex = findPinchedFaceArcMidpoint(
                pinchedFaceArcs, orderedEndpoints[sideIndex], orderedEndpoints[(sideIndex + 1U) % 4U]);
            if (midpointVertexIndex != invalidDualVertexIndex) {
                if (!hasSubdividedSide) {
                    fanPivotIndex = polygonVertexCount;
                    hasSubdividedSide = true;
                }
                polygonVertices[polygonVertexCount++] = midpointVertexIndex;
            }
        }
        if (hasSubdividedSide) {
            const std::uint32_t pivotVertex = polygonVertices[fanPivotIndex];
            for (std::size_t stepIndex = 1U; stepIndex + 1U < polygonVertexCount; ++stepIndex) {
                const std::uint32_t firstVertex = polygonVertices[(fanPivotIndex + stepIndex) % polygonVertexCount];
                const std::uint32_t secondVertex =
                    polygonVertices[(fanPivotIndex + stepIndex + 1U) % polygonVertexCount];
                sharedTriangleIndices.insert(sharedTriangleIndices.end(), {pivotVertex, firstVertex, secondVertex});
            }
            ++emittedQuadCount;
            return;
        }
    }

    if (chooseFirstQuadDiagonal(positionsMeters, cellQuadrics)) {
        sharedTriangleIndices.push_back(vertexIndices[0]);
        sharedTriangleIndices.push_back(vertexIndices[1]);
        sharedTriangleIndices.push_back(vertexIndices[2]);
        sharedTriangleIndices.push_back(vertexIndices[0]);
        sharedTriangleIndices.push_back(vertexIndices[2]);
        sharedTriangleIndices.push_back(vertexIndices[3]);
    } else {
        sharedTriangleIndices.push_back(vertexIndices[0]);
        sharedTriangleIndices.push_back(vertexIndices[1]);
        sharedTriangleIndices.push_back(vertexIndices[3]);
        sharedTriangleIndices.push_back(vertexIndices[1]);
        sharedTriangleIndices.push_back(vertexIndices[2]);
        sharedTriangleIndices.push_back(vertexIndices[3]);
    }
    ++emittedQuadCount;
}

} // namespace derivean::engine::dualContouring::detail
