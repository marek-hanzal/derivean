#pragma once

#include "dual-contouring/fn/SolveQuadricErrorFunction.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::dualContouring::detail {

inline constexpr std::uint8_t invalidSurfaceComponent = 255U;

struct CellSurfaceDecomposition {
    std::array<std::uint8_t, 12> edgeToComponent{
        invalidSurfaceComponent, invalidSurfaceComponent, invalidSurfaceComponent, invalidSurfaceComponent,
        invalidSurfaceComponent, invalidSurfaceComponent, invalidSurfaceComponent, invalidSurfaceComponent,
        invalidSurfaceComponent, invalidSurfaceComponent, invalidSurfaceComponent, invalidSurfaceComponent,
    };
    std::uint8_t componentCount = 0U;
};

struct CellFaceTopology {
    std::array<std::uint8_t, 4> cornerIndices{};
    std::array<std::uint8_t, 4> edgeIndices{};
};

inline constexpr std::array<std::array<std::uint8_t, 2>, 12> cellEdgeCornerPairs{{
    {0U, 1U},
    {2U, 3U},
    {4U, 5U},
    {6U, 7U},
    {0U, 2U},
    {1U, 3U},
    {4U, 6U},
    {5U, 7U},
    {0U, 4U},
    {1U, 5U},
    {2U, 6U},
    {3U, 7U},
}};

// Opposite faces of adjacent cells enumerate their four shared grid corners in identical cyclic order so bilinear
// asymptotic-decider saddle disambiguation (Nielson and Hamann 1991) produces matching surface sheet pairings across
// every shared face (Schaefer and Warren 2002, TR02-408; Schaefer, Ju, and Warren 2007).
inline constexpr std::array<CellFaceTopology, 6> cellFaceTopologies{{
    CellFaceTopology{.cornerIndices = {0U, 2U, 6U, 4U}, .edgeIndices = {4U, 10U, 6U, 8U}},
    CellFaceTopology{.cornerIndices = {1U, 3U, 7U, 5U}, .edgeIndices = {5U, 11U, 7U, 9U}},
    CellFaceTopology{.cornerIndices = {0U, 1U, 5U, 4U}, .edgeIndices = {0U, 9U, 2U, 8U}},
    CellFaceTopology{.cornerIndices = {2U, 3U, 7U, 6U}, .edgeIndices = {1U, 11U, 3U, 10U}},
    CellFaceTopology{.cornerIndices = {0U, 1U, 3U, 2U}, .edgeIndices = {0U, 5U, 1U, 4U}},
    CellFaceTopology{.cornerIndices = {4U, 5U, 7U, 6U}, .edgeIndices = {2U, 7U, 3U, 6U}},
}};

// Decide the bilinear asymptotic-decider contour pairing on a four-crossing face (Nielson and Hamann 1991): returns
// true when edges (0, 1) and (2, 3) are linked, or false when edges (3, 0) and (1, 2) are linked.
[[nodiscard]] inline bool decideFourCrossingFacePairing(double distanceZero, double distanceOne, double distanceTwo,
                                                        double distanceThree) noexcept {
    const double denominator = (distanceZero + distanceTwo) - (distanceOne + distanceThree);
    const double saddleDistance = std::abs(denominator) > 1.0e-30
                                      ? (distanceZero * distanceTwo - distanceOne * distanceThree) / denominator
                                      : 0.25 * (distanceZero + distanceOne + distanceTwo + distanceThree);
    return isSignedDistanceSolid(saddleDistance) == isSignedDistanceSolid(distanceZero);
}

// Decompose a grid cell's sign-changing edges into disjoint manifold surface cycles using bilinear asymptotic-decider
// disambiguation on four-crossing faces (Nielson and Hamann 1991; Schaefer and Warren 2002, TR02-408; Schaefer, Ju,
// and Warren 2007).
[[nodiscard]] inline CellSurfaceDecomposition decomposeCellSurfaceComponents(const HermiteSampledGrid& sampledGrid,
                                                                             std::uint32_t cellIndexX,
                                                                             std::uint32_t cellIndexY,
                                                                             std::uint32_t cellIndexZ) noexcept {
    const DualContouringGridSpecification& specification = sampledGrid.specification;
    const std::size_t strideY = static_cast<std::size_t>(specification.cellCountX) + 1U;
    const std::size_t strideZ = strideY * (static_cast<std::size_t>(specification.cellCountY) + 1U);
    const double* distanceData = sampledGrid.cornerSignedDistancesMeters.data() +
                                 static_cast<std::size_t>(cellIndexZ) * strideZ +
                                 static_cast<std::size_t>(cellIndexY) * strideY + static_cast<std::size_t>(cellIndexX);
    const std::array<double, 8> cornerDistances{
        distanceData[0U],
        distanceData[1U],
        distanceData[strideY],
        distanceData[strideY + 1U],
        distanceData[strideZ],
        distanceData[strideZ + 1U],
        distanceData[strideZ + strideY],
        distanceData[strideZ + strideY + 1U],
    };
    std::array<bool, 8> cornerSolid{};
    std::uint8_t solidCornerCount = 0U;
    for (std::size_t cornerSlot = 0U; cornerSlot < 8U; ++cornerSlot) {
        const bool isSolid = isSignedDistanceSolid(cornerDistances[cornerSlot]);
        cornerSolid[cornerSlot] = isSolid;
        solidCornerCount += static_cast<std::uint8_t>(isSolid ? 1U : 0U);
    }

    CellSurfaceDecomposition decomposition{};
    if (solidCornerCount == 0U || solidCornerCount == 8U) {
        return decomposition;
    }

    std::array<bool, 12> edgeActive{};
    for (std::size_t edgeSlot = 0U; edgeSlot < 12U; ++edgeSlot) {
        edgeActive[edgeSlot] =
            cornerSolid[cellEdgeCornerPairs[edgeSlot][0]] != cornerSolid[cellEdgeCornerPairs[edgeSlot][1]];
    }

    std::array<std::array<std::uint8_t, 2>, 12> edgeNeighbors{};
    std::array<std::uint8_t, 12> edgeNeighborCount{};
    const auto linkEdges = [&](std::uint8_t firstEdge, std::uint8_t secondEdge) noexcept {
        if (edgeNeighborCount[firstEdge] < 2U) {
            edgeNeighbors[firstEdge][edgeNeighborCount[firstEdge]++] = secondEdge;
        }
        if (edgeNeighborCount[secondEdge] < 2U) {
            edgeNeighbors[secondEdge][edgeNeighborCount[secondEdge]++] = firstEdge;
        }
    };

    for (const CellFaceTopology& face : cellFaceTopologies) {
        std::array<std::uint8_t, 4> activeFaceEdges{};
        std::uint8_t activeFaceEdgeCount = 0U;
        for (const std::uint8_t edgeIndex : face.edgeIndices) {
            if (edgeActive[edgeIndex]) {
                activeFaceEdges[activeFaceEdgeCount++] = edgeIndex;
            }
        }
        if (activeFaceEdgeCount == 2U) {
            linkEdges(activeFaceEdges[0], activeFaceEdges[1]);
        } else if (activeFaceEdgeCount == 4U) {
            const double distanceZero = cornerDistances[face.cornerIndices[0]];
            const double distanceOne = cornerDistances[face.cornerIndices[1]];
            const double distanceTwo = cornerDistances[face.cornerIndices[2]];
            const double distanceThree = cornerDistances[face.cornerIndices[3]];
            if (decideFourCrossingFacePairing(distanceZero, distanceOne, distanceTwo, distanceThree)) {
                linkEdges(face.edgeIndices[0], face.edgeIndices[1]);
                linkEdges(face.edgeIndices[2], face.edgeIndices[3]);
            } else {
                linkEdges(face.edgeIndices[3], face.edgeIndices[0]);
                linkEdges(face.edgeIndices[1], face.edgeIndices[2]);
            }
        }
    }

    for (std::uint8_t seedEdge = 0U; seedEdge < 12U; ++seedEdge) {
        if (!edgeActive[seedEdge] || decomposition.edgeToComponent[seedEdge] != invalidSurfaceComponent) {
            continue;
        }
        const std::uint8_t componentIdentifier = decomposition.componentCount++;
        std::array<std::uint8_t, 12> queue{};
        std::size_t queueHead = 0U;
        std::size_t queueTail = 0U;
        decomposition.edgeToComponent[seedEdge] = componentIdentifier;
        queue[queueTail++] = seedEdge;

        while (queueHead < queueTail) {
            const std::uint8_t currentEdge = queue[queueHead++];
            for (std::uint8_t neighborSlot = 0U; neighborSlot < edgeNeighborCount[currentEdge]; ++neighborSlot) {
                const std::uint8_t neighborEdge = edgeNeighbors[currentEdge][neighborSlot];
                if (decomposition.edgeToComponent[neighborEdge] == invalidSurfaceComponent) {
                    decomposition.edgeToComponent[neighborEdge] = componentIdentifier;
                    queue[queueTail++] = neighborEdge;
                }
            }
        }
    }

    return decomposition;
}

[[nodiscard]] inline const HermiteEdgeCrossing& readCellEdgeCrossing(const HermiteSampledGrid& sampledGrid,
                                                                     std::uint32_t cellIndexX, std::uint32_t cellIndexY,
                                                                     std::uint32_t cellIndexZ,
                                                                     std::uint8_t localEdgeSlot) noexcept {
    const DualContouringGridSpecification& specification = sampledGrid.specification;
    const auto edgeSlot = static_cast<std::uint32_t>(localEdgeSlot);
    if (edgeSlot < 4U) {
        const std::uint32_t offsetY = edgeSlot & 1U;
        const std::uint32_t offsetZ = (edgeSlot >> 1U) & 1U;
        return sampledGrid.edgeCrossingsAlongX[computeEdgeAlongXLinearIndex(
            specification, cellIndexX, cellIndexY + offsetY, cellIndexZ + offsetZ)];
    }
    if (edgeSlot < 8U) {
        const std::uint32_t localIndex = edgeSlot - 4U;
        const std::uint32_t offsetX = localIndex & 1U;
        const std::uint32_t offsetZ = (localIndex >> 1U) & 1U;
        return sampledGrid.edgeCrossingsAlongY[computeEdgeAlongYLinearIndex(specification, cellIndexX + offsetX,
                                                                            cellIndexY, cellIndexZ + offsetZ)];
    }
    const std::uint32_t localIndex = edgeSlot - 8U;
    const std::uint32_t offsetX = localIndex & 1U;
    const std::uint32_t offsetY = (localIndex >> 1U) & 1U;
    return sampledGrid.edgeCrossingsAlongZ[computeEdgeAlongZLinearIndex(specification, cellIndexX + offsetX,
                                                                        cellIndexY + offsetY, cellIndexZ)];
}

} // namespace derivean::engine::dualContouring::detail
