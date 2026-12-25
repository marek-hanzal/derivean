#pragma once

#include "dual-contouring/fn/InternalCellSurfaceComponents.hpp"
#include "dual-contouring/fn/SolveQuadricErrorFunction.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "dual-contouring/schema/QuadricErrorFunction.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <tuple>
#include <vector>

namespace derivean::engine::dualContouring::detail {

inline constexpr std::uint32_t invalidDualVertexIndex = std::numeric_limits<std::uint32_t>::max();

struct QuadCellEndpoint {
    std::size_t cellLinearIndex = 0U;
    std::uint8_t localEdgeSlot = 0U;
};

struct PinchedFaceArcEntry {
    std::size_t lowerCellLinearIndex = 0U;
    std::size_t upperCellLinearIndex = 0U;
    std::uint8_t lowerCellLocalEdgeSlot = 0U;
    std::uint32_t midpointVertexIndex = invalidDualVertexIndex;
};

struct PinchedFaceResolutionState {
    const HermiteSampledGrid& sampledGrid;
    const std::vector<std::uint32_t>& cellToActiveSlot;
    const std::vector<std::array<std::uint32_t, 12>>& activeCellEdgeVertices;
    std::vector<glm::dvec3>& sharedVertexPositionsMeters;
    std::vector<QuadricErrorFunction>& dualVertexQuadrics;
    std::vector<PinchedFaceArcEntry>& pinchedFaceArcs;
};

struct PinchedArcVertexCandidate {
    glm::dvec3 positionMeters{};
    glm::dvec3 massPointMeters{};
    QuadricErrorFunction quadric{};
};

[[nodiscard]] inline bool comparePinchedFaceArcEntries(const PinchedFaceArcEntry& firstEntry,
                                                       const PinchedFaceArcEntry& secondEntry) noexcept {
    return std::tie(firstEntry.lowerCellLinearIndex, firstEntry.upperCellLinearIndex,
                    firstEntry.lowerCellLocalEdgeSlot) < std::tie(secondEntry.lowerCellLinearIndex,
                                                                  secondEntry.upperCellLinearIndex,
                                                                  secondEntry.lowerCellLocalEdgeSlot);
}

[[nodiscard]] inline PinchedArcVertexCandidate buildPinchedArcVertexCandidate(
    const HermiteSampledGrid& sampledGrid, std::array<std::uint32_t, 3> lowerCellCoordinates,
    std::array<std::uint8_t, 2> arcLocalEdgeSlots, glm::dvec3 faceMinimumMeters, glm::dvec3 faceMaximumMeters,
    glm::dvec3 isolatedCornerMeters, glm::dvec3 lowerPinchedVertexMeters,
    glm::dvec3 upperPinchedVertexMeters) noexcept {
    const DualContouringGridSpecification& specification = sampledGrid.specification;
    const glm::dvec3 faceCenterMeters = 0.5 * (faceMinimumMeters + faceMaximumMeters);
    QuadricErrorFunction arcQuadric = initializeQuadricErrorFunction(faceCenterMeters);
    glm::dvec3 crossingPositionSumMeters{};
    std::uint32_t validCrossingCount = 0U;

    for (const std::uint8_t localEdgeSlot : arcLocalEdgeSlots) {
        const HermiteEdgeCrossing& crossing = readCellEdgeCrossing(
            sampledGrid, lowerCellCoordinates[0], lowerCellCoordinates[1], lowerCellCoordinates[2], localEdgeSlot);
        if (crossing.valid) {
            accumulateQuadricPlane(arcQuadric, crossing.positionMeters, crossing.unitNormal);
            crossingPositionSumMeters += crossing.positionMeters;
            ++validCrossingCount;
        }
    }

    const glm::dvec3 massPointMeters =
        validCrossingCount > 0U
            ? glm::clamp(crossingPositionSumMeters / static_cast<double>(validCrossingCount), faceMinimumMeters,
                         faceMaximumMeters)
            : glm::clamp(0.5 * (faceCenterMeters + isolatedCornerMeters), faceMinimumMeters, faceMaximumMeters);
    const QuadricSolution solution = solveQuadricErrorFunction(arcQuadric, faceMinimumMeters, faceMaximumMeters,
                                                               specification.relativeSingularValueThreshold, true);
    glm::dvec3 selectedPositionMeters = solution.positionMeters;

    const double minimumSeparationMeters = 1.0e-3 * specification.cellSpacingMeters;
    const auto isTooCloseToEndpoints = [&](glm::dvec3 candidateMeters) noexcept {
        return glm::length(candidateMeters - lowerPinchedVertexMeters) < minimumSeparationMeters ||
               glm::length(candidateMeters - upperPinchedVertexMeters) < minimumSeparationMeters;
    };
    if (isTooCloseToEndpoints(selectedPositionMeters)) {
        selectedPositionMeters = !isTooCloseToEndpoints(massPointMeters)
                                     ? massPointMeters
                                     : glm::clamp(massPointMeters + 0.05 * (isolatedCornerMeters - massPointMeters),
                                                  faceMinimumMeters, faceMaximumMeters);
    }

    return PinchedArcVertexCandidate{selectedPositionMeters, massPointMeters, arcQuadric};
}

inline void resolveSinglePinchedInteriorFace(PinchedFaceResolutionState& state,
                                             std::array<std::uint32_t, 3> lowerCellCoordinates,
                                             std::array<std::uint32_t, 3> upperCellCoordinates,
                                             std::size_t positiveFaceIndex, std::size_t negativeFaceIndex,
                                             std::array<bool, 4> edgeIsInteriorFlags) {
    const DualContouringGridSpecification& specification = state.sampledGrid.specification;
    const std::size_t lowerCellLinearIndex = computeCellLinearIndex(specification, lowerCellCoordinates[0],
                                                                    lowerCellCoordinates[1], lowerCellCoordinates[2]);
    const std::size_t upperCellLinearIndex = computeCellLinearIndex(specification, upperCellCoordinates[0],
                                                                    upperCellCoordinates[1], upperCellCoordinates[2]);
    const std::uint32_t lowerActiveSlot = state.cellToActiveSlot[lowerCellLinearIndex];
    const std::uint32_t upperActiveSlot = state.cellToActiveSlot[upperCellLinearIndex];
    if (lowerActiveSlot == invalidDualVertexIndex || upperActiveSlot == invalidDualVertexIndex) {
        return;
    }

    const CellFaceTopology& positiveFace = cellFaceTopologies[positiveFaceIndex];
    const CellFaceTopology& negativeFace = cellFaceTopologies[negativeFaceIndex];
    const std::uint32_t lowerVertexIndex = state.activeCellEdgeVertices[lowerActiveSlot][positiveFace.edgeIndices[0]];
    const std::uint32_t upperVertexIndex = state.activeCellEdgeVertices[upperActiveSlot][negativeFace.edgeIndices[0]];
    if (lowerVertexIndex == invalidDualVertexIndex || upperVertexIndex == invalidDualVertexIndex) {
        return;
    }
    for (std::size_t edgeSlot = 1U; edgeSlot < 4U; ++edgeSlot) {
        if (state.activeCellEdgeVertices[lowerActiveSlot][positiveFace.edgeIndices[edgeSlot]] != lowerVertexIndex ||
            state.activeCellEdgeVertices[upperActiveSlot][negativeFace.edgeIndices[edgeSlot]] != upperVertexIndex) {
            return;
        }
    }

    std::array<glm::dvec3, 4> cornerPositionsMeters{};
    std::array<double, 4> cornerDistancesMeters{};
    for (std::size_t cornerSlot = 0U; cornerSlot < 4U; ++cornerSlot) {
        const std::uint32_t localCorner = positiveFace.cornerIndices[cornerSlot];
        const std::uint32_t cornerX = lowerCellCoordinates[0] + (localCorner & 1U);
        const std::uint32_t cornerY = lowerCellCoordinates[1] + ((localCorner >> 1U) & 1U);
        const std::uint32_t cornerZ = lowerCellCoordinates[2] + ((localCorner >> 2U) & 1U);
        cornerPositionsMeters[cornerSlot] = computeCornerPositionMeters(specification, cornerX, cornerY, cornerZ);
        cornerDistancesMeters[cornerSlot] =
            state.sampledGrid
                .cornerSignedDistancesMeters[computeCornerLinearIndex(specification, cornerX, cornerY, cornerZ)];
    }

    const bool pairZeroWithOne = decideFourCrossingFacePairing(cornerDistancesMeters[0], cornerDistancesMeters[1],
                                                               cornerDistancesMeters[2], cornerDistancesMeters[3]);
    const std::array<std::size_t, 2> firstArcSlots =
        pairZeroWithOne ? std::array<std::size_t, 2>{0U, 1U} : std::array<std::size_t, 2>{3U, 0U};
    const std::array<std::size_t, 2> secondArcSlots =
        pairZeroWithOne ? std::array<std::size_t, 2>{2U, 3U} : std::array<std::size_t, 2>{1U, 2U};
    if (!((edgeIsInteriorFlags[firstArcSlots[0]] || edgeIsInteriorFlags[firstArcSlots[1]]) &&
          (edgeIsInteriorFlags[secondArcSlots[0]] || edgeIsInteriorFlags[secondArcSlots[1]]))) {
        return;
    }

    const glm::dvec3 faceMinimumMeters = glm::min(glm::min(cornerPositionsMeters[0], cornerPositionsMeters[1]),
                                                  glm::min(cornerPositionsMeters[2], cornerPositionsMeters[3]));
    const glm::dvec3 faceMaximumMeters = glm::max(glm::max(cornerPositionsMeters[0], cornerPositionsMeters[1]),
                                                  glm::max(cornerPositionsMeters[2], cornerPositionsMeters[3]));
    const glm::dvec3 firstIsolatedCorner = cornerPositionsMeters[pairZeroWithOne ? 1U : 0U];
    const glm::dvec3 secondIsolatedCorner = cornerPositionsMeters[pairZeroWithOne ? 3U : 2U];
    const std::array<std::uint8_t, 2> firstArcEdges{positiveFace.edgeIndices[firstArcSlots[0]],
                                                    positiveFace.edgeIndices[firstArcSlots[1]]};
    const std::array<std::uint8_t, 2> secondArcEdges{positiveFace.edgeIndices[secondArcSlots[0]],
                                                     positiveFace.edgeIndices[secondArcSlots[1]]};

    PinchedArcVertexCandidate firstCandidate = buildPinchedArcVertexCandidate(
        state.sampledGrid, lowerCellCoordinates, firstArcEdges, faceMinimumMeters, faceMaximumMeters,
        firstIsolatedCorner, state.sharedVertexPositionsMeters[lowerVertexIndex],
        state.sharedVertexPositionsMeters[upperVertexIndex]);
    PinchedArcVertexCandidate secondCandidate = buildPinchedArcVertexCandidate(
        state.sampledGrid, lowerCellCoordinates, secondArcEdges, faceMinimumMeters, faceMaximumMeters,
        secondIsolatedCorner, state.sharedVertexPositionsMeters[lowerVertexIndex],
        state.sharedVertexPositionsMeters[upperVertexIndex]);

    const double minimumSeparationMeters = 1.0e-3 * specification.cellSpacingMeters;
    if (glm::length(firstCandidate.positionMeters - secondCandidate.positionMeters) < minimumSeparationMeters) {
        firstCandidate.positionMeters = firstCandidate.massPointMeters;
        secondCandidate.positionMeters = secondCandidate.massPointMeters;
        if (glm::length(firstCandidate.positionMeters - secondCandidate.positionMeters) < minimumSeparationMeters) {
            firstCandidate.positionMeters = glm::clamp(
                firstCandidate.massPointMeters + 0.05 * (firstIsolatedCorner - firstCandidate.massPointMeters),
                faceMinimumMeters, faceMaximumMeters);
            secondCandidate.positionMeters = glm::clamp(
                secondCandidate.massPointMeters + 0.05 * (secondIsolatedCorner - secondCandidate.massPointMeters),
                faceMinimumMeters, faceMaximumMeters);
        }
    }

    const auto appendArcMidpoint = [&](const PinchedArcVertexCandidate& candidate,
                                       std::array<std::uint8_t, 2> localEdges) {
        const auto midpointIndex = static_cast<std::uint32_t>(state.sharedVertexPositionsMeters.size());
        state.sharedVertexPositionsMeters.push_back(candidate.positionMeters);
        state.dualVertexQuadrics.push_back(candidate.quadric);
        for (const std::uint8_t localEdgeSlot : localEdges) {
            state.pinchedFaceArcs.push_back(
                PinchedFaceArcEntry{lowerCellLinearIndex, upperCellLinearIndex, localEdgeSlot, midpointIndex});
        }
    };
    appendArcMidpoint(firstCandidate, firstArcEdges);
    appendArcMidpoint(secondCandidate, secondArcEdges);
}

// Detect every interior four-crossing saddle face whose two bilinear contour arcs (Nielson and Hamann 1991) collapse
// onto the same dual vertex pair across adjacent single-component cells, and insert one face-clamped QEF midpoint per
// arc so every emitted dual edge remains strictly two-manifold (Schaefer and Warren 2002, TR02-408; Schaefer, Ju, and
// Warren 2007).
inline void resolvePinchedFourCrossingFaces(PinchedFaceResolutionState& state) {
    const DualContouringGridSpecification& specification = state.sampledGrid.specification;
    const bool hasHorizontalMargin = specification.horizontalInteriorCellMargin > 0U;
    for (std::uint32_t cellIndexZ = 0U; cellIndexZ < specification.cellCountZ; ++cellIndexZ) {
        for (std::uint32_t cellIndexY = 0U; cellIndexY < specification.cellCountY; ++cellIndexY) {
            for (std::uint32_t cellIndexX = 0U; cellIndexX < specification.cellCountX; ++cellIndexX) {
                const std::size_t cellLinearIndex =
                    computeCellLinearIndex(specification, cellIndexX, cellIndexY, cellIndexZ);
                if (state.cellToActiveSlot[cellLinearIndex] == invalidDualVertexIndex) {
                    continue;
                }
                const std::array<std::uint32_t, 3> lowerCoordinates{cellIndexX, cellIndexY, cellIndexZ};
                const bool hasNextX = cellIndexX + 1U < specification.cellCountX;
                const bool hasNextY = cellIndexY + 1U < specification.cellCountY;
                const bool hasNextZ = cellIndexZ + 1U < specification.cellCountZ;
                const bool lowerX = hasHorizontalMargin || cellIndexX >= 1U;
                const bool upperX = hasHorizontalMargin || hasNextX;
                const bool lowerZ = hasHorizontalMargin || cellIndexZ >= 1U;
                const bool upperZ = hasHorizontalMargin || hasNextZ;
                if (hasNextX) {
                    resolveSinglePinchedInteriorFace(state, lowerCoordinates, {cellIndexX + 1U, cellIndexY, cellIndexZ},
                                                     1U, 0U, {lowerZ, hasNextY, upperZ, cellIndexY >= 1U});
                }
                if (hasNextY) {
                    resolveSinglePinchedInteriorFace(state, lowerCoordinates, {cellIndexX, cellIndexY + 1U, cellIndexZ},
                                                     3U, 2U, {lowerZ, upperX, upperZ, lowerX});
                }
                if (hasNextZ) {
                    resolveSinglePinchedInteriorFace(state, lowerCoordinates, {cellIndexX, cellIndexY, cellIndexZ + 1U},
                                                     5U, 4U, {cellIndexY >= 1U, upperX, hasNextY, lowerX});
                }
            }
        }
    }
    if (!state.pinchedFaceArcs.empty()) {
        std::sort(state.pinchedFaceArcs.begin(), state.pinchedFaceArcs.end(), comparePinchedFaceArcEntries);
    }
}

} // namespace derivean::engine::dualContouring::detail
