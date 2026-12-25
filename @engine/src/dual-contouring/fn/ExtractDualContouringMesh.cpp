#include "dual-contouring/fn/ExtractDualContouringMesh.hpp"

#include "dual-contouring/fn/ComputeCreasedMeshNormals.hpp"
#include "dual-contouring/fn/InternalCellSurfaceComponents.hpp"
#include "dual-contouring/fn/InternalPinchedFaceResolution.hpp"
#include "dual-contouring/fn/InternalQuadDiagonalSelection.hpp"
#include "dual-contouring/fn/SolveQuadricErrorFunction.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::dualContouring {
namespace {

using detail::invalidDualVertexIndex;
using detail::QuadCellEndpoint;

[[nodiscard]] bool hasValidGridStorage(const HermiteSampledGrid& sampledGrid) noexcept {
    const DualContouringGridSpecification& specification = sampledGrid.specification;
    if (specification.cellCountX == 0U || specification.cellCountY == 0U || specification.cellCountZ == 0U ||
        !(specification.cellSpacingMeters > 0.0) || !std::isfinite(specification.cellSpacingMeters)) {
        return false;
    }
    if (specification.horizontalInteriorCellMargin > 0U) {
        const std::uint64_t doubleMargin =
            static_cast<std::uint64_t>(specification.horizontalInteriorCellMargin) * 2ULL;
        if (doubleMargin >= static_cast<std::uint64_t>(specification.cellCountX) ||
            doubleMargin >= static_cast<std::uint64_t>(specification.cellCountZ)) {
            return false;
        }
    }
    return sampledGrid.cornerSignedDistancesMeters.size() == computeCornerCount(specification) &&
           sampledGrid.edgeCrossingsAlongX.size() == computeEdgeAlongXCount(specification) &&
           sampledGrid.edgeCrossingsAlongY.size() == computeEdgeAlongYCount(specification) &&
           sampledGrid.edgeCrossingsAlongZ.size() == computeEdgeAlongZCount(specification);
}

} // namespace

DualContouringMesh extractDualContouringMesh(const HermiteSampledGrid& sampledGrid) {
    if (!hasValidGridStorage(sampledGrid)) {
        return DualContouringMesh{};
    }

    const DualContouringGridSpecification& specification = sampledGrid.specification;
    std::vector<std::uint32_t> cellToActiveSlot(computeCellCount(specification), invalidDualVertexIndex);
    std::vector<std::array<std::uint32_t, 12>> activeCellEdgeVertices;
    std::vector<glm::dvec3> sharedVertexPositionsMeters;
    std::vector<QuadricErrorFunction> dualVertexQuadrics;
    std::uint32_t clampedCellCount = 0U;

    const glm::dvec3 cellExtentMeters{specification.cellSpacingMeters, specification.cellSpacingMeters,
                                      specification.cellSpacingMeters};

    // Pass 1: decompose each sign-changing cell into manifold surface components and solve one quadric per component.
    for (std::uint32_t cellIndexZ = 0U; cellIndexZ < specification.cellCountZ; ++cellIndexZ) {
        for (std::uint32_t cellIndexY = 0U; cellIndexY < specification.cellCountY; ++cellIndexY) {
            for (std::uint32_t cellIndexX = 0U; cellIndexX < specification.cellCountX; ++cellIndexX) {
                const detail::CellSurfaceDecomposition decomposition =
                    detail::decomposeCellSurfaceComponents(sampledGrid, cellIndexX, cellIndexY, cellIndexZ);
                if (decomposition.componentCount == 0U) {
                    continue;
                }

                const glm::dvec3 cellMinimumMeters =
                    computeCornerPositionMeters(specification, cellIndexX, cellIndexY, cellIndexZ);
                const glm::dvec3 cellMaximumMeters = cellMinimumMeters + cellExtentMeters;
                const glm::dvec3 cellCenterMeters = cellMinimumMeters + 0.5 * cellExtentMeters;

                const auto activeSlot = static_cast<std::uint32_t>(activeCellEdgeVertices.size());
                cellToActiveSlot[computeCellLinearIndex(specification, cellIndexX, cellIndexY, cellIndexZ)] =
                    activeSlot;
                std::array<std::uint32_t, 12> edgeVertices{};
                edgeVertices.fill(invalidDualVertexIndex);

                bool cellClamped = false;
                for (std::uint8_t componentIndex = 0U; componentIndex < decomposition.componentCount;
                     ++componentIndex) {
                    QuadricErrorFunction componentQuadric = initializeQuadricErrorFunction(cellCenterMeters);
                    for (std::uint8_t localEdgeSlot = 0U; localEdgeSlot < 12U; ++localEdgeSlot) {
                        if (decomposition.edgeToComponent[localEdgeSlot] != componentIndex) {
                            continue;
                        }
                        const HermiteEdgeCrossing& crossing = detail::readCellEdgeCrossing(
                            sampledGrid, cellIndexX, cellIndexY, cellIndexZ, localEdgeSlot);
                        if (crossing.valid) {
                            accumulateQuadricPlane(componentQuadric, crossing.positionMeters, crossing.unitNormal);
                        }
                    }

                    const QuadricSolution solution = solveQuadricErrorFunction(
                        componentQuadric, cellMinimumMeters, cellMaximumMeters,
                        specification.relativeSingularValueThreshold, specification.clampVerticesToCells);
                    const auto dualVertexIndex = static_cast<std::uint32_t>(sharedVertexPositionsMeters.size());
                    sharedVertexPositionsMeters.push_back(solution.positionMeters);
                    dualVertexQuadrics.push_back(componentQuadric);
                    cellClamped = cellClamped || solution.clampedToCellBounds;

                    for (std::uint8_t localEdgeSlot = 0U; localEdgeSlot < 12U; ++localEdgeSlot) {
                        if (decomposition.edgeToComponent[localEdgeSlot] == componentIndex) {
                            edgeVertices[localEdgeSlot] = dualVertexIndex;
                        }
                    }
                }

                activeCellEdgeVertices.push_back(edgeVertices);
                if (cellClamped) {
                    ++clampedCellCount;
                }
            }
        }
    }

    // Pass 1.5: split any pinched four-crossing saddle face whose two arcs share one dual vertex pair.
    std::vector<detail::PinchedFaceArcEntry> pinchedFaceArcs;
    detail::PinchedFaceResolutionState resolutionState{
        .sampledGrid = sampledGrid,
        .cellToActiveSlot = cellToActiveSlot,
        .activeCellEdgeVertices = activeCellEdgeVertices,
        .sharedVertexPositionsMeters = sharedVertexPositionsMeters,
        .dualVertexQuadrics = dualVertexQuadrics,
        .pinchedFaceArcs = pinchedFaceArcs,
    };
    detail::resolvePinchedFourCrossingFaces(resolutionState);

    // Pass 2: emit one outward-oriented quad for every interior sign-changing grid edge.
    std::vector<std::uint32_t> sharedTriangleIndices;
    std::uint32_t emittedQuadCount = 0U;

    const auto cornerIsSolid = [&](std::uint32_t cornerIndexX, std::uint32_t cornerIndexY, std::uint32_t cornerIndexZ) {
        return isSignedDistanceSolid(sampledGrid.cornerSignedDistancesMeters[computeCornerLinearIndex(
            specification, cornerIndexX, cornerIndexY, cornerIndexZ)]);
    };

    const std::uint32_t horizontalMargin = specification.horizontalInteriorCellMargin;
    const std::uint32_t edgeStartX = horizontalMargin;
    const std::uint32_t edgeEndX = specification.cellCountX - horizontalMargin;
    const std::uint32_t edgeStartZ = horizontalMargin;
    const std::uint32_t edgeEndZ = specification.cellCountZ - horizontalMargin;

    for (std::uint32_t edgeIndexZ = edgeStartZ; edgeIndexZ < edgeEndZ; ++edgeIndexZ) {
        for (std::uint32_t edgeIndexY = 0U; edgeIndexY < specification.cellCountY; ++edgeIndexY) {
            for (std::uint32_t edgeIndexX = edgeStartX; edgeIndexX < edgeEndX; ++edgeIndexX) {
                const bool lowerSolid = cornerIsSolid(edgeIndexX, edgeIndexY, edgeIndexZ);

                if (edgeIndexY >= 1U && edgeIndexZ >= 1U &&
                    lowerSolid != cornerIsSolid(edgeIndexX + 1U, edgeIndexY, edgeIndexZ)) {
                    detail::emitOrientedDualQuad(
                        {
                            QuadCellEndpoint{
                                computeCellLinearIndex(specification, edgeIndexX, edgeIndexY - 1U, edgeIndexZ - 1U),
                                3U},
                            QuadCellEndpoint{
                                computeCellLinearIndex(specification, edgeIndexX, edgeIndexY, edgeIndexZ - 1U), 2U},
                            QuadCellEndpoint{computeCellLinearIndex(specification, edgeIndexX, edgeIndexY, edgeIndexZ),
                                             0U},
                            QuadCellEndpoint{
                                computeCellLinearIndex(specification, edgeIndexX, edgeIndexY - 1U, edgeIndexZ), 1U},
                        },
                        lowerSolid, cellToActiveSlot, activeCellEdgeVertices, pinchedFaceArcs,
                        sharedVertexPositionsMeters, dualVertexQuadrics, sharedTriangleIndices, emittedQuadCount);
                }

                if (edgeIndexX >= 1U && edgeIndexZ >= 1U &&
                    lowerSolid != cornerIsSolid(edgeIndexX, edgeIndexY + 1U, edgeIndexZ)) {
                    detail::emitOrientedDualQuad(
                        {
                            QuadCellEndpoint{
                                computeCellLinearIndex(specification, edgeIndexX - 1U, edgeIndexY, edgeIndexZ - 1U),
                                7U},
                            QuadCellEndpoint{
                                computeCellLinearIndex(specification, edgeIndexX - 1U, edgeIndexY, edgeIndexZ), 5U},
                            QuadCellEndpoint{computeCellLinearIndex(specification, edgeIndexX, edgeIndexY, edgeIndexZ),
                                             4U},
                            QuadCellEndpoint{
                                computeCellLinearIndex(specification, edgeIndexX, edgeIndexY, edgeIndexZ - 1U), 6U},
                        },
                        lowerSolid, cellToActiveSlot, activeCellEdgeVertices, pinchedFaceArcs,
                        sharedVertexPositionsMeters, dualVertexQuadrics, sharedTriangleIndices, emittedQuadCount);
                }

                if (edgeIndexX >= 1U && edgeIndexY >= 1U &&
                    lowerSolid != cornerIsSolid(edgeIndexX, edgeIndexY, edgeIndexZ + 1U)) {
                    detail::emitOrientedDualQuad(
                        {
                            QuadCellEndpoint{
                                computeCellLinearIndex(specification, edgeIndexX - 1U, edgeIndexY - 1U, edgeIndexZ),
                                11U},
                            QuadCellEndpoint{
                                computeCellLinearIndex(specification, edgeIndexX, edgeIndexY - 1U, edgeIndexZ), 10U},
                            QuadCellEndpoint{computeCellLinearIndex(specification, edgeIndexX, edgeIndexY, edgeIndexZ),
                                             8U},
                            QuadCellEndpoint{
                                computeCellLinearIndex(specification, edgeIndexX - 1U, edgeIndexY, edgeIndexZ), 9U},
                        },
                        lowerSolid, cellToActiveSlot, activeCellEdgeVertices, pinchedFaceArcs,
                        sharedVertexPositionsMeters, dualVertexQuadrics, sharedTriangleIndices, emittedQuadCount);
                }
            }
        }
    }

    // Pass 3: split sharp dihedral creases and compute area-weighted vertex normals and texture coordinates.
    DualContouringMesh mesh = computeCreasedMeshNormals(sharedVertexPositionsMeters, sharedTriangleIndices,
                                                        specification.creaseSplitAngleDegrees);
    mesh.emittedQuadCount = emittedQuadCount;
    mesh.clampedCellCount = clampedCellCount;
    return mesh;
}

} // namespace derivean::engine::dualContouring
