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
    if (specification.verticalInteriorCellMargin > 0U) {
        const std::uint64_t doubleVerticalMargin =
            static_cast<std::uint64_t>(specification.verticalInteriorCellMargin) * 2ULL;
        if (doubleVerticalMargin >= static_cast<std::uint64_t>(specification.cellCountY)) {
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
    const std::size_t cornerStrideY = static_cast<std::size_t>(specification.cellCountX) + 1U;
    const std::size_t cornerStrideZ = cornerStrideY * (static_cast<std::size_t>(specification.cellCountY) + 1U);
    const std::size_t cornerTotal = sampledGrid.cornerSignedDistancesMeters.size();

    thread_local std::vector<std::uint8_t> cornerSolidFlags;
    thread_local std::vector<std::uint32_t> cellToActiveSlot;
    thread_local std::vector<std::size_t> activeCellLinearIndices;
    thread_local std::vector<std::array<std::uint32_t, 3>> activeCellCoordinates;
    thread_local std::vector<std::array<std::uint32_t, 12>> activeCellEdgeVertices;
    thread_local std::vector<glm::dvec3> sharedVertexPositionsMeters;
    thread_local std::vector<QuadricErrorFunction> dualVertexQuadrics;
    thread_local std::vector<detail::PinchedFaceArcEntry> pinchedFaceArcs;
    thread_local std::vector<std::uint32_t> sharedTriangleIndices;

    cornerSolidFlags.resize(cornerTotal);
    for (std::size_t cornerIndex = 0U; cornerIndex < cornerTotal; ++cornerIndex) {
        cornerSolidFlags[cornerIndex] =
            isSignedDistanceSolid(sampledGrid.cornerSignedDistancesMeters[cornerIndex]) ? 1U : 0U;
    }

    const std::size_t totalCellCount = computeCellCount(specification);
    if (cellToActiveSlot.size() < totalCellCount) {
        cellToActiveSlot.assign(totalCellCount, invalidDualVertexIndex);
    } else {
        for (const std::size_t linearIndex : activeCellLinearIndices) {
            cellToActiveSlot[linearIndex] = invalidDualVertexIndex;
        }
    }
    activeCellLinearIndices.clear();
    activeCellCoordinates.clear();
    activeCellEdgeVertices.clear();
    sharedVertexPositionsMeters.clear();
    dualVertexQuadrics.clear();
    pinchedFaceArcs.clear();
    sharedTriangleIndices.clear();
    std::uint32_t clampedCellCount = 0U;

    const glm::dvec3 cellExtentMeters{specification.cellSpacingMeters, specification.cellSpacingMeters,
                                      specification.cellSpacingMeters};

    const std::uint32_t horizontalMargin = specification.horizontalInteriorCellMargin;
    const std::uint32_t verticalMargin = specification.verticalInteriorCellMargin;
    const std::uint32_t cellStartX = horizontalMargin > 0U ? (horizontalMargin - 1U) : 0U;
    const std::uint32_t cellEndX =
        horizontalMargin > 0U ? (specification.cellCountX - horizontalMargin) : specification.cellCountX;
    const std::uint32_t cellStartY = verticalMargin > 0U ? (verticalMargin - 1U) : 0U;
    const std::uint32_t cellEndY =
        verticalMargin > 0U ? (specification.cellCountY - verticalMargin) : specification.cellCountY;
    const std::uint32_t cellStartZ = horizontalMargin > 0U ? (horizontalMargin - 1U) : 0U;
    const std::uint32_t cellEndZ =
        horizontalMargin > 0U ? (specification.cellCountZ - horizontalMargin) : specification.cellCountZ;

    // Pass 1: decompose each sign-changing cell into manifold surface components and solve one quadric per component.
    for (std::uint32_t cellIndexZ = cellStartZ; cellIndexZ < cellEndZ; ++cellIndexZ) {
        const std::size_t sliceOffset = static_cast<std::size_t>(cellIndexZ) * cornerStrideZ;
        for (std::uint32_t cellIndexY = cellStartY; cellIndexY < cellEndY; ++cellIndexY) {
            const std::size_t rowOffset = sliceOffset + static_cast<std::size_t>(cellIndexY) * cornerStrideY;
            for (std::uint32_t cellIndexX = cellStartX; cellIndexX < cellEndX; ++cellIndexX) {
                const std::size_t baseCorner = rowOffset + cellIndexX;
                const std::uint8_t solidSum = static_cast<std::uint8_t>(
                    cornerSolidFlags[baseCorner] + cornerSolidFlags[baseCorner + 1U] +
                    cornerSolidFlags[baseCorner + cornerStrideY] + cornerSolidFlags[baseCorner + cornerStrideY + 1U] +
                    cornerSolidFlags[baseCorner + cornerStrideZ] + cornerSolidFlags[baseCorner + cornerStrideZ + 1U] +
                    cornerSolidFlags[baseCorner + cornerStrideZ + cornerStrideY] +
                    cornerSolidFlags[baseCorner + cornerStrideZ + cornerStrideY + 1U]);
                if (solidSum == 0U || solidSum == 8U) {
                    continue;
                }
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
                const std::size_t cellLinearIndex =
                    computeCellLinearIndex(specification, cellIndexX, cellIndexY, cellIndexZ);
                cellToActiveSlot[cellLinearIndex] = activeSlot;
                activeCellLinearIndices.push_back(cellLinearIndex);
                activeCellCoordinates.push_back({cellIndexX, cellIndexY, cellIndexZ});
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
    detail::PinchedFaceResolutionState resolutionState{sampledGrid,
                                                       cellToActiveSlot,
                                                       activeCellCoordinates,
                                                       activeCellEdgeVertices,
                                                       sharedVertexPositionsMeters,
                                                       dualVertexQuadrics,
                                                       pinchedFaceArcs};
    detail::resolvePinchedFourCrossingFaces(resolutionState);

    // Pass 2: emit one outward-oriented quad for every interior sign-changing grid edge.
    std::uint32_t emittedQuadCount = 0U;
    const std::size_t cellStrideY = static_cast<std::size_t>(specification.cellCountX);
    const std::size_t cellStrideZ = cellStrideY * static_cast<std::size_t>(specification.cellCountY);
    const std::uint32_t edgeEndX = specification.cellCountX - horizontalMargin;
    const std::uint32_t edgeEndY = specification.cellCountY - verticalMargin;
    const std::uint32_t edgeEndZ = specification.cellCountZ - horizontalMargin;

    for (std::uint32_t edgeIndexZ = horizontalMargin; edgeIndexZ < edgeEndZ; ++edgeIndexZ) {
        const std::size_t cornerSliceOffset = static_cast<std::size_t>(edgeIndexZ) * cornerStrideZ;
        const std::size_t cellSliceOffset = static_cast<std::size_t>(edgeIndexZ) * cellStrideZ;
        for (std::uint32_t edgeIndexY = verticalMargin; edgeIndexY < edgeEndY; ++edgeIndexY) {
            const std::size_t cornerRowOffset =
                cornerSliceOffset + static_cast<std::size_t>(edgeIndexY) * cornerStrideY;
            const std::size_t cellRowOffset = cellSliceOffset + static_cast<std::size_t>(edgeIndexY) * cellStrideY;
            for (std::uint32_t edgeIndexX = horizontalMargin; edgeIndexX < edgeEndX; ++edgeIndexX) {
                const std::size_t baseCorner = cornerRowOffset + edgeIndexX;
                const std::size_t baseCell = cellRowOffset + edgeIndexX;
                const bool lowerSolid = cornerSolidFlags[baseCorner] != 0U;

                if (edgeIndexY >= 1U && edgeIndexZ >= 1U && lowerSolid != (cornerSolidFlags[baseCorner + 1U] != 0U)) {
                    detail::emitOrientedDualQuad(
                        {QuadCellEndpoint{baseCell - cellStrideY - cellStrideZ, 3U},
                         QuadCellEndpoint{baseCell - cellStrideZ, 2U}, QuadCellEndpoint{baseCell, 0U},
                         QuadCellEndpoint{baseCell - cellStrideY, 1U}},
                        lowerSolid, cellToActiveSlot, activeCellEdgeVertices, pinchedFaceArcs,
                        sharedVertexPositionsMeters, dualVertexQuadrics, sharedTriangleIndices, emittedQuadCount);
                }
                if (edgeIndexX >= 1U && edgeIndexZ >= 1U &&
                    lowerSolid != (cornerSolidFlags[baseCorner + cornerStrideY] != 0U)) {
                    detail::emitOrientedDualQuad(
                        {QuadCellEndpoint{baseCell - 1U - cellStrideZ, 7U}, QuadCellEndpoint{baseCell - 1U, 5U},
                         QuadCellEndpoint{baseCell, 4U}, QuadCellEndpoint{baseCell - cellStrideZ, 6U}},
                        lowerSolid, cellToActiveSlot, activeCellEdgeVertices, pinchedFaceArcs,
                        sharedVertexPositionsMeters, dualVertexQuadrics, sharedTriangleIndices, emittedQuadCount);
                }
                if (edgeIndexX >= 1U && edgeIndexY >= 1U &&
                    lowerSolid != (cornerSolidFlags[baseCorner + cornerStrideZ] != 0U)) {
                    detail::emitOrientedDualQuad({QuadCellEndpoint{baseCell - 1U - cellStrideY, 11U},
                                                  QuadCellEndpoint{baseCell - cellStrideY, 10U},
                                                  QuadCellEndpoint{baseCell, 8U}, QuadCellEndpoint{baseCell - 1U, 9U}},
                                                 lowerSolid, cellToActiveSlot, activeCellEdgeVertices, pinchedFaceArcs,
                                                 sharedVertexPositionsMeters, dualVertexQuadrics, sharedTriangleIndices,
                                                 emittedQuadCount);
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
