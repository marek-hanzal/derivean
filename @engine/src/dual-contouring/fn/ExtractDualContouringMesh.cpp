#include "dual-contouring/fn/ExtractDualContouringMesh.hpp"

#include "dual-contouring/fn/ComputeCreasedMeshNormals.hpp"
#include "dual-contouring/fn/InternalCellSurfaceComponents.hpp"
#include "dual-contouring/fn/InternalQuadDiagonalSelection.hpp"
#include "dual-contouring/fn/SolveQuadricErrorFunction.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::dualContouring {
namespace {

inline constexpr std::uint32_t invalidDualIndex = std::numeric_limits<std::uint32_t>::max();

struct QuadCellEndpoint {
    std::size_t cellLinearIndex = 0U;
    std::uint8_t localEdgeSlot = 0U;
};

[[nodiscard]] bool hasValidGridStorage(const HermiteSampledGrid& sampledGrid) noexcept {
    const DualContouringGridSpecification& specification = sampledGrid.specification;
    if (specification.cellCountX == 0U || specification.cellCountY == 0U || specification.cellCountZ == 0U ||
        !(specification.cellSpacingMeters > 0.0) || !std::isfinite(specification.cellSpacingMeters)) {
        return false;
    }
    return sampledGrid.cornerSignedDistancesMeters.size() == computeCornerCount(specification) &&
           sampledGrid.edgeCrossingsAlongX.size() == computeEdgeAlongXCount(specification) &&
           sampledGrid.edgeCrossingsAlongY.size() == computeEdgeAlongYCount(specification) &&
           sampledGrid.edgeCrossingsAlongZ.size() == computeEdgeAlongZCount(specification);
}

void emitOrientedQuad(const std::array<QuadCellEndpoint, 4>& rawEndpoints, bool solidAtLowerEndpoint,
                      const std::vector<std::uint32_t>& cellToActiveSlot,
                      const std::vector<std::array<std::uint32_t, 12>>& activeCellEdgeVertices,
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
        if (activeSlot == invalidDualIndex) {
            return;
        }
        const std::uint32_t dualVertexIndex =
            activeCellEdgeVertices[activeSlot][orderedEndpoints[cornerSlot].localEdgeSlot];
        if (dualVertexIndex == invalidDualIndex) {
            return;
        }
        vertexIndices[cornerSlot] = dualVertexIndex;
        positionsMeters[cornerSlot] = sharedVertexPositionsMeters[dualVertexIndex];
        cellQuadrics[cornerSlot] = &dualVertexQuadrics[dualVertexIndex];
    }

    if (detail::chooseFirstQuadDiagonal(positionsMeters, cellQuadrics)) {
        sharedTriangleIndices.insert(sharedTriangleIndices.end(),
                                     {vertexIndices[0], vertexIndices[1], vertexIndices[2], vertexIndices[0],
                                      vertexIndices[2], vertexIndices[3]});
    } else {
        sharedTriangleIndices.insert(sharedTriangleIndices.end(),
                                     {vertexIndices[0], vertexIndices[1], vertexIndices[3], vertexIndices[1],
                                      vertexIndices[2], vertexIndices[3]});
    }
    ++emittedQuadCount;
}

} // namespace

DualContouringMesh extractDualContouringMesh(const HermiteSampledGrid& sampledGrid) {
    if (!hasValidGridStorage(sampledGrid)) {
        return DualContouringMesh{};
    }

    const DualContouringGridSpecification& specification = sampledGrid.specification;
    std::vector<std::uint32_t> cellToActiveSlot(computeCellCount(specification), invalidDualIndex);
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
                edgeVertices.fill(invalidDualIndex);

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

    // Pass 2: emit one outward-oriented quad for every interior sign-changing grid edge.
    std::vector<std::uint32_t> sharedTriangleIndices;
    std::uint32_t emittedQuadCount = 0U;

    const auto cornerIsSolid = [&](std::uint32_t cornerIndexX, std::uint32_t cornerIndexY, std::uint32_t cornerIndexZ) {
        return isSignedDistanceSolid(sampledGrid.cornerSignedDistancesMeters[computeCornerLinearIndex(
            specification, cornerIndexX, cornerIndexY, cornerIndexZ)]);
    };

    for (std::uint32_t edgeIndexZ = 0U; edgeIndexZ < specification.cellCountZ; ++edgeIndexZ) {
        for (std::uint32_t edgeIndexY = 0U; edgeIndexY < specification.cellCountY; ++edgeIndexY) {
            for (std::uint32_t edgeIndexX = 0U; edgeIndexX < specification.cellCountX; ++edgeIndexX) {
                const bool lowerSolid = cornerIsSolid(edgeIndexX, edgeIndexY, edgeIndexZ);

                if (edgeIndexY >= 1U && edgeIndexZ >= 1U &&
                    lowerSolid != cornerIsSolid(edgeIndexX + 1U, edgeIndexY, edgeIndexZ)) {
                    emitOrientedQuad(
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
                        lowerSolid, cellToActiveSlot, activeCellEdgeVertices, sharedVertexPositionsMeters,
                        dualVertexQuadrics, sharedTriangleIndices, emittedQuadCount);
                }

                if (edgeIndexX >= 1U && edgeIndexZ >= 1U &&
                    lowerSolid != cornerIsSolid(edgeIndexX, edgeIndexY + 1U, edgeIndexZ)) {
                    emitOrientedQuad(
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
                        lowerSolid, cellToActiveSlot, activeCellEdgeVertices, sharedVertexPositionsMeters,
                        dualVertexQuadrics, sharedTriangleIndices, emittedQuadCount);
                }

                if (edgeIndexX >= 1U && edgeIndexY >= 1U &&
                    lowerSolid != cornerIsSolid(edgeIndexX, edgeIndexY, edgeIndexZ + 1U)) {
                    emitOrientedQuad(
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
                        lowerSolid, cellToActiveSlot, activeCellEdgeVertices, sharedVertexPositionsMeters,
                        dualVertexQuadrics, sharedTriangleIndices, emittedQuadCount);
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
