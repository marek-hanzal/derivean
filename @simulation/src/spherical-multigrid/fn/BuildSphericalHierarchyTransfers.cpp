#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "spherical-multigrid/fn/SphericalHierarchyBuilderInternal.hpp"

#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {
namespace {

[[nodiscard]] core::Vector3Double parallelTransportVector(const core::Vector3Double& tangentVector,
                                                          const core::Vector3Double& sourceNormalUnit,
                                                          const core::Vector3Double& targetNormalUnit) noexcept {
    // Rodrigues minimal geodesic rotation mapping sourceNormalUnit onto targetNormalUnit (exact orthogonal transport).
    const double cosineAngle = std::clamp(core::computeDotProduct(sourceNormalUnit, targetNormalUnit), -1.0, 1.0);
    const double onePlusCosine = 1.0 + cosineAngle;
    if (onePlusCosine <= 1.0e-12) {
        return core::scaleVector(tangentVector, -1.0);
    }
    const core::Vector3Double normalSum = core::addVectors(sourceNormalUnit, targetNormalUnit);
    const double projection = core::computeDotProduct(tangentVector, targetNormalUnit);
    return core::subtractVectors(tangentVector, core::scaleVector(normalSum, projection / onePlusCosine));
}

} // namespace

std::array<double, 4> computeParallelTransportRotation2x2(const core::Vector3Double& sourceNormalUnit,
                                                          const core::Vector3Double& sourceEastUnit,
                                                          const core::Vector3Double& sourceNorthUnit,
                                                          const core::Vector3Double& targetNormalUnit,
                                                          const core::Vector3Double& targetEastUnit,
                                                          const core::Vector3Double& targetNorthUnit) noexcept {
    const core::Vector3Double transportedEast =
        parallelTransportVector(sourceEastUnit, sourceNormalUnit, targetNormalUnit);
    const core::Vector3Double transportedNorth =
        parallelTransportVector(sourceNorthUnit, sourceNormalUnit, targetNormalUnit);
    const double entry00 = core::computeDotProduct(targetEastUnit, transportedEast);
    const double entry01 = core::computeDotProduct(targetEastUnit, transportedNorth);
    const double entry10 = core::computeDotProduct(targetNorthUnit, transportedEast);
    const double entry11 = core::computeDotProduct(targetNorthUnit, transportedNorth);
    // Exact polar orthonormalization to remove floating-point drift at machine epsilon.
    const double cosineAverage = 0.5 * (entry00 + entry11);
    const double sineAverage = 0.5 * (entry10 - entry01);
    const double norm = std::hypot(cosineAverage, sineAverage);
    if (!(norm > 0.0)) {
        return {1.0, 0.0, 0.0, 1.0};
    }
    const double cosine = cosineAverage / norm;
    const double sine = sineAverage / norm;
    return {cosine, -sine, sine, cosine};
}

namespace detail {

SphericalHierarchyTransfer buildSphericalHierarchyLevelTransfer(
    const world::voronoiSphere::VoronoiSphereGrid& coarseGrid,
    const world::voronoiSphere::VoronoiSphereGrid& fineGrid) {
    SphericalHierarchyTransfer transfer{};
    transfer.coarseCellCount = coarseGrid.totalCellCount;
    transfer.fineCellCount = fineGrid.totalCellCount;
    transfer.parentCoarseCellByFineCell.resize(fineGrid.totalCellCount, 0U);
    transfer.barycentricCoarseCells.resize(fineGrid.totalCellCount);
    transfer.barycentricWeights.resize(fineGrid.totalCellCount);
    transfer.coarseToFineTangentRotations.resize(fineGrid.totalCellCount);
    transfer.coarseToFineTangentRotationsFloat.resize(fineGrid.totalCellCount);

    std::vector<std::uint32_t> childCounts(coarseGrid.totalCellCount, 0U);
    std::uint32_t hintTriangle = 0U;
    for (std::uint32_t fineCell = 0U; fineCell < fineGrid.totalCellCount; ++fineCell) {
        const auto& fineDirection = fineGrid.cellDirections[fineCell];
        const auto location =
            world::voronoiSphere::locateDelaunayBarycentricWithHint(coarseGrid, fineDirection, hintTriangle);
        const std::uint32_t coarseCell = location.nearestCellIndex;
        transfer.parentCoarseCellByFineCell[fineCell] = coarseCell;
        ++childCounts[coarseCell];
        transfer.barycentricCoarseCells[fineCell] = location.vertexCellIndices;
        transfer.barycentricWeights[fineCell] = location.barycentricWeights;
        const auto rotation = computeParallelTransportRotation2x2(
            coarseGrid.cellDirections[coarseCell], coarseGrid.cellEastTangents[coarseCell],
            coarseGrid.cellNorthTangents[coarseCell], fineDirection, fineGrid.cellEastTangents[fineCell],
            fineGrid.cellNorthTangents[fineCell]);
        transfer.coarseToFineTangentRotations[fineCell] = rotation;
        transfer.coarseToFineTangentRotationsFloat[fineCell] = {
            static_cast<float>(rotation[0]),
            static_cast<float>(rotation[1]),
            static_cast<float>(rotation[2]),
            static_cast<float>(rotation[3]),
        };
    }

    transfer.fineChildrenOffsetsByCoarseCell.assign(static_cast<std::size_t>(coarseGrid.totalCellCount) + 1U, 0U);
    for (std::uint32_t coarseCell = 0U; coarseCell < coarseGrid.totalCellCount; ++coarseCell) {
        transfer.fineChildrenOffsetsByCoarseCell[static_cast<std::size_t>(coarseCell) + 1U] =
            transfer.fineChildrenOffsetsByCoarseCell[coarseCell] + childCounts[coarseCell];
    }
    transfer.fineChildrenByCoarseCell.resize(fineGrid.totalCellCount, 0U);
    std::vector<std::uint32_t> writeCursors = transfer.fineChildrenOffsetsByCoarseCell;
    for (std::uint32_t fineCell = 0U; fineCell < fineGrid.totalCellCount; ++fineCell) {
        const std::uint32_t parentCell = transfer.parentCoarseCellByFineCell[fineCell];
        transfer.fineChildrenByCoarseCell[writeCursors[parentCell]++] = fineCell;
    }

    // Build transposed barycentric P1^T CSR in exact ascending fine-cell order for deterministic parallel gather.
    std::vector<std::uint32_t> supportCounts(coarseGrid.totalCellCount, 0U);
    for (std::uint32_t fineCell = 0U; fineCell < fineGrid.totalCellCount; ++fineCell) {
        const auto& vertices = transfer.barycentricCoarseCells[fineCell];
        const auto& weights = transfer.barycentricWeights[fineCell];
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            if (weights[corner] != 0.0) {
                ++supportCounts[vertices[corner]];
            }
        }
    }
    transfer.barycentricSupportOffsetsByCoarseCell.assign(static_cast<std::size_t>(coarseGrid.totalCellCount) + 1U, 0U);
    for (std::uint32_t coarseCell = 0U; coarseCell < coarseGrid.totalCellCount; ++coarseCell) {
        transfer.barycentricSupportOffsetsByCoarseCell[static_cast<std::size_t>(coarseCell) + 1U] =
            transfer.barycentricSupportOffsetsByCoarseCell[coarseCell] + supportCounts[coarseCell];
    }
    const std::uint32_t totalSupportEntries = transfer.barycentricSupportOffsetsByCoarseCell.back();
    transfer.barycentricFineCellsByCoarseCell.resize(totalSupportEntries, 0U);
    transfer.barycentricFineWeightsByCoarseCell.resize(totalSupportEntries, 0.0);
    std::vector<std::uint32_t> supportWriteCursors = transfer.barycentricSupportOffsetsByCoarseCell;
    for (std::uint32_t fineCell = 0U; fineCell < fineGrid.totalCellCount; ++fineCell) {
        const auto& vertices = transfer.barycentricCoarseCells[fineCell];
        const auto& weights = transfer.barycentricWeights[fineCell];
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            if (weights[corner] != 0.0) {
                const std::uint32_t slot = supportWriteCursors[vertices[corner]]++;
                transfer.barycentricFineCellsByCoarseCell[slot] = fineCell;
                transfer.barycentricFineWeightsByCoarseCell[slot] = weights[corner];
            }
        }
    }
    return transfer;
}

} // namespace detail
} // namespace derivean::simulation::sphericalMultigrid
