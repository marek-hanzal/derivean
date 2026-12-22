#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "spherical-multigrid/fn/SphericalHierarchyBuilderInternal.hpp"

#include "matter/fn/MaterialTotals.hpp"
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
    return transfer;
}

void populateMantleToSurfaceBarycentricSupport(const world::voronoiSphere::VoronoiSphereGrid& mantleGrid,
                                               const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                               MantleToSurfaceGridMapping& mapping) {
    mapping.mantleColumnCount = mantleGrid.totalCellCount;
    mapping.surfaceCellCount = surfaceGrid.totalCellCount;
    mapping.parentMantleColumnBySurfaceCell.resize(surfaceGrid.totalCellCount, 0U);
    mapping.barycentricMantleColumns.resize(surfaceGrid.totalCellCount);
    mapping.barycentricMantleWeights.resize(surfaceGrid.totalCellCount);

    std::vector<std::uint32_t> childCounts(mantleGrid.totalCellCount, 0U);
    std::uint32_t hintTriangle = 0U;
    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceGrid.totalCellCount; ++surfaceCell) {
        const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
            mantleGrid, surfaceGrid.cellDirections[surfaceCell], hintTriangle);
        mapping.parentMantleColumnBySurfaceCell[surfaceCell] = location.nearestCellIndex;
        mapping.barycentricMantleColumns[surfaceCell] = location.vertexCellIndices;
        std::array<double, 3> cleanedWeights = location.barycentricWeights;
        double cleanedWeightSum = 0.0;
        for (double& cornerWeight : cleanedWeights) {
            if (!(cornerWeight > 1.0e-14)) {
                cornerWeight = 0.0;
            } else {
                cleanedWeightSum += cornerWeight;
            }
        }
        if (cleanedWeightSum > 0.0) {
            const double inverseCleanedWeightSum = 1.0 / cleanedWeightSum;
            for (double& cornerWeight : cleanedWeights) {
                cornerWeight *= inverseCleanedWeightSum;
            }
        }
        mapping.barycentricMantleWeights[surfaceCell] = cleanedWeights;
        ++childCounts[location.nearestCellIndex];
    }

    mapping.surfaceChildrenOffsetsByMantleColumn.assign(static_cast<std::size_t>(mantleGrid.totalCellCount) + 1U, 0U);
    for (std::uint32_t column = 0U; column < mantleGrid.totalCellCount; ++column) {
        mapping.surfaceChildrenOffsetsByMantleColumn[static_cast<std::size_t>(column) + 1U] =
            mapping.surfaceChildrenOffsetsByMantleColumn[column] + childCounts[column];
    }
    mapping.surfaceChildrenByMantleColumn.resize(surfaceGrid.totalCellCount, 0U);
    std::vector<std::uint32_t> writeCursors = mapping.surfaceChildrenOffsetsByMantleColumn;
    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceGrid.totalCellCount; ++surfaceCell) {
        const std::uint32_t parentColumn = mapping.parentMantleColumnBySurfaceCell[surfaceCell];
        mapping.surfaceChildrenByMantleColumn[writeCursors[parentColumn]++] = surfaceCell;
    }

    // Build canonical transposed barycentric hat CSR (ascending surfaceCell per mantle column) and exact compensated
    // solid-angle normalization weights for C0-smooth conservative mantle -> surface volume deposition.
    std::vector<std::uint32_t> supportCounts(mantleGrid.totalCellCount, 0U);
    std::vector<world::CompensatedSum> hatSolidAngleSums(mantleGrid.totalCellCount);
    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceGrid.totalCellCount; ++surfaceCell) {
        const auto& stencilColumns = mapping.barycentricMantleColumns[surfaceCell];
        const auto& stencilWeights = mapping.barycentricMantleWeights[surfaceCell];
        const double cellSolidAngle = surfaceGrid.cellSolidAnglesSteradians[surfaceCell];
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const double weight = stencilWeights[corner];
            if (!(weight > 0.0)) {
                continue;
            }
            const std::uint32_t column = stencilColumns[corner];
            bool duplicateCorner = false;
            for (std::size_t previous = 0U; previous < corner; ++previous) {
                if (stencilWeights[previous] > 0.0 && stencilColumns[previous] == column) {
                    duplicateCorner = true;
                    break;
                }
            }
            if (!duplicateCorner) {
                ++supportCounts[column];
            }
            world::accumulate(hatSolidAngleSums[column], weight * cellSolidAngle);
        }
    }
    mapping.barycentricHatSolidAnglesByMantleColumn.resize(mantleGrid.totalCellCount, 0.0);
    for (std::uint32_t column = 0U; column < mantleGrid.totalCellCount; ++column) {
        mapping.barycentricHatSolidAnglesByMantleColumn[column] = world::combined(hatSolidAngleSums[column]);
    }
    mapping.barycentricSupportOffsetsByMantleColumn.assign(static_cast<std::size_t>(mantleGrid.totalCellCount) + 1U,
                                                           0U);
    for (std::uint32_t column = 0U; column < mantleGrid.totalCellCount; ++column) {
        mapping.barycentricSupportOffsetsByMantleColumn[static_cast<std::size_t>(column) + 1U] =
            mapping.barycentricSupportOffsetsByMantleColumn[column] + supportCounts[column];
    }
    const std::uint32_t totalSupportEntries = mapping.barycentricSupportOffsetsByMantleColumn.back();
    mapping.barycentricSupportCellsByMantleColumn.resize(totalSupportEntries, 0U);
    mapping.barycentricSupportWeightsByMantleColumn.resize(totalSupportEntries, 0.0);
    std::vector<std::uint32_t> supportWriteCursors = mapping.barycentricSupportOffsetsByMantleColumn;
    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceGrid.totalCellCount; ++surfaceCell) {
        const auto& stencilColumns = mapping.barycentricMantleColumns[surfaceCell];
        const auto& stencilWeights = mapping.barycentricMantleWeights[surfaceCell];
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const double weight = stencilWeights[corner];
            if (!(weight > 0.0)) {
                continue;
            }
            const std::uint32_t column = stencilColumns[corner];
            double combinedWeight = weight;
            bool duplicateCorner = false;
            for (std::size_t previous = 0U; previous < corner; ++previous) {
                if (stencilWeights[previous] > 0.0 && stencilColumns[previous] == column) {
                    duplicateCorner = true;
                    break;
                }
            }
            if (duplicateCorner) {
                continue;
            }
            for (std::size_t later = corner + 1U; later < 3U; ++later) {
                if (stencilWeights[later] > 0.0 && stencilColumns[later] == column) {
                    combinedWeight += stencilWeights[later];
                }
            }
            const std::uint32_t slot = supportWriteCursors[column]++;
            mapping.barycentricSupportCellsByMantleColumn[slot] = surfaceCell;
            mapping.barycentricSupportWeightsByMantleColumn[slot] = combinedWeight;
        }
    }
}

} // namespace detail
} // namespace derivean::simulation::sphericalMultigrid
