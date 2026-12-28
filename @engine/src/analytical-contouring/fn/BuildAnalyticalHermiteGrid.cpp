#include "analytical-contouring/fn/BuildAnalyticalHermiteGrid.hpp"

#include "analytical-contouring/fn/EvaluateAnalyticalStratifiedField.hpp"
#include "dual-contouring/fn/ExtractDualContouringMesh.hpp"
#include "dual-contouring/fn/SolveQuadricErrorFunction.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::analyticalContouring {
namespace {

void populateCornerSlice(const dualContouring::DualContouringGridSpecification& gridSpecification,
                         const AnalyticalStratifiedField& stratifiedField, std::uint32_t cornerIndexZ,
                         dualContouring::HermiteSampledGrid& sampledGrid) noexcept {
    const std::uint32_t cornerCountX = gridSpecification.cellCountX + 1U;
    const std::uint32_t cornerCountY = gridSpecification.cellCountY + 1U;
    for (std::uint32_t cornerIndexY = 0U; cornerIndexY < cornerCountY; ++cornerIndexY) {
        for (std::uint32_t cornerIndexX = 0U; cornerIndexX < cornerCountX; ++cornerIndexX) {
            const glm::dvec3 cornerPositionMeters = dualContouring::computeCornerPositionMeters(
                gridSpecification, cornerIndexX, cornerIndexY, cornerIndexZ);
            const std::size_t cornerLinearIndex =
                dualContouring::computeCornerLinearIndex(gridSpecification, cornerIndexX, cornerIndexY, cornerIndexZ);
            sampledGrid.cornerSignedDistancesMeters[cornerLinearIndex] =
                evaluateAnalyticalStratifiedSignedDistanceMeters(stratifiedField, cornerPositionMeters);
        }
    }
}

void populateEdgeSlice(const dualContouring::DualContouringGridSpecification& gridSpecification,
                       const AnalyticalStratifiedField& stratifiedField, std::uint32_t cornerIndexZ,
                       dualContouring::HermiteSampledGrid& sampledGrid) {
    const std::uint32_t cornerCountX = gridSpecification.cellCountX + 1U;
    const std::uint32_t cornerCountY = gridSpecification.cellCountY + 1U;

    const auto sampleAnalyticalEdge = [&](std::uint32_t startCornerX, std::uint32_t startCornerY,
                                          std::uint32_t startCornerZ, std::uint32_t endCornerX,
                                          std::uint32_t endCornerY, std::uint32_t endCornerZ) {
        const double startDistance = sampledGrid.cornerSignedDistancesMeters[dualContouring::computeCornerLinearIndex(
            gridSpecification, startCornerX, startCornerY, startCornerZ)];
        const double endDistance = sampledGrid.cornerSignedDistancesMeters[dualContouring::computeCornerLinearIndex(
            gridSpecification, endCornerX, endCornerY, endCornerZ)];
        if (dualContouring::isSignedDistanceSolid(startDistance) ==
            dualContouring::isSignedDistanceSolid(endDistance)) {
            return dualContouring::HermiteEdgeCrossing{};
        }
        return intersectSegmentWithAnalyticalStratifiedField(
            stratifiedField,
            dualContouring::computeCornerPositionMeters(gridSpecification, startCornerX, startCornerY, startCornerZ),
            dualContouring::computeCornerPositionMeters(gridSpecification, endCornerX, endCornerY, endCornerZ));
    };

    for (std::uint32_t cornerIndexY = 0U; cornerIndexY < cornerCountY; ++cornerIndexY) {
        for (std::uint32_t cornerIndexX = 0U; cornerIndexX < cornerCountX; ++cornerIndexX) {
            if (cornerIndexX < gridSpecification.cellCountX) {
                const std::size_t edgeLinearIndex = dualContouring::computeEdgeAlongXLinearIndex(
                    gridSpecification, cornerIndexX, cornerIndexY, cornerIndexZ);
                sampledGrid.edgeCrossingsAlongX[edgeLinearIndex] = sampleAnalyticalEdge(
                    cornerIndexX, cornerIndexY, cornerIndexZ, cornerIndexX + 1U, cornerIndexY, cornerIndexZ);
            }
            if (cornerIndexY < gridSpecification.cellCountY) {
                const std::size_t edgeLinearIndex = dualContouring::computeEdgeAlongYLinearIndex(
                    gridSpecification, cornerIndexX, cornerIndexY, cornerIndexZ);
                sampledGrid.edgeCrossingsAlongY[edgeLinearIndex] = sampleAnalyticalEdge(
                    cornerIndexX, cornerIndexY, cornerIndexZ, cornerIndexX, cornerIndexY + 1U, cornerIndexZ);
            }
            if (cornerIndexZ < gridSpecification.cellCountZ) {
                const std::size_t edgeLinearIndex = dualContouring::computeEdgeAlongZLinearIndex(
                    gridSpecification, cornerIndexX, cornerIndexY, cornerIndexZ);
                sampledGrid.edgeCrossingsAlongZ[edgeLinearIndex] = sampleAnalyticalEdge(
                    cornerIndexX, cornerIndexY, cornerIndexZ, cornerIndexX, cornerIndexY, cornerIndexZ + 1U);
            }
        }
    }
}

} // namespace

dualContouring::HermiteSampledGrid buildAnalyticalHermiteGrid(
    const dualContouring::DualContouringGridSpecification& gridSpecification,
    const AnalyticalStratifiedField& stratifiedField, core::WorkQueue* workQueue) {
    dualContouring::HermiteSampledGrid sampledGrid{.specification = gridSpecification};
    if (gridSpecification.cellCountX == 0U || gridSpecification.cellCountY == 0U ||
        gridSpecification.cellCountZ == 0U || !(gridSpecification.cellSpacingMeters > 0.0) ||
        !std::isfinite(gridSpecification.cellSpacingMeters)) {
        return sampledGrid;
    }

    sampledGrid.cornerSignedDistancesMeters.resize(dualContouring::computeCornerCount(gridSpecification));
    sampledGrid.edgeCrossingsAlongX.resize(dualContouring::computeEdgeAlongXCount(gridSpecification));
    sampledGrid.edgeCrossingsAlongY.resize(dualContouring::computeEdgeAlongYCount(gridSpecification));
    sampledGrid.edgeCrossingsAlongZ.resize(dualContouring::computeEdgeAlongZCount(gridSpecification));

    const std::size_t cornerSliceCount = static_cast<std::size_t>(gridSpecification.cellCountZ) + 1U;
    const auto evaluateCornersForSlice = [&](std::size_t sliceIndex) {
        populateCornerSlice(gridSpecification, stratifiedField, static_cast<std::uint32_t>(sliceIndex), sampledGrid);
    };
    const auto evaluateEdgesForSlice = [&](std::size_t sliceIndex) {
        populateEdgeSlice(gridSpecification, stratifiedField, static_cast<std::uint32_t>(sliceIndex), sampledGrid);
    };

    if (workQueue != nullptr && workQueue->threadCount() > 1U) {
        workQueue->runBatch(cornerSliceCount, evaluateCornersForSlice);
        workQueue->runBatch(cornerSliceCount, evaluateEdgesForSlice);
    } else {
        for (std::size_t sliceIndex = 0U; sliceIndex < cornerSliceCount; ++sliceIndex) {
            evaluateCornersForSlice(sliceIndex);
        }
        for (std::size_t sliceIndex = 0U; sliceIndex < cornerSliceCount; ++sliceIndex) {
            evaluateEdgesForSlice(sliceIndex);
        }
    }

    return sampledGrid;
}

AnalyticalContouringResult extractAnalyticalStratifiedMesh(
    const dualContouring::DualContouringGridSpecification& gridSpecification,
    const AnalyticalStratifiedField& stratifiedField, core::WorkQueue* workQueue) {
    const dualContouring::HermiteSampledGrid sampledGrid =
        buildAnalyticalHermiteGrid(gridSpecification, stratifiedField, workQueue);

    std::uint32_t analyticalCrossingCount = 0U;
    for (const dualContouring::HermiteEdgeCrossing& crossing : sampledGrid.edgeCrossingsAlongX) {
        analyticalCrossingCount += crossing.valid ? 1U : 0U;
    }
    for (const dualContouring::HermiteEdgeCrossing& crossing : sampledGrid.edgeCrossingsAlongY) {
        analyticalCrossingCount += crossing.valid ? 1U : 0U;
    }
    for (const dualContouring::HermiteEdgeCrossing& crossing : sampledGrid.edgeCrossingsAlongZ) {
        analyticalCrossingCount += crossing.valid ? 1U : 0U;
    }

    dualContouring::DualContouringMesh mesh = dualContouring::extractDualContouringMesh(sampledGrid);

    double maximumQuadricResidualSquareMeters = 0.0;
    for (const dualContouring::DualContouringVertex& vertex : mesh.vertices) {
        const double signedDistanceMeters =
            evaluateAnalyticalStratifiedSignedDistanceMeters(stratifiedField, glm::dvec3(vertex.positionMeters));
        maximumQuadricResidualSquareMeters =
            std::max(maximumQuadricResidualSquareMeters, signedDistanceMeters * signedDistanceMeters);
    }

    const std::uint32_t activeCellCount = mesh.dualCellVertexCount;
    return AnalyticalContouringResult{
        .mesh = std::move(mesh),
        .maximumQuadricResidualSquareMeters = maximumQuadricResidualSquareMeters,
        .analyticalEdgeCrossingCount = analyticalCrossingCount,
        .activeCellCount = activeCellCount,
    };
}

} // namespace derivean::engine::analyticalContouring
