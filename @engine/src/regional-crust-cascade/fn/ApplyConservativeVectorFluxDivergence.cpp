#include "regional-crust-cascade/fn/ApplyStageABrittleShearLocalization.hpp"

#include <algorithm>
#include <cstddef>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

template <typename Body> void runDivergenceRowBands(std::uint32_t rowCount, core::WorkQueue* workQueue, Body&& body) {
    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(rowCount) + rowsPerBatch - 1U) / rowsPerBatch;
    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, [&](std::size_t batchIndex) noexcept {
            const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
            const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, rowCount);
            body(beginRow, endRow);
        });
    } else {
        body(0U, rowCount);
    }
}

} // namespace

void applyConservativeVectorFluxDivergence(std::uint32_t sideCells, std::span<const float> cellSpacingMetersU,
                                           std::span<const float> cellSpacingMetersV,
                                           std::span<const float> cellAreaSquareMeters,
                                           std::span<const glm::vec3> tangentUnitU,
                                           std::span<const glm::vec3> tangentUnitV,
                                           std::span<const glm::vec3> massTransferFluxVectorsSquareMeters,
                                           bool zeroExteriorBoundaryFlux, std::vector<float>& elevationMetersInOut,
                                           std::vector<float>& deltaElevationOut, core::WorkQueue* workQueue) {
    const std::size_t cellCount = static_cast<std::size_t>(sideCells) * sideCells;
    if (sideCells < 3U || elevationMetersInOut.size() != cellCount ||
        massTransferFluxVectorsSquareMeters.size() != cellCount || tangentUnitU.size() != cellCount ||
        tangentUnitV.size() != cellCount) {
        return;
    }

    std::vector<float> faceFluxEastCubicMeters(cellCount, 0.0f);
    std::vector<float> faceFluxSouthCubicMeters(cellCount, 0.0f);
    deltaElevationOut.assign(cellCount, 0.0f);

    // Pass 1: antisymmetric staggered face mass-transfer volumes [m^3] (identical magnitude for both sharing cells).
    runDivergenceRowBands(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            const bool hasSouthNeighbor = (row + 1U) < sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const glm::vec3 centerFlux = massTransferFluxVectorsSquareMeters[center];
                if (column + 1U < sideCells) {
                    const std::size_t east = center + 1U;
                    const glm::vec3 faceFlux = 0.5f * (centerFlux + massTransferFluxVectorsSquareMeters[east]);
                    const glm::vec3 rawNormal = tangentUnitU[center] + tangentUnitU[east];
                    const float normalLength = glm::length(rawNormal);
                    const glm::vec3 faceNormal =
                        normalLength > 1.0e-5f ? (rawNormal / normalLength) : tangentUnitU[center];
                    const float faceLength = 0.5f * (cellSpacingMetersV[center] + cellSpacingMetersV[east]);
                    faceFluxEastCubicMeters[center] = glm::dot(faceFlux, faceNormal) * faceLength;
                }
                if (hasSouthNeighbor) {
                    const std::size_t south = center + sideCells;
                    const glm::vec3 faceFlux = 0.5f * (centerFlux + massTransferFluxVectorsSquareMeters[south]);
                    const glm::vec3 rawNormal = tangentUnitV[center] + tangentUnitV[south];
                    const float normalLength = glm::length(rawNormal);
                    const glm::vec3 faceNormal =
                        normalLength > 1.0e-5f ? (rawNormal / normalLength) : tangentUnitV[center];
                    const float faceLength = 0.5f * (cellSpacingMetersU[center] + cellSpacingMetersU[south]);
                    faceFluxSouthCubicMeters[center] = glm::dot(faceFlux, faceNormal) * faceLength;
                }
            }
        }
    });

    // Pass 2: exact finite-volume flux divergence conserving solid mass/volume across all interior faces.
    runDivergenceRowBands(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const bool onOuterRim =
                    (row == 0U || row + 1U == sideCells || column == 0U || column + 1U == sideCells);
                if (!zeroExteriorBoundaryFlux && onOuterRim) {
                    continue;
                }
                const float fluxWest = column > 0U ? faceFluxEastCubicMeters[center - 1U] : 0.0f;
                const float fluxEast = (column + 1U < sideCells) ? faceFluxEastCubicMeters[center] : 0.0f;
                const float fluxNorth = row > 0U ? faceFluxSouthCubicMeters[center - sideCells] : 0.0f;
                const float fluxSouth = (row + 1U < sideCells) ? faceFluxSouthCubicMeters[center] : 0.0f;
                const float netVolumeCubicMeters = (fluxWest - fluxEast) + (fluxNorth - fluxSouth);
                const float deltaMeters = netVolumeCubicMeters / std::max(cellAreaSquareMeters[center], 1.0f);
                deltaElevationOut[center] = deltaMeters;
                elevationMetersInOut[center] += deltaMeters;
            }
        }
    });
}

} // namespace derivean::engine::regionalCrustCascade
