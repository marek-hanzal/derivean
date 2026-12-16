#include "regional-crust-cascade/fn/ApplyStageABrittleShearLocalization.hpp"

#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

[[nodiscard]] inline core::Vector3Double toDoubleVector(const glm::vec3& vector) noexcept {
    return {static_cast<double>(vector.x), static_cast<double>(vector.y), static_cast<double>(vector.z)};
}

} // namespace

void applyConservativeVectorFluxDivergence(std::uint32_t sideCells, std::span<const float> cellSpacingMetersU,
                                           std::span<const float> cellSpacingMetersV,
                                           std::span<const float> cellAreaSquareMeters,
                                           std::span<const glm::vec3> tangentUnitU,
                                           std::span<const glm::vec3> tangentUnitV,
                                           std::span<const core::Vector3Double> massTransferFluxVectorsSquareMeters,
                                           bool zeroExteriorBoundaryFlux, std::vector<float>& elevationMetersInOut,
                                           std::vector<float>& deltaElevationOut, core::WorkQueue* workQueue) {
    const std::size_t cellCount = static_cast<std::size_t>(sideCells) * sideCells;
    if (sideCells < 3U || elevationMetersInOut.size() != cellCount ||
        massTransferFluxVectorsSquareMeters.size() != cellCount || tangentUnitU.size() != cellCount ||
        tangentUnitV.size() != cellCount) {
        return;
    }

    std::vector<double> faceFluxEastCubicMeters(cellCount, 0.0);
    std::vector<double> faceFluxSouthCubicMeters(cellCount, 0.0);
    deltaElevationOut.assign(cellCount, 0.0f);

    // Pass 1: antisymmetric staggered face mass-transfer volumes [m^3] in double precision so subtracting adjacent
    // 10^9 m^3 wide-belt fluxes never loses millimeter precision to float32 cancellation.
    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            const bool hasSouthNeighbor = (row + 1U) < sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const core::Vector3Double centerFlux = massTransferFluxVectorsSquareMeters[center];
                if (column + 1U < sideCells) {
                    const std::size_t east = center + 1U;
                    const core::Vector3Double faceFlux =
                        core::scaleVector(core::addVectors(centerFlux, massTransferFluxVectorsSquareMeters[east]), 0.5);
                    const core::Vector3Double centerNormal = toDoubleVector(tangentUnitU[center]);
                    const core::Vector3Double rawNormal =
                        core::addVectors(centerNormal, toDoubleVector(tangentUnitU[east]));
                    const double normalLength = core::computeVectorLength(rawNormal);
                    const core::Vector3Double faceNormal =
                        normalLength > 1.0e-6 ? core::scaleVector(rawNormal, 1.0 / normalLength) : centerNormal;
                    const double faceLength =
                        0.5 * (static_cast<double>(cellSpacingMetersV[center]) + cellSpacingMetersV[east]);
                    faceFluxEastCubicMeters[center] = core::computeDotProduct(faceFlux, faceNormal) * faceLength;
                }
                if (hasSouthNeighbor) {
                    const std::size_t south = center + sideCells;
                    const core::Vector3Double faceFlux = core::scaleVector(
                        core::addVectors(centerFlux, massTransferFluxVectorsSquareMeters[south]), 0.5);
                    const core::Vector3Double centerNormal = toDoubleVector(tangentUnitV[center]);
                    const core::Vector3Double rawNormal =
                        core::addVectors(centerNormal, toDoubleVector(tangentUnitV[south]));
                    const double normalLength = core::computeVectorLength(rawNormal);
                    const core::Vector3Double faceNormal =
                        normalLength > 1.0e-6 ? core::scaleVector(rawNormal, 1.0 / normalLength) : centerNormal;
                    const double faceLength =
                        0.5 * (static_cast<double>(cellSpacingMetersU[center]) + cellSpacingMetersU[south]);
                    faceFluxSouthCubicMeters[center] = core::computeDotProduct(faceFlux, faceNormal) * faceLength;
                }
            }
        }
    });

    // Pass 2: exact finite-volume flux divergence conserving solid mass/volume across all interior faces.
    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const bool onOuterRim =
                    (row == 0U || row + 1U == sideCells || column == 0U || column + 1U == sideCells);
                if (!zeroExteriorBoundaryFlux && onOuterRim) {
                    continue;
                }
                const double fluxWest = column > 0U ? faceFluxEastCubicMeters[center - 1U] : 0.0;
                const double fluxEast = (column + 1U < sideCells) ? faceFluxEastCubicMeters[center] : 0.0;
                const double fluxNorth = row > 0U ? faceFluxSouthCubicMeters[center - sideCells] : 0.0;
                const double fluxSouth = (row + 1U < sideCells) ? faceFluxSouthCubicMeters[center] : 0.0;
                const double netVolumeCubicMeters = (fluxWest - fluxEast) + (fluxNorth - fluxSouth);
                const float deltaMeters = static_cast<float>(
                    netVolumeCubicMeters / std::max(static_cast<double>(cellAreaSquareMeters[center]), 1.0));
                deltaElevationOut[center] = deltaMeters;
                elevationMetersInOut[center] += deltaMeters;
            }
        }
    });
}

void applyConservativeVectorFluxDivergence(std::uint32_t sideCells, std::span<const float> cellSpacingMetersU,
                                           std::span<const float> cellSpacingMetersV,
                                           std::span<const float> cellAreaSquareMeters,
                                           std::span<const glm::vec3> tangentUnitU,
                                           std::span<const glm::vec3> tangentUnitV,
                                           std::span<const glm::vec3> massTransferFluxVectorsSquareMeters,
                                           bool zeroExteriorBoundaryFlux, std::vector<float>& elevationMetersInOut,
                                           std::vector<float>& deltaElevationOut, core::WorkQueue* workQueue) {
    std::vector<core::Vector3Double> fluxVectorsDouble(massTransferFluxVectorsSquareMeters.size());
    for (std::size_t index = 0U; index < massTransferFluxVectorsSquareMeters.size(); ++index) {
        fluxVectorsDouble[index] = toDoubleVector(massTransferFluxVectorsSquareMeters[index]);
    }
    applyConservativeVectorFluxDivergence(sideCells, cellSpacingMetersU, cellSpacingMetersV, cellAreaSquareMeters,
                                          tangentUnitU, tangentUnitV, fluxVectorsDouble, zeroExteriorBoundaryFlux,
                                          elevationMetersInOut, deltaElevationOut, workQueue);
}

} // namespace derivean::engine::regionalCrustCascade
