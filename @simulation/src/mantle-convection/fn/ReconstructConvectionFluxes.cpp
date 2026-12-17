#include "mantle-convection/fn/ReconstructConvectionFluxes.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::mantleConvection {

PressureProjectionSummary reconstructDivergenceFreeFluxes(ConvectionNetwork& network,
                                                          std::span<const double> dynamicPressurePascals,
                                                          std::uint32_t solverIterations) {
    const std::size_t cellCount = network.cellCount;
    std::vector<double> residualDivergence(cellCount, 0.0);
    double maximumVelocity = 0.0;
    bool anyFlow = false;

    for (auto& face : network.faces) {
        const double massAreaFactor = face.referenceDensityKilogramsPerCubicMeter * face.faceAreaSquareMeters;
        const double preliminaryMassFlux = massAreaFactor * face.preliminaryVelocityMetersPerSecond;
        const double pressureDifference =
            dynamicPressurePascals[face.secondCellIndex] - dynamicPressurePascals[face.firstCellIndex];
        const double projectedMassFlux =
            preliminaryMassFlux - face.pressureConductanceKilogramsPerPascalSecond * pressureDifference;
        face.projectedMassFluxKilogramsPerSecond = projectedMassFlux;
        if (projectedMassFlux != 0.0) {
            anyFlow = true;
            residualDivergence[face.firstCellIndex] += projectedMassFlux;
            residualDivergence[face.secondCellIndex] -= projectedMassFlux;
            if (massAreaFactor > 0.0) {
                maximumVelocity = std::max(maximumVelocity, std::abs(projectedMassFlux) / massAreaFactor);
            }
        }
    }

    world::CompensatedSum residualNormSquaredSum{};
    world::CompensatedSum preliminaryNormSquaredSum{};
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        world::accumulate(residualNormSquaredSum, residualDivergence[cellIndex] * residualDivergence[cellIndex]);
        const double initialDivergence = network.rightHandSideKilogramsPerSecond[cellIndex];
        world::accumulate(preliminaryNormSquaredSum, initialDivergence * initialDivergence);
    }
    const double initialNorm = std::sqrt(std::max(0.0, world::combined(preliminaryNormSquaredSum)));
    const double finalNorm = std::sqrt(std::max(0.0, world::combined(residualNormSquaredSum)));
    const double relativeDivergence = initialNorm > 0.0 ? (finalNorm / initialNorm) : 0.0;

    world::CompensatedSum upperMantleSpeedSum{};
    std::size_t upperMantleFaceCount = 0U;
    for (const std::uint32_t faceIndex : network.upperMantleLateralFaceByVoronoiEdge) {
        if (faceIndex == invalidVoronoiEdgeIndex || faceIndex >= network.faces.size()) {
            continue;
        }
        const auto& face = network.faces[faceIndex];
        const double massAreaFactor = face.referenceDensityKilogramsPerCubicMeter * face.faceAreaSquareMeters;
        if (massAreaFactor > 0.0) {
            world::accumulate(upperMantleSpeedSum, std::abs(face.projectedMassFluxKilogramsPerSecond) / massAreaFactor);
            ++upperMantleFaceCount;
        }
    }

    // Extract volume-weighted zero-mean upper-mantle dynamic pressure anomaly P_dyn [Pa] at the base of the
    // lithosphere (upperMantleLayer = K - 2) from the exact divergence-free Brinkman-Stokes pressure projection.
    network.upperMantleDynamicPressurePascals.assign(network.columnCount, 0.0);
    if (network.columnCount > 0U && network.radialLayerCount > 0U) {
        const std::uint32_t upperMantleLayer = network.radialLayerCount >= 2U ? (network.radialLayerCount - 2U) : 0U;
        const bool hasCellVolumes = network.upperMantleCellVolumesCubicMeters.size() == network.columnCount;
        world::CompensatedSum weightedPressureSum{};
        world::CompensatedSum volumeSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < network.columnCount; ++columnIndex) {
            const std::uint32_t upperCell =
                world::columnCellIndex(columnIndex, upperMantleLayer, network.radialLayerCount);
            if (upperCell < dynamicPressurePascals.size()) {
                const double cellPressure = dynamicPressurePascals[upperCell];
                const double weight = hasCellVolumes ? network.upperMantleCellVolumesCubicMeters[columnIndex] : 1.0;
                network.upperMantleDynamicPressurePascals[columnIndex] = cellPressure;
                world::accumulate(weightedPressureSum, weight * cellPressure);
                world::accumulate(volumeSum, weight);
            }
        }
        const double totalWeight = world::combined(volumeSum);
        const double meanPressure = totalWeight > 0.0 ? (world::combined(weightedPressureSum) / totalWeight) : 0.0;
        if (meanPressure != 0.0) {
            for (double& entry : network.upperMantleDynamicPressurePascals) {
                entry -= meanPressure;
            }
        }
    }

    return PressureProjectionSummary{
        .solverIterations = solverIterations,
        .relativeDivergenceResidual = relativeDivergence,
        .maximumFaceVelocityMetersPerSecond = maximumVelocity,
        .meanUpperMantleVelocityMetersPerSecond =
            upperMantleFaceCount > 0U
                ? (world::combined(upperMantleSpeedSum) / static_cast<double>(upperMantleFaceCount))
                : 0.0,
        .hasNonZeroFlow = anyFlow,
    };
}

} // namespace derivean::simulation::mantleConvection
