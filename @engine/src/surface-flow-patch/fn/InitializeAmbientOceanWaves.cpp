#include "surface-flow-patch/fn/InitializeAmbientOceanWaves.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureAndFoam.hpp"
#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureCache.hpp"
#include "surface-flow-patch/fn/EvaluateSurfaceFlowOpenBoundaryWaves.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr float minimumExposedAmbientWaveMask = 1.0e-4f;
constexpr double minimumRetainedMobileDepthFraction = 0.10;
constexpr std::uint32_t maximumVolumeRebalanceIterations = 12U;

} // namespace

void initializePatchAmbientOceanWaves(LocalSurfaceFlowPatch& patch) {
    patch.initializedWithAmbientOceanWaves = false;
    if (patch.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water || !patch.enableOpenBoundaryOceanWaves ||
        !patch.oceanWaveForcing.valid || !patch.sharedGraph || patch.gridSideCells < 2U) {
        return;
    }
    const std::uint32_t side = patch.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    if (patch.state.cells.size() != cellCount || patch.cellDirectionsUnit.size() != cellCount ||
        patch.sharedGraph->cellAreasSquareMeters.size() != cellCount) {
        return;
    }

    // 1. Compute strictly cardinal-face-blocked 5-ray wave-exposure shelter mask on the tile's initial wet cells.
    std::vector<std::uint8_t> wetMask(cellCount, 0U);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        wetMask[cellIndex] = static_cast<std::uint8_t>(patch.state.cells[cellIndex].mobileDepthMeters >
                                                       static_cast<double>(detail::wetConnectivityMinimumDepthMeters));
    }
    std::vector<std::uint8_t> connectedMask;
    std::vector<std::uint32_t> frontierQueue;
    detail::computeOpenOceanConnectivityMaskFromWetMask(side, wetMask, connectedMask, frontierQueue);

    bool hasWaveDirection = false;
    double projectedEast = 0.0;
    double projectedSouth = 0.0;
    detail::resolveProjectedWaveDirectionForAxes(patch.oceanWaveForcing, patch.eastAxisUnit, patch.southAxisUnit,
                                                 hasWaveDirection, projectedEast, projectedSouth);
    std::vector<float> exposureMask;
    computeCardinalWaveExposureField(side, connectedMask, hasWaveDirection, projectedEast, projectedSouth,
                                     exposureMask);

    // 2. Evaluate bounded dispersive wave elevation delta and directional propagation flux on exposed wet cells.
    std::vector<std::size_t> exposedCellIndices;
    exposedCellIndices.reserve(cellCount);
    std::vector<double> cellElevationDeltasMeters(cellCount, 0.0);
    std::vector<double> cellMinimumDeltasMeters(cellCount, 0.0);
    std::vector<glm::dvec3> cellWaveFluxWorldMeters(cellCount, glm::dvec3{0.0, 0.0, 0.0});
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const float cellExposure = exposureMask[cellIndex];
        const auto& cell = patch.state.cells[cellIndex];
        if (!(cellExposure > minimumExposedAmbientWaveMask) ||
            !(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
            continue;
        }
        double boundedElevationMeters = 0.0;
        glm::dvec3 boundedWaveFluxWorldMeters{0.0, 0.0, 0.0};
        if (!evaluateBoundedPatchOceanWaveCellSample(patch, cell, cellIndex, 0.0, boundedElevationMeters,
                                                     boundedWaveFluxWorldMeters)) {
            continue;
        }
        exposedCellIndices.push_back(cellIndex);
        cellElevationDeltasMeters[cellIndex] = static_cast<double>(cellExposure) * boundedElevationMeters;
        cellMinimumDeltasMeters[cellIndex] = -(1.0 - minimumRetainedMobileDepthFraction) * cell.mobileDepthMeters;
        cellWaveFluxWorldMeters[cellIndex] = boundedWaveFluxWorldMeters;
    }
    if (exposedCellIndices.empty()) {
        return;
    }

    // 3. Enforce exact area-weighted zero-mean elevation perturbation while clamping h_i + delta_i >= 0.10 * h_i
    //    and rebalancing any floor residual onto deeper wet cells so total tile water volume is conserved < 1e-12 m^3.
    const auto& cellAreas = patch.sharedGraph->cellAreasSquareMeters;
    std::vector<std::uint8_t> cellActiveForRebalance(exposedCellIndices.size(), 1U);
    world::CompensatedSum totalExposedAreaSum{};
    for (const std::size_t cellIndex : exposedCellIndices) {
        world::accumulate(totalExposedAreaSum, cellAreas[cellIndex]);
    }
    const double totalExposedAreaSquareMeters = world::combined(totalExposedAreaSum);
    for (std::uint32_t iteration = 0U; iteration < maximumVolumeRebalanceIterations; ++iteration) {
        world::CompensatedSum residualVolumeSum{};
        world::CompensatedSum activeAreaSum{};
        for (std::size_t listIndex = 0U; listIndex < exposedCellIndices.size(); ++listIndex) {
            const std::size_t cellIndex = exposedCellIndices[listIndex];
            const double areaSquareMeters = cellAreas[cellIndex];
            world::accumulate(residualVolumeSum, areaSquareMeters * cellElevationDeltasMeters[cellIndex]);
            if (cellActiveForRebalance[listIndex] != 0U) {
                world::accumulate(activeAreaSum, areaSquareMeters);
            }
        }
        const double residualVolumeCubicMeters = world::combined(residualVolumeSum);
        const double activeAreaSquareMeters = world::combined(activeAreaSum);
        if (std::abs(residualVolumeCubicMeters) <= 1.0e-14 * std::max(totalExposedAreaSquareMeters, 1.0) ||
            !(activeAreaSquareMeters > 0.0)) {
            break;
        }
        const double meanShiftMeters = residualVolumeCubicMeters / activeAreaSquareMeters;
        bool anyNewlyClamped = false;
        for (std::size_t listIndex = 0U; listIndex < exposedCellIndices.size(); ++listIndex) {
            if (cellActiveForRebalance[listIndex] == 0U) {
                continue;
            }
            const std::size_t cellIndex = exposedCellIndices[listIndex];
            const double shiftedDeltaMeters = cellElevationDeltasMeters[cellIndex] - meanShiftMeters;
            if (shiftedDeltaMeters <= cellMinimumDeltasMeters[cellIndex]) {
                cellElevationDeltasMeters[cellIndex] = cellMinimumDeltasMeters[cellIndex];
                cellActiveForRebalance[listIndex] = 0U;
                anyNewlyClamped = true;
            } else {
                cellElevationDeltasMeters[cellIndex] = shiftedDeltaMeters;
            }
        }
        if (!anyNewlyClamped &&
            std::abs(residualVolumeCubicMeters) <= 1.0e-13 * std::max(totalExposedAreaSquareMeters, 1.0)) {
            break;
        }
    }

    for (const std::size_t cellIndex : exposedCellIndices) {
        patch.state.cells[cellIndex].mobileDepthMeters += cellElevationDeltasMeters[cellIndex];
    }

    // 4. Initialize conservative wet-wet internal edge discharges matching EvaluateSurfaceFlowOpenBoundaryWaves.
    const auto& edges = patch.sharedGraph->edges;
    auto& discharges = patch.state.edgeUnitDischargesSquareMetersPerSecond;
    if (discharges.size() != edges.size()) {
        discharges.assign(edges.size(), 0.0);
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < edges.size(); ++edgeIndex) {
        const auto& edge = edges[edgeIndex];
        const std::size_t firstIndex = edge.firstCellIndex;
        const std::size_t secondIndex = edge.secondCellIndex;
        const double wetDepthMeters =
            computePairCellsWetDepthMeters(patch.state.cells[firstIndex], patch.state.cells[secondIndex]);
        if (!(wetDepthMeters > 0.0)) {
            continue;
        }
        const double firstExposure = static_cast<double>(exposureMask[firstIndex]);
        const double secondExposure = static_cast<double>(exposureMask[secondIndex]);
        if (!(0.5 * (firstExposure + secondExposure) > static_cast<double>(minimumExposedAmbientWaveMask))) {
            continue;
        }
        const glm::dvec3 chordVector = patch.cellDirectionsUnit[secondIndex] - patch.cellDirectionsUnit[firstIndex];
        const double chordLength = glm::length(chordVector);
        if (!(chordLength > 1.0e-15)) {
            continue;
        }
        const glm::dvec3 edgeNormalUnit = chordVector / chordLength;
        const glm::dvec3 weightedFluxWorldMeters = 0.5 * (firstExposure * cellWaveFluxWorldMeters[firstIndex] +
                                                          secondExposure * cellWaveFluxWorldMeters[secondIndex]);
        const double edgeGravityMetersPerSecondSquared =
            0.5 * (patch.state.cells[firstIndex].gravityMetersPerSecondSquared +
                   patch.state.cells[secondIndex].gravityMetersPerSecondSquared);
        const double waveCelerityMetersPerSecond =
            std::sqrt(std::max(edgeGravityMetersPerSecondSquared * wetDepthMeters, 0.0));
        const double waveDischargeSquareMetersPerSecond =
            waveCelerityMetersPerSecond * glm::dot(edgeNormalUnit, weightedFluxWorldMeters);
        const double maximumSubcriticalDischarge =
            defaultLocalFlowFlatherMaximumFroudeNumber * waveCelerityMetersPerSecond * wetDepthMeters;
        discharges[edgeIndex] = std::clamp(discharges[edgeIndex] + waveDischargeSquareMetersPerSecond,
                                           -maximumSubcriticalDischarge, maximumSubcriticalDischarge);
    }

    patch.initializedWithAmbientOceanWaves = true;
}

double combineCoupledSeamAmbientWaveDischarge(const LocalSurfaceFlowPatch& firstTile,
                                              const LocalSurfaceFlowPatch& secondTile, std::size_t firstIndex,
                                              std::size_t secondIndex, glm::dvec3 edgeTangentUnit,
                                              double baseSeamDischargeSquareMetersPerSecond) noexcept {
    const auto& firstCell = firstTile.state.cells[firstIndex];
    const auto& secondCell = secondTile.state.cells[secondIndex];
    const double wetDepthMeters = computePairCellsWetDepthMeters(firstCell, secondCell);
    if (!(wetDepthMeters > 0.0)) {
        return baseSeamDischargeSquareMetersPerSecond;
    }
    double firstElevationMeters = 0.0;
    double secondElevationMeters = 0.0;
    glm::dvec3 firstFluxWorldMeters{0.0, 0.0, 0.0};
    glm::dvec3 secondFluxWorldMeters{0.0, 0.0, 0.0};
    if (!evaluateBoundedPatchOceanWaveCellSample(firstTile, firstCell, firstIndex, 0.0, firstElevationMeters,
                                                 firstFluxWorldMeters) ||
        !evaluateBoundedPatchOceanWaveCellSample(secondTile, secondCell, secondIndex, 0.0, secondElevationMeters,
                                                 secondFluxWorldMeters)) {
        return baseSeamDischargeSquareMetersPerSecond;
    }
    const double edgeGravity =
        0.5 * (firstCell.gravityMetersPerSecondSquared + secondCell.gravityMetersPerSecondSquared);
    const double waveCelerity = std::sqrt(std::max(edgeGravity * wetDepthMeters, 0.0));
    const double maximumDischarge = defaultLocalFlowFlatherMaximumFroudeNumber * waveCelerity * wetDepthMeters;
    const glm::dvec3 averageFluxWorldMeters = 0.5 * (firstFluxWorldMeters + secondFluxWorldMeters);
    return std::clamp(baseSeamDischargeSquareMetersPerSecond +
                          waveCelerity * glm::dot(edgeTangentUnit, averageFluxWorldMeters),
                      -maximumDischarge, maximumDischarge);
}

} // namespace derivean::engine::surfaceFlowPatch
