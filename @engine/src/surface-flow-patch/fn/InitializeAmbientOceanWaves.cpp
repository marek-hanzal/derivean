#include "surface-flow-patch/fn/InitializeAmbientOceanWaves.hpp"

#include "math/fn/Smoothstep.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureAndFoam.hpp"
#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureCache.hpp"
#include "surface-flow-patch/fn/EvaluateSurfaceFlowOpenBoundaryWaves.hpp"
#include "surface-flow-patch/fn/RebalanceAmbientWaveVolume.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <span>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr float minimumExposedAmbientWaveMask = 1.0e-4f;

void recordInitialBorderAmbientWaveState(LocalSurfaceFlowPatch& patch, std::span<const float> exposureMask) {
    const std::uint32_t side = patch.gridSideCells;
    const std::size_t borderEntryCount = 4U * static_cast<std::size_t>(side);
    auto& borderState = patch.initialBorderAmbientWaveState;
    borderState.gridSideCells = side;
    borderState.initialBorderWaveExposureFraction.assign(borderEntryCount, 0.0f);
    borderState.initialBorderUnperturbedDepthMeters.assign(borderEntryCount, 0.0);
    constexpr std::array<TileBorderSide, 4U> allBorderSides{TileBorderSide::West, TileBorderSide::East,
                                                            TileBorderSide::North, TileBorderSide::South};
    for (const TileBorderSide borderSide : allBorderSides) {
        for (std::uint32_t slot = 0U; slot < side; ++slot) {
            std::uint32_t row = 0U, column = 0U;
            borderCellRowColumn(borderSide, slot, side, row, column);
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
            const std::size_t borderIndex = borderAmbientWaveSlotIndex(borderSide, slot, side);
            borderState.initialBorderWaveExposureFraction[borderIndex] = exposureMask[cellIndex];
            borderState.initialBorderUnperturbedDepthMeters[borderIndex] =
                patch.state.cells[cellIndex].mobileDepthMeters;
        }
    }
}

} // namespace

void initializePatchAmbientOceanWaves(LocalSurfaceFlowPatch& patch) {
    patch.initializedWithAmbientOceanWaves = false;
    patch.initialBorderAmbientWaveState = {};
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
    double projectedEast = 0.0, projectedSouth = 0.0;
    detail::resolveProjectedWaveDirectionForAxes(patch.oceanWaveForcing, patch.eastAxisUnit, patch.southAxisUnit,
                                                 hasWaveDirection, projectedEast, projectedSouth);
    std::vector<float> exposureMask;
    computeCardinalWaveExposureField(side, connectedMask, hasWaveDirection, projectedEast, projectedSouth,
                                     exposureMask);

    // 2. Evaluate doubly-bounded dispersive wave elevation delta and propagation flux on exposed wet cells.
    const auto& cellAreas = patch.sharedGraph->cellAreasSquareMeters;
    std::vector<detail::AmbientWaveRebalanceEntry> rebalanceEntries;
    rebalanceEntries.reserve(cellCount);
    std::vector<double> cellElevationDeltasMeters(cellCount, 0.0);
    std::vector<glm::dvec3> cellWaveFluxWorldMeters(cellCount, glm::dvec3{0.0, 0.0, 0.0});
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const float rawExposure = exposureMask[cellIndex];
        const auto& cell = patch.state.cells[cellIndex];
        if (!(rawExposure > minimumExposedAmbientWaveMask) ||
            !(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
            continue;
        }
        double boundedElevationMeters = 0.0;
        glm::dvec3 boundedWaveFluxWorldMeters{0.0, 0.0, 0.0};
        if (!evaluateBoundedPatchOceanWaveCellSample(patch, cell, cellIndex, 0.0, boundedElevationMeters,
                                                     boundedWaveFluxWorldMeters)) {
            continue;
        }
        const double exposure = std::clamp(static_cast<double>(rawExposure), 0.0, 1.0);
        const double lowerBoundMeters = -detail::ambientWaveLowerDepthFraction * exposure * cell.mobileDepthMeters;
        const double upperBoundMeters = detail::ambientWaveUpperDepthFraction * exposure * cell.mobileDepthMeters;
        const std::uint32_t row = static_cast<std::uint32_t>(cellIndex / side);
        const std::uint32_t column = static_cast<std::uint32_t>(cellIndex % side);
        const std::uint32_t borderDistanceCells = std::min({row, side - 1U - row, column, side - 1U - column});
        const double interiorBorderTaper = simulation::math::evaluateSmoothStep(
            detail::ambientWaveBorderTaperStartCells, detail::ambientWaveBorderTaperEndCells,
            static_cast<double>(borderDistanceCells));
        cellElevationDeltasMeters[cellIndex] =
            std::clamp(exposure * boundedElevationMeters, lowerBoundMeters, upperBoundMeters);
        cellWaveFluxWorldMeters[cellIndex] = boundedWaveFluxWorldMeters;
        rebalanceEntries.push_back(detail::AmbientWaveRebalanceEntry{
            .cellIndex = cellIndex,
            .areaSquareMeters = cellAreas[cellIndex],
            .lowerBoundMeters = lowerBoundMeters,
            .upperBoundMeters = upperBoundMeters,
            .baseShiftFactorMeters =
                exposure * std::min(cell.mobileDepthMeters, detail::ambientWaveRebalanceDepthCapMeters),
            .interiorBorderTaper = interiorBorderTaper,
        });
    }
    if (rebalanceEntries.empty() ||
        !detail::rebalanceAmbientWaveElevationDeltas(rebalanceEntries, cellElevationDeltasMeters)) {
        return;
    }

    // 3. Initialize internal edge discharges and border snapshots using unperturbed t = 0 depths before mutating cells.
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
        const double firstExposure = static_cast<double>(exposureMask[firstIndex]);
        const double secondExposure = static_cast<double>(exposureMask[secondIndex]);
        if (!(wetDepthMeters > 0.0) ||
            !(0.5 * (firstExposure + secondExposure) > static_cast<double>(minimumExposedAmbientWaveMask))) {
            continue;
        }
        const glm::dvec3 chordVector = patch.cellDirectionsUnit[secondIndex] - patch.cellDirectionsUnit[firstIndex];
        const double chordLength = glm::length(chordVector);
        if (!(chordLength > 1.0e-15)) {
            continue;
        }
        const glm::dvec3 weightedFluxWorldMeters = 0.5 * (firstExposure * cellWaveFluxWorldMeters[firstIndex] +
                                                          secondExposure * cellWaveFluxWorldMeters[secondIndex]);
        const double edgeGravityMetersPerSecondSquared =
            0.5 * (patch.state.cells[firstIndex].gravityMetersPerSecondSquared +
                   patch.state.cells[secondIndex].gravityMetersPerSecondSquared);
        const double waveCelerityMetersPerSecond =
            std::sqrt(std::max(edgeGravityMetersPerSecondSquared * wetDepthMeters, 0.0));
        const double waveDischargeSquareMetersPerSecond =
            waveCelerityMetersPerSecond * glm::dot(chordVector / chordLength, weightedFluxWorldMeters);
        const double maximumSubcriticalDischarge =
            defaultLocalFlowFlatherMaximumFroudeNumber * waveCelerityMetersPerSecond * wetDepthMeters;
        if (std::isfinite(waveDischargeSquareMetersPerSecond)) {
            discharges[edgeIndex] = std::clamp(discharges[edgeIndex] + waveDischargeSquareMetersPerSecond,
                                               -maximumSubcriticalDischarge, maximumSubcriticalDischarge);
        }
    }

    recordInitialBorderAmbientWaveState(patch, exposureMask);
    for (const detail::AmbientWaveRebalanceEntry& entry : rebalanceEntries) {
        patch.state.cells[entry.cellIndex].mobileDepthMeters += cellElevationDeltasMeters[entry.cellIndex];
    }
    patch.initializedWithAmbientOceanWaves = true;
}

double combineCoupledSeamAmbientWaveDischarge(const LocalSurfaceFlowPatch& firstTile,
                                              const LocalSurfaceFlowPatch& secondTile, std::size_t firstIndex,
                                              std::size_t secondIndex, float firstBorderExposureFraction,
                                              float secondBorderExposureFraction, double firstUnperturbedDepthMeters,
                                              double secondUnperturbedDepthMeters, glm::dvec3 edgeTangentUnit,
                                              double baseSeamDischargeSquareMetersPerSecond) noexcept {
    const double firstExposure = std::clamp(static_cast<double>(firstBorderExposureFraction), 0.0, 1.0);
    const double secondExposure = std::clamp(static_cast<double>(secondBorderExposureFraction), 0.0, 1.0);
    if (!(0.5 * (firstExposure + secondExposure) > static_cast<double>(minimumExposedAmbientWaveMask))) {
        return baseSeamDischargeSquareMetersPerSecond;
    }
    simulation::surfaceFlow::SurfaceFlowCellState unperturbedFirstCell = firstTile.state.cells[firstIndex];
    simulation::surfaceFlow::SurfaceFlowCellState unperturbedSecondCell = secondTile.state.cells[secondIndex];
    unperturbedFirstCell.mobileDepthMeters = firstUnperturbedDepthMeters;
    unperturbedSecondCell.mobileDepthMeters = secondUnperturbedDepthMeters;
    const double wetDepthMeters = computePairCellsWetDepthMeters(unperturbedFirstCell, unperturbedSecondCell);
    if (!(wetDepthMeters > 0.0)) {
        return baseSeamDischargeSquareMetersPerSecond;
    }
    double unusedElevationMeters = 0.0;
    glm::dvec3 firstFluxWorldMeters{0.0, 0.0, 0.0};
    glm::dvec3 secondFluxWorldMeters{0.0, 0.0, 0.0};
    if ((firstExposure > static_cast<double>(minimumExposedAmbientWaveMask) &&
         !evaluateBoundedPatchOceanWaveCellSample(firstTile, unperturbedFirstCell, firstIndex, 0.0,
                                                  unusedElevationMeters, firstFluxWorldMeters)) ||
        (secondExposure > static_cast<double>(minimumExposedAmbientWaveMask) &&
         !evaluateBoundedPatchOceanWaveCellSample(secondTile, unperturbedSecondCell, secondIndex, 0.0,
                                                  unusedElevationMeters, secondFluxWorldMeters))) {
        return baseSeamDischargeSquareMetersPerSecond;
    }
    const double edgeGravity = 0.5 * (unperturbedFirstCell.gravityMetersPerSecondSquared +
                                      unperturbedSecondCell.gravityMetersPerSecondSquared);
    const double waveCelerity = std::sqrt(std::max(edgeGravity * wetDepthMeters, 0.0));
    const double maximumDischarge = defaultLocalFlowFlatherMaximumFroudeNumber * waveCelerity * wetDepthMeters;
    const glm::dvec3 averageFluxWorldMeters =
        0.5 * (firstExposure * firstFluxWorldMeters + secondExposure * secondFluxWorldMeters);
    const double waveDischarge = waveCelerity * glm::dot(edgeTangentUnit, averageFluxWorldMeters);
    if (!std::isfinite(waveDischarge)) {
        return baseSeamDischargeSquareMetersPerSecond;
    }
    return std::clamp(baseSeamDischargeSquareMetersPerSecond + waveDischarge, -maximumDischarge, maximumDischarge);
}

} // namespace derivean::engine::surfaceFlowPatch
