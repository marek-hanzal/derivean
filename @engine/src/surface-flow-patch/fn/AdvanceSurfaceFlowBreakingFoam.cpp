#include "surface-flow-patch/fn/AdvanceSurfaceFlowBreakingFoam.hpp"

#include "math/fn/Smoothstep.hpp"
#include "surface-flow-patch/fn/AdvanceCoupledSeamMomentum.hpp"
#include "surface-flow-patch/fn/ReconstructSurfaceFlowVelocity.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::size_t resolveBorderNeighborCellIndex(const TileBorderBreakingFoamView& borderView,
                                                         std::uint32_t slot) noexcept {
    const std::uint32_t mappedSlot =
        borderView.reverseSlotOrder ? (borderView.neighborGridSideCells - 1U - slot) : slot;
    std::uint32_t neighborRow = 0U;
    std::uint32_t neighborColumn = 0U;
    borderCellRowColumn(borderView.neighborBorderSide, mappedSlot, borderView.neighborGridSideCells, neighborRow,
                        neighborColumn);
    return static_cast<std::size_t>(neighborRow) * borderView.neighborGridSideCells + neighborColumn;
}

[[nodiscard]] std::vector<TileFourBorderBreakingFoam> buildTileBorderBreakingFoamViews(
    const CoupledSurfaceFlowDomainLayout& layout, std::size_t tileCount,
    std::span<const simulation::surfaceFlow::SurfaceFlowCellState> coupledCells,
    std::span<const float> coupledBreakingFoam) {
    std::vector<TileFourBorderBreakingFoam> views(tileCount);
    const auto assignSide = [](TileFourBorderBreakingFoam& border, TileBorderSide side,
                               const TileBorderBreakingFoamView& view) noexcept {
        if (side == TileBorderSide::West) {
            border.west = view;
        } else if (side == TileBorderSide::East) {
            border.east = view;
        } else if (side == TileBorderSide::North) {
            border.north = view;
        } else {
            border.south = view;
        }
    };
    for (const auto& binding : layout.seamBindings) {
        const std::size_t firstOffset = binding.firstTileIndex * layout.cellsPerTile;
        const std::size_t secondOffset = binding.secondTileIndex * layout.cellsPerTile;
        assignSide(views[binding.firstTileIndex], binding.descriptor.firstTileBorderSide,
                   {coupledCells.data() + secondOffset, coupledBreakingFoam.data() + secondOffset,
                    binding.descriptor.secondTileBorderSide, layout.gridSideCells,
                    binding.descriptor.reverseSecondTileSlotOrder});
        assignSide(views[binding.secondTileIndex], binding.descriptor.secondTileBorderSide,
                   {coupledCells.data() + firstOffset, coupledBreakingFoam.data() + firstOffset,
                    binding.descriptor.firstTileBorderSide, layout.gridSideCells,
                    binding.descriptor.reverseSecondTileSlotOrder});
    }
    return views;
}

} // namespace

void advanceTileRowStripBreakingFoam(std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells,
                                     std::span<const double> tileInternalDischarges,
                                     std::span<const float> readBreakingFoam, std::span<float> writeBreakingFoam,
                                     std::uint32_t gridSideCells, double cellSpacingMeters, double substepSeconds,
                                     std::uint32_t beginRow, std::uint32_t endRow,
                                     const TileFourBorderDischarges* borderDischarges,
                                     const TileFourBorderBreakingFoam* borderFoam) noexcept {
    const std::uint32_t side = gridSideCells;
    if (side < 2U || !(cellSpacingMeters > 0.0) || !(substepSeconds > 0.0)) {
        return;
    }
    const std::uint32_t clampedEndRow = std::min(endRow, side);
    const double safeSpacingMeters = std::max(cellSpacingMeters, 1.0e-3);
    const double inverseSpacingPerMeter = 1.0 / safeSpacingMeters;
    const double decayFactor = std::exp(-substepSeconds / breakingFoamDecayTimeConstantSeconds);

    const auto sampleCardinalNeighbor = [&](bool isInterior, std::size_t interiorIndex,
                                            const TileBorderBreakingFoamView* borderView, std::uint32_t borderSlot,
                                            double centerElevationMeters, double& neighborSlopeOut,
                                            double& neighborFoamOut) noexcept {
        neighborSlopeOut = 0.0;
        neighborFoamOut = 0.0;
        const simulation::surfaceFlow::SurfaceFlowCellState* neighborCell = nullptr;
        float rawFoam = 0.0f;
        if (isInterior) {
            neighborCell = &tileCells[interiorIndex];
            rawFoam = readBreakingFoam[interiorIndex];
        } else if (borderView != nullptr && borderView->valid()) {
            const std::size_t remoteIndex = resolveBorderNeighborCellIndex(*borderView, borderSlot);
            neighborCell = &borderView->neighborCells[remoteIndex];
            rawFoam = borderView->neighborBreakingFoam[remoteIndex];
        } else {
            return;
        }
        if (neighborCell->mobileDepthMeters > breakingFoamWetSlopeNeighborDepthMeters) {
            const double neighborElevation = neighborCell->bedElevationMeters + neighborCell->mobileDepthMeters;
            neighborSlopeOut = std::abs(neighborElevation - centerElevationMeters) * inverseSpacingPerMeter;
        }
        if (neighborCell->mobileDepthMeters > breakingFoamMinimumActiveDepthMeters) {
            neighborFoamOut = std::clamp(static_cast<double>(rawFoam), 0.0, 1.0);
        }
    };

    for (std::uint32_t row = beginRow; row < clampedEndRow; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t cellIndex = rowOffset + column;
            const auto& cell = tileCells[cellIndex];
            const double depthMeters = cell.mobileDepthMeters;
            if (!std::isfinite(depthMeters) || !(depthMeters > breakingFoamMinimumActiveDepthMeters)) {
                writeBreakingFoam[cellIndex] = 0.0f;
                continue;
            }

            const double centerElevationMeters = cell.bedElevationMeters + depthMeters;
            double westSlope = 0.0, westFoam = 0.0;
            double eastSlope = 0.0, eastFoam = 0.0;
            double northSlope = 0.0, northFoam = 0.0;
            double southSlope = 0.0, southFoam = 0.0;
            sampleCardinalNeighbor(column > 0U, cellIndex - 1U, borderFoam != nullptr ? &borderFoam->west : nullptr,
                                   row, centerElevationMeters, westSlope, westFoam);
            sampleCardinalNeighbor(column + 1U < side, cellIndex + 1U,
                                   borderFoam != nullptr ? &borderFoam->east : nullptr, row, centerElevationMeters,
                                   eastSlope, eastFoam);
            sampleCardinalNeighbor(row > 0U, cellIndex - side, borderFoam != nullptr ? &borderFoam->north : nullptr,
                                   column, centerElevationMeters, northSlope, northFoam);
            sampleCardinalNeighbor(row + 1U < side, cellIndex + side,
                                   borderFoam != nullptr ? &borderFoam->south : nullptr, column, centerElevationMeters,
                                   southSlope, southFoam);

            // 1. Miche (1944) wet-only free-surface steepness breaking onset (0.10..0.28 shallow, 0.18..0.42 deep).
            const double slopeMagnitude = std::hypot(std::max(westSlope, eastSlope), std::max(northSlope, southSlope));
            const double shallowFactor = 1.0 - simulation::math::evaluateSmoothStep(0.35, 3.5, depthMeters);
            const double onsetSlope = 0.18 - 0.08 * shallowFactor;
            const double fullFoamSlope = 0.42 - 0.14 * shallowFactor;
            const double steepnessGeneration =
                simulation::math::evaluateSmoothStep(onsetSlope, fullFoamSlope, slopeMagnitude);

            // 2. Stoker (1957) / Peregrine (1983) hydraulic bore & plunging flux convergence.
            const ReconstructedCellVelocityAndConvergence velocitySample = reconstructCellCenterVelocityAndConvergence(
                depthMeters, cell.gravityMetersPerSecondSquared, tileInternalDischarges, side, safeSpacingMeters, row,
                column, borderDischarges);
            const double safeGravity = std::max(cell.gravityMetersPerSecondSquared, 1.0e-3);
            const double normalizedConvergence = std::max(0.0, velocitySample.fluxConvergenceMetersPerSecond) /
                                                 std::sqrt(safeGravity * std::max(depthMeters, 0.05));
            const double convergenceGeneration =
                simulation::math::evaluateSmoothStep(0.06, 0.24, normalizedConvergence);

            // 3. Shallow aerated swash Froude bore generation.
            const double velocityEast = static_cast<double>(velocitySample.velocityEastMetersPerSecond);
            const double velocitySouth = static_cast<double>(velocitySample.velocitySouthMetersPerSecond);
            const double speedMetersPerSecond = std::hypot(velocityEast, velocitySouth);
            const double froudeNumber =
                speedMetersPerSecond /
                std::sqrt(safeGravity * std::max(depthMeters, velocityRegularizationDepthMeters));
            const double swashGeneration = simulation::math::evaluateSmoothStep(0.45, 0.95, froudeNumber) *
                                           simulation::math::evaluateSmoothStep(0.35, 1.10, speedMetersPerSecond) *
                                           (1.0 - simulation::math::evaluateSmoothStep(0.40, 1.80, depthMeters));
            const double breakingGeneration = std::max({steepnessGeneration, convergenceGeneration, swashGeneration});

            // 4. First-order upwind advection along C-grid velocity + Monahan exponential bubble-raft decay.
            double courantEast = (velocityEast * substepSeconds) * inverseSpacingPerMeter;
            double courantSouth = (velocitySouth * substepSeconds) * inverseSpacingPerMeter;
            const double absoluteCourantSum = std::abs(courantEast) + std::abs(courantSouth);
            if (absoluteCourantSum > breakingFoamMaximumAdvectionCourantSum) {
                const double scaleFactor = breakingFoamMaximumAdvectionCourantSum / absoluteCourantSum;
                courantEast *= scaleFactor;
                courantSouth *= scaleFactor;
            }
            const double absoluteCourantEast = std::abs(courantEast);
            const double absoluteCourantSouth = std::abs(courantSouth);
            const double centerFoam = std::clamp(static_cast<double>(readBreakingFoam[cellIndex]), 0.0, 1.0);
            const double upwindEastFoam = courantEast >= 0.0 ? westFoam : eastFoam;
            const double upwindSouthFoam = courantSouth >= 0.0 ? northFoam : southFoam;
            const double advectedFoam = (1.0 - absoluteCourantEast - absoluteCourantSouth) * centerFoam +
                                        absoluteCourantEast * upwindEastFoam + absoluteCourantSouth * upwindSouthFoam;
            const double nextFoam = std::clamp(std::max(advectedFoam * decayFactor, breakingGeneration), 0.0, 1.0);
            writeBreakingFoam[cellIndex] = static_cast<float>(nextFoam);
        }
    }
}

void advanceTileBreakingFoamFraction(LocalSurfaceFlowPatch& patch, double substepSeconds,
                                     std::vector<float>& scratchBreakingFoam) {
    if (patch.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water || patch.gridSideCells < 2U ||
        !(substepSeconds > 0.0)) {
        return;
    }
    const std::size_t cellCount = patch.state.cells.size();
    if (patch.cellBreakingFoamFraction.size() != cellCount) {
        patch.cellBreakingFoamFraction.assign(cellCount, 0.0f);
    }
    scratchBreakingFoam.assign(patch.cellBreakingFoamFraction.begin(), patch.cellBreakingFoamFraction.end());
    advanceTileRowStripBreakingFoam(patch.state.cells, patch.state.edgeUnitDischargesSquareMetersPerSecond,
                                    scratchBreakingFoam, patch.cellBreakingFoamFraction, patch.gridSideCells,
                                    patch.cellSpacingMeters, substepSeconds, 0U, patch.gridSideCells);
}

void advanceCoupledDomainBreakingFoam(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                      const CoupledSurfaceFlowDomainLayout& layout,
                                      const simulation::surfaceFlow::SurfaceFlowState& coupledState,
                                      double substepSeconds, std::vector<float>& coupledBreakingFoamInOut,
                                      std::vector<float>& coupledBreakingFoamScratch, core::WorkQueue* workQueue) {
    if (coupledTiles.empty() || coupledTiles.front()->fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water ||
        layout.gridSideCells < 2U || !(substepSeconds > 0.0)) {
        return;
    }
    const std::size_t tileCount = coupledTiles.size();
    const std::size_t totalCells = tileCount * layout.cellsPerTile;
    if (coupledBreakingFoamInOut.size() != totalCells) {
        coupledBreakingFoamInOut.assign(totalCells, 0.0f);
    }
    coupledBreakingFoamScratch.assign(coupledBreakingFoamInOut.begin(), coupledBreakingFoamInOut.end());
    const auto borderDischarges =
        buildTileBorderDischargeViews(layout, tileCount, coupledState.edgeUnitDischargesSquareMetersPerSecond);
    const auto borderFoam =
        buildTileBorderBreakingFoamViews(layout, tileCount, coupledState.cells, coupledBreakingFoamScratch);

    const std::uint32_t side = layout.gridSideCells;
    constexpr std::size_t foamStripsPerTile = 4U;
    const std::size_t stripsPerTile = side >= foamStripsPerTile ? foamStripsPerTile : 1U;
    const std::size_t totalStrips = tileCount * stripsPerTile;
    const auto runStrip = [&](std::size_t stripTaskIndex) noexcept {
        const std::size_t tileIndex = stripTaskIndex / stripsPerTile;
        const std::size_t stripIndex = stripTaskIndex % stripsPerTile;
        const std::uint32_t beginRow = static_cast<std::uint32_t>((stripIndex * side) / stripsPerTile);
        const std::uint32_t endRow = static_cast<std::uint32_t>(((stripIndex + 1U) * side) / stripsPerTile);
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        const std::size_t edgeOffset = tileIndex * layout.internalEdgesPerTile;
        advanceTileRowStripBreakingFoam(
            std::span<const simulation::surfaceFlow::SurfaceFlowCellState>(coupledState.cells.data() + cellOffset,
                                                                           layout.cellsPerTile),
            std::span<const double>(coupledState.edgeUnitDischargesSquareMetersPerSecond.data() + edgeOffset,
                                    layout.internalEdgesPerTile),
            std::span<const float>(coupledBreakingFoamScratch.data() + cellOffset, layout.cellsPerTile),
            std::span<float>(coupledBreakingFoamInOut.data() + cellOffset, layout.cellsPerTile), side,
            coupledTiles[tileIndex]->cellSpacingMeters, substepSeconds, beginRow, endRow, &borderDischarges[tileIndex],
            &borderFoam[tileIndex]);
    };
    if (workQueue == nullptr || totalStrips <= 1U) {
        for (std::size_t stripTaskIndex = 0U; stripTaskIndex < totalStrips; ++stripTaskIndex) {
            runStrip(stripTaskIndex);
        }
    } else {
        workQueue->runBatch(totalStrips, runStrip);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
