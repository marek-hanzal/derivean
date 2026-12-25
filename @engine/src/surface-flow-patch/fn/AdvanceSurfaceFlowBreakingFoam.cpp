#include "surface-flow-patch/fn/AdvanceSurfaceFlowBreakingFoam.hpp"

#include "math/fn/Smoothstep.hpp"
#include "surface-flow-patch/fn/ReconstructSurfaceFlowVelocity.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {
namespace {

struct CardinalBreakingNeighborSample {
    bool wetForSlope = false;
    double elevationMeters = 0.0;
    double foamFraction = 0.0;
};

[[nodiscard]] double computeAxisCardinalSurfaceSlope(const CardinalBreakingNeighborSample& negativeNeighbor,
                                                     const CardinalBreakingNeighborSample& positiveNeighbor,
                                                     double centerElevationMeters,
                                                     double inverseSpacingPerMeter) noexcept {
    if (negativeNeighbor.wetForSlope && positiveNeighbor.wetForSlope) {
        return 0.5 * std::abs(positiveNeighbor.elevationMeters - negativeNeighbor.elevationMeters) *
               inverseSpacingPerMeter;
    }
    if (negativeNeighbor.wetForSlope) {
        return std::abs(centerElevationMeters - negativeNeighbor.elevationMeters) * inverseSpacingPerMeter;
    }
    if (positiveNeighbor.wetForSlope) {
        return std::abs(positiveNeighbor.elevationMeters - centerElevationMeters) * inverseSpacingPerMeter;
    }
    return 0.0;
}

[[nodiscard]] std::size_t resolveBorderNeighborCellIndex(const TileBorderBreakingFoamView& borderView,
                                                         std::uint32_t slot) noexcept {
    const std::uint32_t mappedSlot =
        borderView.reverseSlotOrder ? (borderView.neighborGridSideCells - 1U - slot) : slot;
    std::uint32_t neighborRow = 0U, neighborColumn = 0U;
    borderCellRowColumn(borderView.neighborBorderSide, mappedSlot, borderView.neighborGridSideCells, neighborRow,
                        neighborColumn);
    return static_cast<std::size_t>(neighborRow) * borderView.neighborGridSideCells + neighborColumn;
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
                                            const TileBorderBreakingFoamView* borderView,
                                            std::uint32_t borderSlot) noexcept -> CardinalBreakingNeighborSample {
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
            return {};
        }
        CardinalBreakingNeighborSample sample{};
        if (neighborCell->mobileDepthMeters > breakingFoamWetSlopeNeighborDepthMeters) {
            sample.wetForSlope = true;
            sample.elevationMeters = neighborCell->bedElevationMeters + neighborCell->mobileDepthMeters;
        }
        if (neighborCell->mobileDepthMeters > breakingFoamMinimumActiveDepthMeters) {
            sample.foamFraction = std::clamp(static_cast<double>(rawFoam), 0.0, 1.0);
        }
        return sample;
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
            const CardinalBreakingNeighborSample westSample = sampleCardinalNeighbor(
                column > 0U, cellIndex - 1U, borderFoam != nullptr ? &borderFoam->west : nullptr, row);
            const CardinalBreakingNeighborSample eastSample = sampleCardinalNeighbor(
                column + 1U < side, cellIndex + 1U, borderFoam != nullptr ? &borderFoam->east : nullptr, row);
            const CardinalBreakingNeighborSample northSample = sampleCardinalNeighbor(
                row > 0U, cellIndex - side, borderFoam != nullptr ? &borderFoam->north : nullptr, column);
            const CardinalBreakingNeighborSample southSample = sampleCardinalNeighbor(
                row + 1U < side, cellIndex + side, borderFoam != nullptr ? &borderFoam->south : nullptr, column);

            // 1. Miche (1944) / Banner et al. (2000) wet-only central-difference steepness breaking onset
            //    (0.22..0.44 shallow surf, 0.32..0.52 deep ocean so gentle non-breaking shallow swells stay foam-free).
            const double eastAxisSlope =
                computeAxisCardinalSurfaceSlope(westSample, eastSample, centerElevationMeters, inverseSpacingPerMeter);
            const double southAxisSlope = computeAxisCardinalSurfaceSlope(
                northSample, southSample, centerElevationMeters, inverseSpacingPerMeter);
            const double slopeMagnitude = std::hypot(eastAxisSlope, southAxisSlope);
            const double shallowFactor = 1.0 - simulation::math::evaluateSmoothStep(0.40, 3.5, depthMeters);
            const double onsetSlope = 0.32 - 0.10 * shallowFactor;
            const double fullFoamSlope = 0.52 - 0.08 * shallowFactor;
            const double steepnessGeneration =
                simulation::math::evaluateSmoothStep(onsetSlope, fullFoamSlope, slopeMagnitude);

            // 2. Stoker (1957) / Peregrine (1983) depth-aware hydraulic bore & plunging flux convergence
            //    (0.18..0.36 shallow surf, 0.28..0.50 deep water).
            const ReconstructedCellVelocityAndConvergence velocitySample = reconstructCellCenterVelocityAndConvergence(
                depthMeters, cell.gravityMetersPerSecondSquared, tileInternalDischarges, side, safeSpacingMeters, row,
                column, borderDischarges);
            const double safeGravity = std::max(cell.gravityMetersPerSecondSquared, 1.0e-3);
            const double normalizedConvergence = std::max(0.0, velocitySample.fluxConvergenceMetersPerSecond) /
                                                 std::sqrt(safeGravity * std::max(depthMeters, 0.05));
            const double convergenceOnset = 0.28 - 0.10 * shallowFactor;
            const double convergenceFull = 0.50 - 0.14 * shallowFactor;
            const double convergenceGeneration =
                simulation::math::evaluateSmoothStep(convergenceOnset, convergenceFull, normalizedConvergence);

            // 3. Shallow aerated swash Froude bore generation.
            const double velocityEast = static_cast<double>(velocitySample.velocityEastMetersPerSecond);
            const double velocitySouth = static_cast<double>(velocitySample.velocitySouthMetersPerSecond);
            const double speedMetersPerSecond = std::hypot(velocityEast, velocitySouth);
            const double froudeNumber =
                speedMetersPerSecond /
                std::sqrt(safeGravity * std::max(depthMeters, velocityRegularizationDepthMeters));
            const double swashGeneration = simulation::math::evaluateSmoothStep(0.58, 1.05, froudeNumber) *
                                           simulation::math::evaluateSmoothStep(0.50, 1.30, speedMetersPerSecond) *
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
            const double upwindEastFoam = courantEast >= 0.0 ? westSample.foamFraction : eastSample.foamFraction;
            const double upwindSouthFoam = courantSouth >= 0.0 ? northSample.foamFraction : southSample.foamFraction;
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

} // namespace derivean::engine::surfaceFlowPatch
