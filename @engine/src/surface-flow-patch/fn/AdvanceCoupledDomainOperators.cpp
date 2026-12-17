// Cohesive coupled-domain momentum pre-step dispatcher (~280 lines): ensures per-tile Coriolis caches,
// dispatches 4 row strips per tile across WorkQueue, and advances cross-tile seam edges deterministically.
#include "surface-flow-patch/fn/AdvanceCoupledDomainOperators.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] double borderAxisAlignmentSign(TileBorderSide borderSide, bool isFirstTileSide) noexcept {
    const bool alignsPositive = isFirstTileSide
                                    ? (borderSide == TileBorderSide::East || borderSide == TileBorderSide::South)
                                    : (borderSide == TileBorderSide::West || borderSide == TileBorderSide::North);
    return alignsPositive ? 1.0 : -1.0;
}

[[nodiscard]] std::size_t adjacentNormalInternalEdgeIndex(TileBorderSide borderSide, std::uint32_t row,
                                                          std::uint32_t column, std::uint32_t side) noexcept {
    if (borderSide == TileBorderSide::West || borderSide == TileBorderSide::East) {
        return horizontalInternalEdgeIndex(row, borderSide == TileBorderSide::West ? 0U : side - 2U, side);
    }
    return verticalInternalEdgeIndex(borderSide == TileBorderSide::North ? 0U : side - 2U, column, side);
}

[[nodiscard]] double sampleRightHandTangentialDischarge(TileBorderSide borderSide, bool isFirstTileSide,
                                                        std::uint32_t row, std::uint32_t column, std::uint32_t side,
                                                        std::span<const double> tileDischarges,
                                                        int& countOut) noexcept {
    const bool borderIsVertical = (borderSide == TileBorderSide::West || borderSide == TileBorderSide::East);
    const double rightSign = borderIsVertical
                                 ? (((borderSide == TileBorderSide::East) == isFirstTileSide) ? 1.0 : -1.0)
                                 : (((borderSide == TileBorderSide::North) == isFirstTileSide) ? 1.0 : -1.0);
    double sum = 0.0;
    int count = 0;
    const std::uint32_t alongIndex = borderIsVertical ? row : column;
    if (alongIndex > 0U) {
        sum += rightSign * tileDischarges[borderIsVertical ? verticalInternalEdgeIndex(row - 1U, column, side)
                                                           : horizontalInternalEdgeIndex(row, column - 1U, side)];
        ++count;
    }
    if (alongIndex + 1U < side) {
        sum += rightSign * tileDischarges[borderIsVertical ? verticalInternalEdgeIndex(row, column, side)
                                                           : horizontalInternalEdgeIndex(row, column, side)];
        ++count;
    }
    countOut = count;
    return sum;
}

[[nodiscard]] std::vector<TileFourBorderDischarges> buildTileBorderDischargeViews(
    const CoupledSurfaceFlowDomainLayout& layout, std::size_t tileCount, std::span<const double> readDischarges) {
    std::vector<TileFourBorderDischarges> tileBorders(tileCount);
    const auto assignSide = [](TileFourBorderDischarges& target, TileBorderSide side,
                               TileBorderDischargeView view) noexcept {
        (side == TileBorderSide::West    ? target.west
         : side == TileBorderSide::East  ? target.east
         : side == TileBorderSide::North ? target.north
                                         : target.south) = view;
    };
    for (const auto& binding : layout.seamBindings) {
        const double* seamPointer = readDischarges.data() + binding.edgeOffset;
        const auto edgeCount = static_cast<std::uint32_t>(binding.edgeCount);
        const double* firstInternalPointer =
            readDischarges.data() + binding.firstTileIndex * layout.internalEdgesPerTile;
        const double* secondInternalPointer =
            readDischarges.data() + binding.secondTileIndex * layout.internalEdgesPerTile;
        assignSide(tileBorders[binding.firstTileIndex], binding.descriptor.firstTileBorderSide,
                   TileBorderDischargeView{
                       .discharges = seamPointer,
                       .edgeCount = edgeCount,
                       .axisSign = borderAxisAlignmentSign(binding.descriptor.firstTileBorderSide, true),
                       .reverseSlotOrder = false,
                       .neighborInternalDischarges = secondInternalPointer,
                       .neighborBorderSide = binding.descriptor.secondTileBorderSide,
                       .neighborGridSideCells = layout.gridSideCells,
                       .reverseTangentialSlotOrder = binding.descriptor.reverseSecondTileSlotOrder,
                   });
        assignSide(tileBorders[binding.secondTileIndex], binding.descriptor.secondTileBorderSide,
                   TileBorderDischargeView{
                       .discharges = seamPointer,
                       .edgeCount = edgeCount,
                       .axisSign = borderAxisAlignmentSign(binding.descriptor.secondTileBorderSide, false),
                       .reverseSlotOrder = binding.descriptor.reverseSecondTileSlotOrder,
                       .neighborInternalDischarges = firstInternalPointer,
                       .neighborBorderSide = binding.descriptor.firstTileBorderSide,
                       .neighborGridSideCells = layout.gridSideCells,
                       .reverseTangentialSlotOrder = binding.descriptor.reverseSecondTileSlotOrder,
                   });
    }
    return tileBorders;
}

void advanceSeamEdgeMomentum(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                             const CoupledSurfaceFlowDomainLayout& layout,
                             const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
                             const simulation::surfaceFlow::SurfaceFlowState& coupledState,
                             std::span<const double> readDischarges, std::span<double> writeDischarges,
                             bool applyCoriolis, double spinAngularVelocity, double substepSeconds,
                             bool runCoriolisPhase) noexcept {
    const std::uint32_t side = layout.gridSideCells;
    constexpr double maximumCourant = defaultLocalFlowAdvectionMaximumCourantNumber;
    for (const auto& binding : layout.seamBindings) {
        const auto& firstTile = *coupledTiles[binding.firstTileIndex];
        const auto& secondTile = *coupledTiles[binding.secondTileIndex];
        const std::size_t firstEdgeOffset = binding.firstTileIndex * layout.internalEdgesPerTile;
        const std::size_t secondEdgeOffset = binding.secondTileIndex * layout.internalEdgesPerTile;
        const std::span<const double> firstInternal(readDischarges.data() + firstEdgeOffset,
                                                    layout.internalEdgesPerTile);
        const std::span<const double> secondInternal(readDischarges.data() + secondEdgeOffset,
                                                     layout.internalEdgesPerTile);
        const double firstNormalSign = borderAxisAlignmentSign(binding.descriptor.firstTileBorderSide, true);
        const double secondNormalSign = borderAxisAlignmentSign(binding.descriptor.secondTileBorderSide, false);

        for (std::uint32_t slot = 0U; slot < side; ++slot) {
            const std::size_t edgeIndex = binding.edgeOffset + slot;
            const auto& edge = coupledGraph.edges[edgeIndex];
            const double wetDepth = computePairCellsWetDepthMeters(coupledState.cells[edge.firstCellIndex],
                                                                   coupledState.cells[edge.secondCellIndex]);
            if (!(wetDepth > 0.0)) {
                continue;
            }
            const std::uint32_t secondSlot = binding.descriptor.reverseSecondTileSlotOrder ? (side - 1U - slot) : slot;
            std::uint32_t firstRow = 0U;
            std::uint32_t firstColumn = 0U;
            std::uint32_t secondRow = 0U;
            std::uint32_t secondColumn = 0U;
            borderCellRowColumn(binding.descriptor.firstTileBorderSide, slot, side, firstRow, firstColumn);
            borderCellRowColumn(binding.descriptor.secondTileBorderSide, secondSlot, side, secondRow, secondColumn);

            int firstTangentCount = 0;
            int secondTangentCount = 0;
            const double tangentSum =
                sampleRightHandTangentialDischarge(binding.descriptor.firstTileBorderSide, true, firstRow, firstColumn,
                                                   side, firstInternal, firstTangentCount) +
                sampleRightHandTangentialDischarge(binding.descriptor.secondTileBorderSide, false, secondRow,
                                                   secondColumn, side, secondInternal, secondTangentCount);
            const int totalTangentCount = firstTangentCount + secondTangentCount;
            const double rightHandDischarge =
                totalTangentCount > 0 ? (tangentSum / static_cast<double>(totalTangentCount)) : 0.0;
            const double seamDischarge = readDischarges[edgeIndex];

            if (runCoriolisPhase) {
                if (!applyCoriolis) {
                    continue;
                }
                const std::size_t firstLocal = static_cast<std::size_t>(firstRow) * side + firstColumn;
                const std::size_t secondLocal = static_cast<std::size_t>(secondRow) * side + secondColumn;
                const double latitudeSine =
                    0.5 * (firstTile.cellDirectionsUnit[firstLocal].y + secondTile.cellDirectionsUnit[secondLocal].y);
                const double angle = 2.0 * spinAngularVelocity * latitudeSine * substepSeconds;
                writeDischarges[edgeIndex] = std::cos(angle) * seamDischarge - std::sin(angle) * rightHandDischarge;
                continue;
            }

            const double spacing = std::max(edge.centerDistanceMeters, 1.0e-3);
            const double courantNormal =
                std::clamp((seamDischarge / wetDepth) * substepSeconds / spacing, -maximumCourant, maximumCourant);
            const double backwardDischarge =
                firstNormalSign * firstInternal[adjacentNormalInternalEdgeIndex(binding.descriptor.firstTileBorderSide,
                                                                                firstRow, firstColumn, side)];
            const double forwardDischarge =
                secondNormalSign * secondInternal[adjacentNormalInternalEdgeIndex(
                                       binding.descriptor.secondTileBorderSide, secondRow, secondColumn, side)];
            double advectionDelta = 0.0;
            if (courantNormal > 0.0) {
                advectionDelta += courantNormal * (seamDischarge - backwardDischarge);
            } else if (courantNormal < 0.0) {
                advectionDelta += courantNormal * (forwardDischarge - seamDischarge);
            }
            const double courantAlong =
                std::clamp((rightHandDischarge / wetDepth) * substepSeconds / spacing, -maximumCourant, maximumCourant);
            const double alongDirectionSign = (binding.descriptor.firstTileBorderSide == TileBorderSide::East ||
                                               binding.descriptor.firstTileBorderSide == TileBorderSide::North)
                                                  ? 1.0
                                                  : -1.0;
            const double signedAlongCourant = alongDirectionSign * courantAlong;
            if (signedAlongCourant > 0.0 && slot > 0U) {
                advectionDelta += signedAlongCourant * (seamDischarge - readDischarges[edgeIndex - 1U]);
            } else if (signedAlongCourant < 0.0 && slot + 1U < side) {
                advectionDelta += signedAlongCourant * (readDischarges[edgeIndex + 1U] - seamDischarge);
            }
            writeDischarges[edgeIndex] = seamDischarge - advectionDelta;
        }
    }
}

} // namespace

void advanceCoupledDomainMomentumPreStep(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                         const CoupledSurfaceFlowDomainLayout& layout,
                                         const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
                                         simulation::surfaceFlow::SurfaceFlowState& coupledState,
                                         const LocalAstronomicalTidalForcing& forcing, double substepSeconds,
                                         std::vector<double>& scratchDischarges, core::WorkQueue* workQueue) {
    if (coupledTiles.empty() || !(substepSeconds > 0.0) || layout.gridSideCells < 2U) {
        return;
    }
    auto& discharges = coupledState.edgeUnitDischargesSquareMetersPerSecond;
    const bool anyNonzeroDischarge = std::ranges::any_of(discharges, [](double value) noexcept {
        return value != 0.0;
    });
    if (!anyNonzeroDischarge) {
        return;
    }

    const std::size_t tileCount = coupledTiles.size();
    const std::uint32_t side = layout.gridSideCells;
    const bool applyCoriolis = coupledTiles.front()->enableAstronomicalForcing &&
                               std::abs(forcing.planetSpinAngularVelocityRadiansPerSecond) > 0.0;
    constexpr std::size_t momentumStripsPerTile = 4U;
    const std::size_t stripsPerTile = side >= momentumStripsPerTile ? momentumStripsPerTile : 1U;
    const std::size_t totalStrips = tileCount * stripsPerTile;

    if (applyCoriolis) {
        bool anyCacheNeedsRebuild = false;
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            const auto& tile = *coupledTiles[tileIndex];
            if (!tile.enableAstronomicalForcing) {
                continue;
            }
            const auto& cache = tile.coriolisRotationCache;
            if (cache.gridSideCells != side ||
                cache.spinAngularVelocityRadiansPerSecond != forcing.planetSpinAngularVelocityRadiansPerSecond ||
                cache.substepSeconds != substepSeconds ||
                cache.edgeCosineFactors.size() != layout.internalEdgesPerTile ||
                cache.edgeSineFactors.size() != layout.internalEdgesPerTile) {
                anyCacheNeedsRebuild = true;
                break;
            }
        }
        if (anyCacheNeedsRebuild) {
            const auto buildCacheForTile = [&](std::size_t tileIndex) {
                auto& tile = *coupledTiles[tileIndex];
                if (!tile.enableAstronomicalForcing) {
                    return;
                }
                ensureTileCoriolisRotationCache(tile.cellDirectionsUnit, side, layout.internalEdgesPerTile,
                                                forcing.planetSpinAngularVelocityRadiansPerSecond, substepSeconds,
                                                tile.coriolisRotationCache);
            };
            if (workQueue == nullptr || tileCount <= 1U) {
                for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
                    buildCacheForTile(tileIndex);
                }
            } else {
                workQueue->runBatch(tileCount, buildCacheForTile);
            }
        }
    }

    const auto runPhase = [&](bool coriolisPhase) {
        scratchDischarges.assign(discharges.begin(), discharges.end());
        const auto tileBorders = buildTileBorderDischargeViews(layout, tileCount, scratchDischarges);
        const auto runStrip = [&](std::size_t stripTaskIndex) noexcept {
            const std::size_t tileIndex = stripTaskIndex / stripsPerTile;
            const std::size_t stripIndex = stripTaskIndex % stripsPerTile;
            const std::uint32_t beginRow = static_cast<std::uint32_t>((stripIndex * side) / stripsPerTile);
            const std::uint32_t endRow = static_cast<std::uint32_t>(((stripIndex + 1U) * side) / stripsPerTile);
            const auto& tile = *coupledTiles[tileIndex];
            const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
            const std::size_t edgeOffset = tileIndex * layout.internalEdgesPerTile;
            advanceTileRowStripMomentumOperators(
                std::span<const simulation::surfaceFlow::SurfaceFlowCellState>(coupledState.cells.data() + cellOffset,
                                                                               layout.cellsPerTile),
                tile.cellDirectionsUnit, tile.sharedGraph->edges,
                std::span<const double>(scratchDischarges.data() + edgeOffset, layout.internalEdgesPerTile),
                std::span<double>(discharges.data() + edgeOffset, layout.internalEdgesPerTile), tileBorders[tileIndex],
                side, beginRow, endRow, applyCoriolis && tile.enableAstronomicalForcing,
                forcing.planetSpinAngularVelocityRadiansPerSecond, substepSeconds, coriolisPhase,
                coriolisPhase ? &tile.coriolisRotationCache : nullptr);
        };
        if (workQueue == nullptr || totalStrips <= 1U) {
            for (std::size_t stripTaskIndex = 0U; stripTaskIndex < totalStrips; ++stripTaskIndex) {
                runStrip(stripTaskIndex);
            }
        } else {
            workQueue->runBatch(totalStrips, runStrip);
        }
        advanceSeamEdgeMomentum(coupledTiles, layout, coupledGraph, coupledState, scratchDischarges, discharges,
                                applyCoriolis, forcing.planetSpinAngularVelocityRadiansPerSecond, substepSeconds,
                                coriolisPhase);
    };

    if (applyCoriolis) {
        runPhase(true);
    }
    runPhase(false);
}

} // namespace derivean::engine::surfaceFlowPatch
