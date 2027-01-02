#include "surface-flow-patch/fn/AdvanceCoupledSeamMomentum.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {
namespace {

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

} // namespace

void fillTileBorderDischargeViews(const CoupledSurfaceFlowDomainLayout& layout, std::size_t tileCount,
                                  std::span<const double> readDischarges,
                                  std::span<TileFourBorderDischarges> tileBordersOut) noexcept {
    const std::size_t count = std::min(tileCount, tileBordersOut.size());
    std::fill_n(tileBordersOut.begin(), count, TileFourBorderDischarges{});
    const auto assignSide = [](TileFourBorderDischarges& target, TileBorderSide side,
                               TileBorderDischargeView view) noexcept {
        (side == TileBorderSide::West    ? target.west
         : side == TileBorderSide::East  ? target.east
         : side == TileBorderSide::North ? target.north
                                         : target.south) = view;
    };
    for (const auto& binding : layout.seamBindings) {
        if (binding.firstTileIndex >= count || binding.secondTileIndex >= count) {
            continue;
        }
        const double* seamPointer = readDischarges.data() + binding.edgeOffset;
        const auto edgeCount = static_cast<std::uint32_t>(binding.edgeCount);
        const double* firstInternalPointer =
            readDischarges.data() + binding.firstTileIndex * layout.internalEdgesPerTile;
        const double* secondInternalPointer =
            readDischarges.data() + binding.secondTileIndex * layout.internalEdgesPerTile;
        assignSide(tileBordersOut[binding.firstTileIndex], binding.descriptor.firstTileBorderSide,
                   TileBorderDischargeView{
                       .discharges = seamPointer,
                       .edgeCount = edgeCount,
                       .axisSign = tileBorderSeamAxisAlignmentSign(binding.descriptor.firstTileBorderSide, true),
                       .reverseSlotOrder = false,
                       .neighborInternalDischarges = secondInternalPointer,
                       .neighborBorderSide = binding.descriptor.secondTileBorderSide,
                       .neighborGridSideCells = layout.gridSideCells,
                       .reverseTangentialSlotOrder = binding.descriptor.reverseSecondTileSlotOrder,
                   });
        assignSide(tileBordersOut[binding.secondTileIndex], binding.descriptor.secondTileBorderSide,
                   TileBorderDischargeView{
                       .discharges = seamPointer,
                       .edgeCount = edgeCount,
                       .axisSign = tileBorderSeamAxisAlignmentSign(binding.descriptor.secondTileBorderSide, false),
                       .reverseSlotOrder = binding.descriptor.reverseSecondTileSlotOrder,
                       .neighborInternalDischarges = firstInternalPointer,
                       .neighborBorderSide = binding.descriptor.firstTileBorderSide,
                       .neighborGridSideCells = layout.gridSideCells,
                       .reverseTangentialSlotOrder = binding.descriptor.reverseSecondTileSlotOrder,
                   });
    }
}

std::vector<TileFourBorderDischarges> buildTileBorderDischargeViews(const CoupledSurfaceFlowDomainLayout& layout,
                                                                    std::size_t tileCount,
                                                                    std::span<const double> readDischarges) {
    std::vector<TileFourBorderDischarges> tileBorders(tileCount);
    fillTileBorderDischargeViews(layout, tileCount, readDischarges, tileBorders);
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
        const double firstNormalSign = tileBorderSeamAxisAlignmentSign(binding.descriptor.firstTileBorderSide, true);
        const double secondNormalSign = tileBorderSeamAxisAlignmentSign(binding.descriptor.secondTileBorderSide, false);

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

} // namespace derivean::engine::surfaceFlowPatch
