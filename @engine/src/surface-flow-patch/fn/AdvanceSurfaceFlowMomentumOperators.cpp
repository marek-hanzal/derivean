#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/SampleCenteredOrthogonalDischarge.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] double evaluateUpwindDifference(double centerValue, double courantNumber, bool hasBackward,
                                              double backwardValue, bool hasForward, double forwardValue) noexcept {
    if (courantNumber > 0.0 && hasBackward) {
        return courantNumber * (centerValue - backwardValue);
    }
    if (courantNumber < 0.0 && hasForward) {
        return courantNumber * (forwardValue - centerValue);
    }
    return 0.0;
}

} // namespace

void advanceTileRowStripMomentumOperators(std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells,
                                          std::span<const glm::dvec3> cellDirectionsUnit,
                                          std::span<const simulation::surfaceFlow::SurfaceFlowEdge> tileInternalEdges,
                                          std::span<const double> readInternalDischarges,
                                          std::span<double> writeInternalDischarges,
                                          const TileFourBorderDischarges& borderDischarges, std::uint32_t gridSideCells,
                                          std::uint32_t beginRow, std::uint32_t endRow, bool applyCoriolis,
                                          double planetSpinAngularVelocityRadiansPerSecond, double substepSeconds,
                                          bool runCoriolisPhase,
                                          const TileCoriolisRotationCache* coriolisCache) noexcept {
    const std::uint32_t side = gridSideCells;
    const std::uint32_t clampedEndRow = std::min(endRow, side);
    if (runCoriolisPhase) {
        if (applyCoriolis) {
            advanceTileRowStripCoriolisRotation(
                tileCells, cellDirectionsUnit, readInternalDischarges, writeInternalDischarges, borderDischarges, side,
                beginRow, clampedEndRow, planetSpinAngularVelocityRadiansPerSecond, substepSeconds, coriolisCache);
        }
        return;
    }

    constexpr double maximumCourant = defaultLocalFlowAdvectionMaximumCourantNumber;
    for (std::uint32_t row = beginRow; row < clampedEndRow; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
            if (column + 1U < side) {
                const std::size_t edgeIndex = horizontalInternalEdgeIndex(row, column, side);
                const double wetDepth =
                    computePairCellsWetDepthMetersInline(tileCells[cellIndex], tileCells[cellIndex + 1U]);
                if (wetDepth > 0.0) {
                    const double spacing = std::max(tileInternalEdges[edgeIndex].centerDistanceMeters, 1.0e-3);
                    const double eastDischarge = readInternalDischarges[edgeIndex];
                    const double southDischarge = sampleCenteredOrthogonalDischarge(
                        true, row, column, side, readInternalDischarges, borderDischarges);
                    const double courantEast = std::clamp((eastDischarge / wetDepth) * substepSeconds / spacing,
                                                          -maximumCourant, maximumCourant);
                    const double courantSouth = std::clamp((southDischarge / wetDepth) * substepSeconds / spacing,
                                                           -maximumCourant, maximumCourant);
                    const bool hasWest = (column > 0U) || borderDischarges.west.valid();
                    const double westNeighbor =
                        column > 0U ? readInternalDischarges[horizontalInternalEdgeIndex(row, column - 1U, side)]
                                    : borderDischarges.west.readAxisAlignedDischarge(row);
                    const bool hasEast = (column + 2U < side) || borderDischarges.east.valid();
                    const double eastNeighbor =
                        column + 2U < side ? readInternalDischarges[horizontalInternalEdgeIndex(row, column + 1U, side)]
                                           : borderDischarges.east.readAxisAlignedDischarge(row);
                    const bool hasNorth = (row > 0U) || borderDischarges.north.hasTangentialHalo();
                    const double northNeighbor =
                        row > 0U ? readInternalDischarges[horizontalInternalEdgeIndex(row - 1U, column, side)]
                                 : borderDischarges.north.readTangentialEdgeDischarge(column);
                    const bool hasSouth = (row + 1U < side) || borderDischarges.south.hasTangentialHalo();
                    const double southNeighbor =
                        row + 1U < side ? readInternalDischarges[horizontalInternalEdgeIndex(row + 1U, column, side)]
                                        : borderDischarges.south.readTangentialEdgeDischarge(column);
                    writeInternalDischarges[edgeIndex] =
                        eastDischarge -
                        evaluateUpwindDifference(eastDischarge, courantEast, hasWest, westNeighbor, hasEast,
                                                 eastNeighbor) -
                        evaluateUpwindDifference(eastDischarge, courantSouth, hasNorth, northNeighbor, hasSouth,
                                                 southNeighbor);
                }
            }
            if (row + 1U < side) {
                const std::size_t edgeIndex = verticalInternalEdgeIndex(row, column, side);
                const double wetDepth =
                    computePairCellsWetDepthMetersInline(tileCells[cellIndex], tileCells[cellIndex + side]);
                if (wetDepth > 0.0) {
                    const double spacing = std::max(tileInternalEdges[edgeIndex].centerDistanceMeters, 1.0e-3);
                    const double southDischarge = readInternalDischarges[edgeIndex];
                    const double eastDischarge = sampleCenteredOrthogonalDischarge(
                        false, row, column, side, readInternalDischarges, borderDischarges);
                    const double courantSouth = std::clamp((southDischarge / wetDepth) * substepSeconds / spacing,
                                                           -maximumCourant, maximumCourant);
                    const double courantEast = std::clamp((eastDischarge / wetDepth) * substepSeconds / spacing,
                                                          -maximumCourant, maximumCourant);
                    const bool hasNorth = (row > 0U) || borderDischarges.north.valid();
                    const double northNeighbor =
                        row > 0U ? readInternalDischarges[verticalInternalEdgeIndex(row - 1U, column, side)]
                                 : borderDischarges.north.readAxisAlignedDischarge(column);
                    const bool hasSouth = (row + 2U < side) || borderDischarges.south.valid();
                    const double southNeighbor =
                        row + 2U < side ? readInternalDischarges[verticalInternalEdgeIndex(row + 1U, column, side)]
                                        : borderDischarges.south.readAxisAlignedDischarge(column);
                    const bool hasWest = (column > 0U) || borderDischarges.west.hasTangentialHalo();
                    const double westNeighbor =
                        column > 0U ? readInternalDischarges[verticalInternalEdgeIndex(row, column - 1U, side)]
                                    : borderDischarges.west.readTangentialEdgeDischarge(row);
                    const bool hasEast = (column + 1U < side) || borderDischarges.east.hasTangentialHalo();
                    const double eastNeighbor =
                        column + 1U < side ? readInternalDischarges[verticalInternalEdgeIndex(row, column + 1U, side)]
                                           : borderDischarges.east.readTangentialEdgeDischarge(row);
                    writeInternalDischarges[edgeIndex] =
                        southDischarge -
                        evaluateUpwindDifference(southDischarge, courantSouth, hasNorth, northNeighbor, hasSouth,
                                                 southNeighbor) -
                        evaluateUpwindDifference(southDischarge, courantEast, hasWest, westNeighbor, hasEast,
                                                 eastNeighbor);
                }
            }
        }
    }
}

void advanceTileSliceMomentumOperators(std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells,
                                       std::span<const glm::dvec3> cellDirectionsUnit,
                                       std::span<const simulation::surfaceFlow::SurfaceFlowEdge> tileInternalEdges,
                                       std::span<const double> readInternalDischarges,
                                       std::span<double> writeInternalDischarges,
                                       const TileFourBorderDischarges& borderDischarges, std::uint32_t gridSideCells,
                                       bool applyCoriolis, double planetSpinAngularVelocityRadiansPerSecond,
                                       double substepSeconds, bool runCoriolisPhase,
                                       const TileCoriolisRotationCache* coriolisCache) noexcept {
    advanceTileRowStripMomentumOperators(tileCells, cellDirectionsUnit, tileInternalEdges, readInternalDischarges,
                                         writeInternalDischarges, borderDischarges, gridSideCells, 0U, gridSideCells,
                                         applyCoriolis, planetSpinAngularVelocityRadiansPerSecond, substepSeconds,
                                         runCoriolisPhase, coriolisCache);
}

void advancePatchMomentumPreStep(LocalSurfaceFlowPatch& patch, const LocalAstronomicalTidalForcing& forcing,
                                 double substepSeconds, std::vector<double>& scratchDischarges) {
    if (!patch.sharedGraph || !(substepSeconds > 0.0) || patch.gridSideCells < 2U) {
        return;
    }
    auto& discharges = patch.state.edgeUnitDischargesSquareMetersPerSecond;
    const bool anyNonzeroDischarge = std::ranges::any_of(discharges, [](double value) noexcept {
        return value != 0.0;
    });
    if (!anyNonzeroDischarge) {
        return;
    }

    const bool applyCoriolis = patch.enableAstronomicalForcing &&
                               std::abs(forcing.planetSpinAngularVelocityRadiansPerSecond) > 0.0 &&
                               patch.cellDirectionsUnit.size() == patch.state.cells.size();
    const TileFourBorderDischarges noBorders{};
    if (applyCoriolis) {
        ensureTileCoriolisRotationCache(patch.cellDirectionsUnit, patch.gridSideCells, discharges.size(),
                                        forcing.planetSpinAngularVelocityRadiansPerSecond, substepSeconds,
                                        patch.coriolisRotationCache);
        scratchDischarges = discharges;
        advanceTileSliceMomentumOperators(patch.state.cells, patch.cellDirectionsUnit, patch.sharedGraph->edges,
                                          scratchDischarges, discharges, noBorders, patch.gridSideCells, true,
                                          forcing.planetSpinAngularVelocityRadiansPerSecond, substepSeconds, true,
                                          &patch.coriolisRotationCache);
    }
    scratchDischarges = discharges;
    advanceTileSliceMomentumOperators(patch.state.cells, patch.cellDirectionsUnit, patch.sharedGraph->edges,
                                      scratchDischarges, discharges, noBorders, patch.gridSideCells, false, 0.0,
                                      substepSeconds, false);
}

} // namespace derivean::engine::surfaceFlowPatch
