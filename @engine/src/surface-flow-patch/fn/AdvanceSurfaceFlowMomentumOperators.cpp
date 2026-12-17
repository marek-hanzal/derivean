// Cohesive single-tile Arakawa C-grid momentum pre-step operators (~330 lines): cached per-edge Coriolis
// rotation, Courant-bounded upwind momentum advection, and row-strip dispatch helpers.
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] double sampleCenteredOrthogonalDischarge(bool horizontalEdge, std::uint32_t row, std::uint32_t column,
                                                       std::uint32_t side, std::span<const double> discharges,
                                                       const TileFourBorderDischarges& borders) noexcept {
    double sum = 0.0;
    int count = 0;
    if (horizontalEdge) {
        if (row > 0U) {
            sum += discharges[verticalInternalEdgeIndex(row - 1U, column, side)] +
                   discharges[verticalInternalEdgeIndex(row - 1U, column + 1U, side)];
            count += 2;
        } else if (borders.north.valid()) {
            sum += borders.north.readAxisAlignedDischarge(column) + borders.north.readAxisAlignedDischarge(column + 1U);
            count += 2;
        }
        if (row + 1U < side) {
            sum += discharges[verticalInternalEdgeIndex(row, column, side)] +
                   discharges[verticalInternalEdgeIndex(row, column + 1U, side)];
            count += 2;
        } else if (borders.south.valid()) {
            sum += borders.south.readAxisAlignedDischarge(column) + borders.south.readAxisAlignedDischarge(column + 1U);
            count += 2;
        }
    } else {
        if (column > 0U) {
            sum += discharges[horizontalInternalEdgeIndex(row, column - 1U, side)] +
                   discharges[horizontalInternalEdgeIndex(row + 1U, column - 1U, side)];
            count += 2;
        } else if (borders.west.valid()) {
            sum += borders.west.readAxisAlignedDischarge(row) + borders.west.readAxisAlignedDischarge(row + 1U);
            count += 2;
        }
        if (column + 1U < side) {
            sum += discharges[horizontalInternalEdgeIndex(row, column, side)] +
                   discharges[horizontalInternalEdgeIndex(row + 1U, column, side)];
            count += 2;
        } else if (borders.east.valid()) {
            sum += borders.east.readAxisAlignedDischarge(row) + borders.east.readAxisAlignedDischarge(row + 1U);
            count += 2;
        }
    }
    return count > 0 ? (sum / static_cast<double>(count)) : 0.0;
}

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

double computePairCellsWetDepthMeters(const simulation::surfaceFlow::SurfaceFlowCellState& firstCell,
                                      const simulation::surfaceFlow::SurfaceFlowCellState& secondCell) noexcept {
    if (firstCell.mobileDepthMeters <= simulation::surfaceFlow::defaultWettingThresholdMeters ||
        secondCell.mobileDepthMeters <= simulation::surfaceFlow::defaultWettingThresholdMeters) {
        return 0.0;
    }
    const double sill = std::max(firstCell.bedElevationMeters, secondCell.bedElevationMeters);
    const double highestSurface = std::max(firstCell.bedElevationMeters + firstCell.mobileDepthMeters,
                                           secondCell.bedElevationMeters + secondCell.mobileDepthMeters);
    if (!(highestSurface > sill)) {
        return 0.0;
    }
    return std::min(0.5 * (firstCell.mobileDepthMeters + secondCell.mobileDepthMeters), highestSurface - sill);
}

double computeSurfaceFlowEdgeWetDepth(const LocalSurfaceFlowPatch& patch, std::size_t firstIndex,
                                      std::size_t secondIndex) noexcept {
    return computePairCellsWetDepthMeters(patch.state.cells[firstIndex], patch.state.cells[secondIndex]);
}

void ensureTileCoriolisRotationCache(std::span<const glm::dvec3> cellDirectionsUnit, std::uint32_t gridSideCells,
                                     std::size_t internalEdgeCount, double planetSpinAngularVelocityRadiansPerSecond,
                                     double substepSeconds, TileCoriolisRotationCache& cacheInOut) {
    if (gridSideCells < 2U || cellDirectionsUnit.size() < static_cast<std::size_t>(gridSideCells) * gridSideCells) {
        return;
    }
    if (cacheInOut.gridSideCells == gridSideCells &&
        cacheInOut.spinAngularVelocityRadiansPerSecond == planetSpinAngularVelocityRadiansPerSecond &&
        cacheInOut.substepSeconds == substepSeconds && cacheInOut.edgeCosineFactors.size() == internalEdgeCount &&
        cacheInOut.edgeSineFactors.size() == internalEdgeCount) {
        return;
    }
    cacheInOut.gridSideCells = gridSideCells;
    cacheInOut.spinAngularVelocityRadiansPerSecond = planetSpinAngularVelocityRadiansPerSecond;
    cacheInOut.substepSeconds = substepSeconds;
    cacheInOut.edgeCosineFactors.resize(internalEdgeCount);
    cacheInOut.edgeSineFactors.resize(internalEdgeCount);
    const std::uint32_t side = gridSideCells;
    for (std::uint32_t row = 0U; row < side; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t cellIndex = rowOffset + column;
            if (column + 1U < side) {
                const std::size_t edgeIndex = horizontalInternalEdgeIndex(row, column, side);
                const double latitudeSine =
                    0.5 * (cellDirectionsUnit[cellIndex].y + cellDirectionsUnit[cellIndex + 1U].y);
                const double angle = 2.0 * planetSpinAngularVelocityRadiansPerSecond * latitudeSine * substepSeconds;
                cacheInOut.edgeCosineFactors[edgeIndex] = std::cos(angle);
                cacheInOut.edgeSineFactors[edgeIndex] = std::sin(angle);
            }
            if (row + 1U < side) {
                const std::size_t edgeIndex = verticalInternalEdgeIndex(row, column, side);
                const double latitudeSine =
                    0.5 * (cellDirectionsUnit[cellIndex].y + cellDirectionsUnit[cellIndex + side].y);
                const double angle = 2.0 * planetSpinAngularVelocityRadiansPerSecond * latitudeSine * substepSeconds;
                cacheInOut.edgeCosineFactors[edgeIndex] = std::cos(angle);
                cacheInOut.edgeSineFactors[edgeIndex] = std::sin(angle);
            }
        }
    }
}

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
        if (!applyCoriolis) {
            return;
        }
        const bool useCachedRotationFactors =
            coriolisCache != nullptr && coriolisCache->gridSideCells == side &&
            coriolisCache->spinAngularVelocityRadiansPerSecond == planetSpinAngularVelocityRadiansPerSecond &&
            coriolisCache->substepSeconds == substepSeconds &&
            coriolisCache->edgeCosineFactors.size() == readInternalDischarges.size() &&
            coriolisCache->edgeSineFactors.size() == readInternalDischarges.size();
        for (std::uint32_t row = beginRow; row < clampedEndRow; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                if (column + 1U < side &&
                    computePairCellsWetDepthMeters(tileCells[cellIndex], tileCells[cellIndex + 1U]) > 0.0) {
                    const std::size_t edgeIndex = horizontalInternalEdgeIndex(row, column, side);
                    double cosineFactor = 1.0;
                    double sineFactor = 0.0;
                    if (useCachedRotationFactors) {
                        cosineFactor = coriolisCache->edgeCosineFactors[edgeIndex];
                        sineFactor = coriolisCache->edgeSineFactors[edgeIndex];
                    } else {
                        const double latitudeSine =
                            0.5 * (cellDirectionsUnit[cellIndex].y + cellDirectionsUnit[cellIndex + 1U].y);
                        const double angle =
                            2.0 * planetSpinAngularVelocityRadiansPerSecond * latitudeSine * substepSeconds;
                        cosineFactor = std::cos(angle);
                        sineFactor = std::sin(angle);
                    }
                    const double eastDischarge = readInternalDischarges[edgeIndex];
                    const double southDischarge = sampleCenteredOrthogonalDischarge(
                        true, row, column, side, readInternalDischarges, borderDischarges);
                    writeInternalDischarges[edgeIndex] = cosineFactor * eastDischarge - sineFactor * southDischarge;
                }
                if (row + 1U < side &&
                    computePairCellsWetDepthMeters(tileCells[cellIndex], tileCells[cellIndex + side]) > 0.0) {
                    const std::size_t edgeIndex = verticalInternalEdgeIndex(row, column, side);
                    double cosineFactor = 1.0;
                    double sineFactor = 0.0;
                    if (useCachedRotationFactors) {
                        cosineFactor = coriolisCache->edgeCosineFactors[edgeIndex];
                        sineFactor = coriolisCache->edgeSineFactors[edgeIndex];
                    } else {
                        const double latitudeSine =
                            0.5 * (cellDirectionsUnit[cellIndex].y + cellDirectionsUnit[cellIndex + side].y);
                        const double angle =
                            2.0 * planetSpinAngularVelocityRadiansPerSecond * latitudeSine * substepSeconds;
                        cosineFactor = std::cos(angle);
                        sineFactor = std::sin(angle);
                    }
                    const double southDischarge = readInternalDischarges[edgeIndex];
                    const double eastDischarge = sampleCenteredOrthogonalDischarge(
                        false, row, column, side, readInternalDischarges, borderDischarges);
                    writeInternalDischarges[edgeIndex] = sineFactor * eastDischarge + cosineFactor * southDischarge;
                }
            }
        }
        return;
    }

    constexpr double maximumCourant = defaultLocalFlowAdvectionMaximumCourantNumber;
    for (std::uint32_t row = beginRow; row < clampedEndRow; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
            if (column + 1U < side) {
                const std::size_t edgeIndex = horizontalInternalEdgeIndex(row, column, side);
                const double wetDepth = computePairCellsWetDepthMeters(tileCells[cellIndex], tileCells[cellIndex + 1U]);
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
                    computePairCellsWetDepthMeters(tileCells[cellIndex], tileCells[cellIndex + side]);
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
