#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"

#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/InitializeAmbientOceanWaves.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"

#include <algorithm>
#include <cstddef>
#include <glm/geometric.hpp>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::size_t borderAdjacentInternalEdgeIndex(TileBorderSide borderSide, std::uint32_t row,
                                                          std::uint32_t column, std::uint32_t side) noexcept {
    switch (borderSide) {
    case TileBorderSide::West:
        return horizontalInternalEdgeIndex(row, 0U, side);
    case TileBorderSide::East:
        return horizontalInternalEdgeIndex(row, side - 2U, side);
    case TileBorderSide::North:
        return verticalInternalEdgeIndex(0U, column, side);
    case TileBorderSide::South:
        return verticalInternalEdgeIndex(side - 2U, column, side);
    }
    return 0U;
}

} // namespace

glm::dvec3 computeSeamEdgeUnitTangent(const WorldSurfaceFlowSeamDescriptor& descriptor,
                                      glm::dvec3 firstCellDirectionUnit, glm::dvec3 secondCellDirectionUnit) noexcept {
    if (!descriptor.crossesCubeFaceBoundary) {
        const glm::dvec3 chord = secondCellDirectionUnit - firstCellDirectionUnit;
        const double chordLength = glm::length(chord);
        if (chordLength > 1.0e-15) {
            return chord / chordLength;
        }
    }
    const glm::dvec3 midpoint = glm::normalize(firstCellDirectionUnit + secondCellDirectionUnit);
    const glm::dvec3 projected =
        descriptor.firstToSecondNormalAxis - glm::dot(descriptor.firstToSecondNormalAxis, midpoint) * midpoint;
    const double projectedLength = glm::length(projected);
    return projectedLength > 1.0e-15 ? (projected / projectedLength) : descriptor.firstToSecondNormalAxis;
}

void appendCoupledSeamEdges(const LocalSurfaceFlowPatch& firstTile, const LocalSurfaceFlowPatch& secondTile,
                            std::size_t firstTileCellOffset, std::size_t secondTileCellOffset,
                            const WorldSurfaceFlowSeamDescriptor& descriptor,
                            simulation::surfaceFlow::SurfaceFlowGraph& graph) {
    const std::uint32_t side = firstTile.gridSideCells;
    const double radiusMeters = firstTile.planetRadiusMeters;
    const double tileStrideMeters = static_cast<double>(side) * firstTile.cellSpacingMeters;
    const double inverseSide = 1.0 / static_cast<double>(side);
    const bool sameFaceEastWest =
        !descriptor.crossesCubeFaceBoundary && descriptor.firstTileBorderSide == TileBorderSide::East;

    for (std::uint32_t slot = 0U; slot < side; ++slot) {
        const std::uint32_t secondSlot = descriptor.reverseSecondTileSlotOrder ? (side - 1U - slot) : slot;
        std::uint32_t firstRow = 0U, firstColumn = 0U, secondRow = 0U, secondColumn = 0U;
        borderCellRowColumn(descriptor.firstTileBorderSide, slot, side, firstRow, firstColumn);
        borderCellRowColumn(descriptor.secondTileBorderSide, secondSlot, side, secondRow, secondColumn);

        const std::uint32_t firstCellIndex =
            static_cast<std::uint32_t>(firstTileCellOffset + static_cast<std::size_t>(firstRow) * side + firstColumn);
        const std::uint32_t secondCellIndex = static_cast<std::uint32_t>(
            secondTileCellOffset + static_cast<std::size_t>(secondRow) * side + secondColumn);

        const auto [edgeLengthMeters, centerDistanceMeters] = [&]() noexcept -> std::pair<double, double> {
            if (!descriptor.crossesCubeFaceBoundary) {
                const glm::dvec3 firstCenter =
                    firstTile.cellDirectionsUnit[static_cast<std::size_t>(firstRow) * side + firstColumn] *
                    radiusMeters;
                const glm::dvec3 secondCenter =
                    secondTile.cellDirectionsUnit[static_cast<std::size_t>(secondRow) * side + secondColumn] *
                    radiusMeters;
                const double startHorizontal = sameFaceEastWest ? 1.0 : (static_cast<double>(slot) * inverseSide);
                const double startVertical = sameFaceEastWest ? (static_cast<double>(slot) * inverseSide) : 1.0;
                const double endHorizontal = sameFaceEastWest ? 1.0 : (static_cast<double>(slot + 1U) * inverseSide);
                const double endVertical = sameFaceEastWest ? (static_cast<double>(slot + 1U) * inverseSide) : 1.0;
                const glm::dvec3 startCorner =
                    computeWorldSurfaceFlowTileDirectionAtFractions(firstTile.tileKey, startHorizontal, startVertical,
                                                                    radiusMeters, tileStrideMeters) *
                    radiusMeters;
                const glm::dvec3 endCorner =
                    computeWorldSurfaceFlowTileDirectionAtFractions(firstTile.tileKey, endHorizontal, endVertical,
                                                                    radiusMeters, tileStrideMeters) *
                    radiusMeters;
                return {std::max(glm::length(endCorner - startCorner), 1.0e-6),
                        std::max(glm::length(secondCenter - firstCenter), 1.0e-6)};
            }
            const auto& firstInternal = firstTile.sharedGraph->edges[borderAdjacentInternalEdgeIndex(
                descriptor.firstTileBorderSide, firstRow, firstColumn, side)];
            const auto& secondInternal = secondTile.sharedGraph->edges[borderAdjacentInternalEdgeIndex(
                descriptor.secondTileBorderSide, secondRow, secondColumn, side)];
            return {std::max(0.5 * (firstInternal.edgeLengthMeters + secondInternal.edgeLengthMeters), 1.0e-6),
                    std::max(0.5 * (firstInternal.centerDistanceMeters + secondInternal.centerDistanceMeters), 1.0e-6)};
        }();

        graph.edges.push_back(simulation::surfaceFlow::SurfaceFlowEdge{
            .firstCellIndex = firstCellIndex,
            .secondCellIndex = secondCellIndex,
            .edgeLengthMeters = edgeLengthMeters,
            .centerDistanceMeters = centerDistanceMeters,
        });
    }
}

void initializeCoupledSeamDischarges(const LocalSurfaceFlowPatch& firstTile, const LocalSurfaceFlowPatch& secondTile,
                                     const WorldSurfaceFlowSeamDescriptor& descriptor,
                                     const LocalAstronomicalTidalForcing& forcing, std::vector<double>& dischargesOut) {
    const std::uint32_t side = firstTile.gridSideCells;
    dischargesOut.assign(side, 0.0);
    const bool enableAstronomy = firstTile.enableAstronomicalForcing && secondTile.enableAstronomicalForcing &&
                                 (forcing.lunarTidalPotentialScale > 0.0 || forcing.solarTidalPotentialScale > 0.0);
    const bool hasGlobalVelocity =
        firstTile.cellInitialGlobalTangentVelocitiesMetersPerSecond.size() == firstTile.state.cells.size() &&
        secondTile.cellInitialGlobalTangentVelocitiesMetersPerSecond.size() == secondTile.state.cells.size();
    const bool hasAmbientOceanWaves = firstTile.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water &&
                                      secondTile.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water &&
                                      firstTile.initializedWithAmbientOceanWaves &&
                                      secondTile.initializedWithAmbientOceanWaves && firstTile.oceanWaveForcing.valid &&
                                      secondTile.oceanWaveForcing.valid &&
                                      tileBorderAmbientWaveStateValid(firstTile.initialBorderAmbientWaveState, side) &&
                                      tileBorderAmbientWaveStateValid(secondTile.initialBorderAmbientWaveState, side);
    if (!enableAstronomy && !hasGlobalVelocity && !hasAmbientOceanWaves) {
        return;
    }

    for (std::uint32_t slot = 0U; slot < side; ++slot) {
        const std::uint32_t secondSlot = descriptor.reverseSecondTileSlotOrder ? (side - 1U - slot) : slot;
        std::uint32_t firstRow = 0U, firstColumn = 0U, secondRow = 0U, secondColumn = 0U;
        borderCellRowColumn(descriptor.firstTileBorderSide, slot, side, firstRow, firstColumn);
        borderCellRowColumn(descriptor.secondTileBorderSide, secondSlot, side, secondRow, secondColumn);

        const std::size_t firstIndex = static_cast<std::size_t>(firstRow) * side + firstColumn;
        const std::size_t secondIndex = static_cast<std::size_t>(secondRow) * side + secondColumn;
        const glm::dvec3 firstDirection = firstTile.cellDirectionsUnit[firstIndex];
        const glm::dvec3 secondDirection = secondTile.cellDirectionsUnit[secondIndex];
        const glm::dvec3 midpointDirection = glm::normalize(firstDirection + secondDirection);
        const glm::dvec3 edgeTangent = computeSeamEdgeUnitTangent(descriptor, firstDirection, secondDirection);
        const glm::dvec3 globalVelocity =
            hasGlobalVelocity ? (0.5 * (firstTile.cellInitialGlobalTangentVelocitiesMetersPerSecond[firstIndex] +
                                        secondTile.cellInitialGlobalTangentVelocitiesMetersPerSecond[secondIndex]))
                              : glm::dvec3{0.0, 0.0, 0.0};
        simulation::surfaceFlow::SurfaceFlowCellState firstBaseCell = firstTile.state.cells[firstIndex];
        simulation::surfaceFlow::SurfaceFlowCellState secondBaseCell = secondTile.state.cells[secondIndex];
        const std::size_t firstBorderIndex = borderAmbientWaveSlotIndex(descriptor.firstTileBorderSide, slot, side);
        const std::size_t secondBorderIndex =
            borderAmbientWaveSlotIndex(descriptor.secondTileBorderSide, secondSlot, side);
        if (hasAmbientOceanWaves) {
            firstBaseCell.mobileDepthMeters =
                firstTile.initialBorderAmbientWaveState.initialBorderUnperturbedDepthMeters[firstBorderIndex];
            secondBaseCell.mobileDepthMeters =
                secondTile.initialBorderAmbientWaveState.initialBorderUnperturbedDepthMeters[secondBorderIndex];
        }
        double seamDischarge = evaluatePairEdgeInitialDischargeSquareMetersPerSecond(
            firstBaseCell, secondBaseCell, midpointDirection, edgeTangent, globalVelocity, forcing,
            firstTile.planetRadiusMeters, firstTile.solverConfiguration.turbulentDragCoefficient, enableAstronomy);
        if (hasAmbientOceanWaves) {
            seamDischarge = combineCoupledSeamAmbientWaveDischarge(
                firstTile, secondTile, firstIndex, secondIndex,
                firstTile.initialBorderAmbientWaveState.initialBorderWaveExposureFraction[firstBorderIndex],
                secondTile.initialBorderAmbientWaveState.initialBorderWaveExposureFraction[secondBorderIndex],
                firstBaseCell.mobileDepthMeters, secondBaseCell.mobileDepthMeters, edgeTangent, seamDischarge);
        }
        dischargesOut[slot] = seamDischarge;
    }
}

bool tilesSharePermeableWetSeam(const LocalSurfaceFlowPatch& firstTile,
                                const LocalSurfaceFlowPatch& secondTile) noexcept {
    if (!firstTile.hasActiveMobileFlow || !secondTile.hasActiveMobileFlow ||
        firstTile.fluidKind != secondTile.fluidKind || firstTile.gridSideCells != secondTile.gridSideCells ||
        firstTile.gridSideCells < 2U) {
        return false;
    }
    const LocalSurfaceFlowPatch& orderedFirst = (firstTile.tileKey < secondTile.tileKey) ? firstTile : secondTile;
    const LocalSurfaceFlowPatch& orderedSecond = (firstTile.tileKey < secondTile.tileKey) ? secondTile : firstTile;
    const double tileStrideMeters = static_cast<double>(orderedFirst.gridSideCells) * orderedFirst.cellSpacingMeters;
    const auto descriptor = resolveSharedTileSeamDescriptor(orderedFirst.tileKey, orderedSecond.tileKey,
                                                            orderedFirst.planetRadiusMeters, tileStrideMeters);
    if (!descriptor) {
        return false;
    }
    if ((orderedFirst.impermeableBorderMask & tileBorderMaskBit(descriptor->firstTileBorderSide)) != 0U ||
        (orderedSecond.impermeableBorderMask & tileBorderMaskBit(descriptor->secondTileBorderSide)) != 0U) {
        return false;
    }
    const std::uint32_t side = orderedFirst.gridSideCells;
    for (std::uint32_t slot = 0U; slot < side; ++slot) {
        const std::uint32_t secondSlot = descriptor->reverseSecondTileSlotOrder ? (side - 1U - slot) : slot;
        std::uint32_t firstRow = 0U, firstColumn = 0U, secondRow = 0U, secondColumn = 0U;
        borderCellRowColumn(descriptor->firstTileBorderSide, slot, side, firstRow, firstColumn);
        borderCellRowColumn(descriptor->secondTileBorderSide, secondSlot, side, secondRow, secondColumn);
        const auto& firstCell = orderedFirst.state.cells[static_cast<std::size_t>(firstRow) * side + firstColumn];
        const auto& secondCell = orderedSecond.state.cells[static_cast<std::size_t>(secondRow) * side + secondColumn];
        const bool firstWet = firstCell.mobileDepthMeters > orderedFirst.solverConfiguration.wettingThresholdMeters;
        const bool secondWet = secondCell.mobileDepthMeters > orderedSecond.solverConfiguration.wettingThresholdMeters;
        if ((firstWet && secondWet) ||
            (firstWet && firstCell.bedElevationMeters + firstCell.mobileDepthMeters > secondCell.bedElevationMeters) ||
            (secondWet &&
             secondCell.bedElevationMeters + secondCell.mobileDepthMeters > firstCell.bedElevationMeters)) {
            return true;
        }
    }
    return false;
}

std::vector<std::vector<LocalSurfaceFlowPatch*>> partitionPermeableConnectedComponents(
    std::span<LocalSurfaceFlowPatch* const> coupledTiles) {
    const std::size_t tileCount = coupledTiles.size();
    std::vector<std::uint8_t> visited(tileCount, 0U);
    std::vector<std::vector<LocalSurfaceFlowPatch*>> components;
    std::vector<std::size_t> queue;
    for (std::size_t startIndex = 0U; startIndex < tileCount; ++startIndex) {
        if (visited[startIndex] != 0U) {
            continue;
        }
        visited[startIndex] = 1U;
        queue.assign(1U, startIndex);
        std::vector<LocalSurfaceFlowPatch*> component;
        for (std::size_t cursor = 0U; cursor < queue.size(); ++cursor) {
            const std::size_t currentIndex = queue[cursor];
            component.push_back(coupledTiles[currentIndex]);
            for (std::size_t candidateIndex = 0U; candidateIndex < tileCount; ++candidateIndex) {
                if (visited[candidateIndex] != 0U) {
                    continue;
                }
                if (tilesSharePermeableWetSeam(*coupledTiles[currentIndex], *coupledTiles[candidateIndex])) {
                    visited[candidateIndex] = 1U;
                    queue.push_back(candidateIndex);
                }
            }
        }
        std::ranges::sort(component,
                          [](const LocalSurfaceFlowPatch* first, const LocalSurfaceFlowPatch* second) noexcept {
                              return first->tileKey < second->tileKey;
                          });
        components.push_back(std::move(component));
    }
    return components;
}

} // namespace derivean::engine::surfaceFlowPatch
