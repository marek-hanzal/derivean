#include "surface-flow-patch/fn/SamplePersistentSurfaceFlow.hpp"

#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::size_t horizontalInternalEdgeIndex(std::uint32_t row, std::uint32_t column,
                                                      std::uint32_t gridSideCells) noexcept {
    const std::size_t edgesPerFullRow = 2U * static_cast<std::size_t>(gridSideCells) - 1U;
    if (row + 1U < gridSideCells) {
        return static_cast<std::size_t>(row) * edgesPerFullRow + 2U * static_cast<std::size_t>(column);
    }
    return static_cast<std::size_t>(gridSideCells - 1U) * edgesPerFullRow + static_cast<std::size_t>(column);
}

[[nodiscard]] std::size_t verticalInternalEdgeIndex(std::uint32_t row, std::uint32_t column,
                                                    std::uint32_t gridSideCells) noexcept {
    const std::size_t edgesPerFullRow = 2U * static_cast<std::size_t>(gridSideCells) - 1U;
    const std::size_t horizontalContribution = (column + 1U < gridSideCells) ? 1U : 0U;
    return static_cast<std::size_t>(row) * edgesPerFullRow + 2U * static_cast<std::size_t>(column) +
           horizontalContribution;
}

[[nodiscard]] double lookupSeamEdgeDischarge(const PersistentSurfaceFlowStore& store,
                                             const WorldSurfaceFlowTileKey& firstKey,
                                             const WorldSurfaceFlowTileKey& secondKey, std::size_t edgeOffset,
                                             bool& foundOut) noexcept {
    const WorldSurfaceFlowSeamKey seamKey{
        .firstTileKey = firstKey,
        .secondTileKey = secondKey,
    };
    const auto iterator = store.seamEdgeDischargesSquareMetersPerSecond.find(seamKey);
    if (iterator != store.seamEdgeDischargesSquareMetersPerSecond.end() && edgeOffset < iterator->second.size()) {
        foundOut = true;
        return iterator->second[edgeOffset];
    }
    foundOut = false;
    return 0.0;
}

[[nodiscard]] glm::dvec2 sampleCellCenterUnitDischarge(const PersistentSurfaceFlowStore& store,
                                                       const WorldSurfaceFlowTileKey& tileKey, std::uint32_t row,
                                                       std::uint32_t column, std::uint32_t gridSideCells,
                                                       std::span<const double> internalDischarges) noexcept {
    double eastSum = 0.0;
    int eastCount = 0;
    if (column > 0U) {
        const std::size_t westEdge = horizontalInternalEdgeIndex(row, column - 1U, gridSideCells);
        if (westEdge < internalDischarges.size()) {
            eastSum += internalDischarges[westEdge];
            ++eastCount;
        }
    } else {
        WorldSurfaceFlowTileKey westNeighbor = tileKey;
        --westNeighbor.tileHorizontalIndex;
        bool foundSeam = false;
        const double seamDischarge = lookupSeamEdgeDischarge(store, westNeighbor, tileKey, row, foundSeam);
        if (foundSeam) {
            eastSum += seamDischarge;
            ++eastCount;
        }
    }
    if (column + 1U < gridSideCells) {
        const std::size_t eastEdge = horizontalInternalEdgeIndex(row, column, gridSideCells);
        if (eastEdge < internalDischarges.size()) {
            eastSum += internalDischarges[eastEdge];
            ++eastCount;
        }
    } else {
        WorldSurfaceFlowTileKey eastNeighbor = tileKey;
        ++eastNeighbor.tileHorizontalIndex;
        bool foundSeam = false;
        const double seamDischarge = lookupSeamEdgeDischarge(store, tileKey, eastNeighbor, row, foundSeam);
        if (foundSeam) {
            eastSum += seamDischarge;
            ++eastCount;
        }
    }

    double southSum = 0.0;
    int southCount = 0;
    if (row > 0U) {
        const std::size_t northEdge = verticalInternalEdgeIndex(row - 1U, column, gridSideCells);
        if (northEdge < internalDischarges.size()) {
            southSum += internalDischarges[northEdge];
            ++southCount;
        }
    } else {
        WorldSurfaceFlowTileKey northNeighbor = tileKey;
        --northNeighbor.tileVerticalIndex;
        bool foundSeam = false;
        const double seamDischarge = lookupSeamEdgeDischarge(store, northNeighbor, tileKey, column, foundSeam);
        if (foundSeam) {
            southSum += seamDischarge;
            ++southCount;
        }
    }
    if (row + 1U < gridSideCells) {
        const std::size_t southEdge = verticalInternalEdgeIndex(row, column, gridSideCells);
        if (southEdge < internalDischarges.size()) {
            southSum += internalDischarges[southEdge];
            ++southCount;
        }
    } else {
        WorldSurfaceFlowTileKey southNeighbor = tileKey;
        ++southNeighbor.tileVerticalIndex;
        bool foundSeam = false;
        const double seamDischarge = lookupSeamEdgeDischarge(store, tileKey, southNeighbor, column, foundSeam);
        if (foundSeam) {
            southSum += seamDischarge;
            ++southCount;
        }
    }

    return glm::dvec2{
        eastCount > 0 ? (eastSum / static_cast<double>(eastCount)) : 0.0,
        southCount > 0 ? (southSum / static_cast<double>(southCount)) : 0.0,
    };
}

} // namespace

PersistentSurfaceFlowPointSample samplePersistentSurfaceFlowAtDirection(const PersistentSurfaceFlowStore& store,
                                                                        glm::dvec3 unitDirection,
                                                                        double planetRadiusMeters) noexcept {
    if (!(planetRadiusMeters > 0.0) || store.sourceRunIdentity == 0U) {
        return {};
    }
    const WorldSurfaceFlowTileKey ownerKey = quantizeWorldSurfaceFlowTileKey(
        store.sourceRunIdentity, store.sourceMatterRevision, unitDirection, planetRadiusMeters);

    const LocalSurfaceFlowPatch* hotPatch = nullptr;
    const ArchivedSurfaceFlowTileState* archivedState = nullptr;
    std::uint32_t side = 0U;
    std::span<const double> discharges{};
    if (const auto hotIterator = store.tiles.find(ownerKey); hotIterator != store.tiles.end()) {
        if (!hotIterator->second.patch.hasActiveMobileFlow) {
            return {};
        }
        hotPatch = &hotIterator->second.patch;
        side = hotPatch->gridSideCells;
        discharges = hotPatch->state.edgeUnitDischargesSquareMetersPerSecond;
    } else if (const auto coldIterator = store.archivedTiles.find(ownerKey);
               coldIterator != store.archivedTiles.end()) {
        archivedState = &coldIterator->second;
        side = archivedState->gridSideCells;
        discharges = archivedState->edgeUnitDischargesSquareMetersPerSecond;
    } else {
        return {};
    }

    double horizontalFraction = 0.0;
    double verticalFraction = 0.0;
    if (side < 2U || !projectDirectionOntoWorldSurfaceFlowTile(ownerKey, unitDirection, planetRadiusMeters,
                                                               horizontalFraction, verticalFraction)) {
        return {};
    }
    const double sideDouble = static_cast<double>(side);
    const double continuousColumn = std::clamp(horizontalFraction * sideDouble - 0.5, 0.0, sideDouble - 1.0);
    const double continuousRow = std::clamp(verticalFraction * sideDouble - 0.5, 0.0, sideDouble - 1.0);
    const std::uint32_t firstColumn = static_cast<std::uint32_t>(continuousColumn);
    const std::uint32_t firstRow = static_cast<std::uint32_t>(continuousRow);
    const std::uint32_t secondColumn = std::min(firstColumn + 1U, side - 1U);
    const std::uint32_t secondRow = std::min(firstRow + 1U, side - 1U);
    const double weightEast = continuousColumn - static_cast<double>(firstColumn);
    const double weightSouth = continuousRow - static_cast<double>(firstRow);

    const auto readCorner = [&](std::uint32_t row, std::uint32_t column, double& elevationOut, double& depthOut,
                                double& temperatureOut) noexcept {
        const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
        if (hotPatch != nullptr) {
            const auto& cell = hotPatch->state.cells[cellIndex];
            elevationOut = cell.bedElevationMeters + cell.mobileDepthMeters;
            depthOut = cell.mobileDepthMeters;
            temperatureOut = cell.temperatureKelvin;
        } else if (archivedState != nullptr) {
            elevationOut =
                archivedState->cellBedElevationsMeters[cellIndex] + archivedState->cellMobileDepthsMeters[cellIndex];
            depthOut = archivedState->cellMobileDepthsMeters[cellIndex];
            temperatureOut = archivedState->cellTemperaturesKelvin[cellIndex];
        }
    };

    double elevationNorthWest = 0.0;
    double elevationNorthEast = 0.0;
    double elevationSouthWest = 0.0;
    double elevationSouthEast = 0.0;
    double depthNorthWest = 0.0;
    double depthNorthEast = 0.0;
    double depthSouthWest = 0.0;
    double depthSouthEast = 0.0;
    double temperatureNorthWest = 0.0;
    double temperatureNorthEast = 0.0;
    double temperatureSouthWest = 0.0;
    double temperatureSouthEast = 0.0;
    readCorner(firstRow, firstColumn, elevationNorthWest, depthNorthWest, temperatureNorthWest);
    readCorner(firstRow, secondColumn, elevationNorthEast, depthNorthEast, temperatureNorthEast);
    readCorner(secondRow, firstColumn, elevationSouthWest, depthSouthWest, temperatureSouthWest);
    readCorner(secondRow, secondColumn, elevationSouthEast, depthSouthEast, temperatureSouthEast);

    const double weightNorthWest = (1.0 - weightEast) * (1.0 - weightSouth);
    const double weightNorthEast = weightEast * (1.0 - weightSouth);
    const double weightSouthWest = (1.0 - weightEast) * weightSouth;
    const double weightSouthEast = weightEast * weightSouth;

    const std::uint32_t ownerColumn =
        std::min(static_cast<std::uint32_t>(std::max(0.0, std::floor(horizontalFraction * sideDouble))), side - 1U);
    const std::uint32_t ownerRow =
        std::min(static_cast<std::uint32_t>(std::max(0.0, std::floor(verticalFraction * sideDouble))), side - 1U);

    return PersistentSurfaceFlowPointSample{
        .valid = true,
        .ownerTileKey = ownerKey,
        .surfaceElevationMeters = weightNorthWest * elevationNorthWest + weightNorthEast * elevationNorthEast +
                                  weightSouthWest * elevationSouthWest + weightSouthEast * elevationSouthEast,
        .mobileDepthMeters = weightNorthWest * depthNorthWest + weightNorthEast * depthNorthEast +
                             weightSouthWest * depthSouthWest + weightSouthEast * depthSouthEast,
        .temperatureKelvin = weightNorthWest * temperatureNorthWest + weightNorthEast * temperatureNorthEast +
                             weightSouthWest * temperatureSouthWest + weightSouthEast * temperatureSouthEast,
        .unitDischargeEastSouthSquareMetersPerSecond =
            sampleCellCenterUnitDischarge(store, ownerKey, ownerRow, ownerColumn, side, discharges),
    };
}

} // namespace derivean::engine::surfaceFlowPatch
