#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {
namespace {

[[nodiscard]] bool resolveCellActiveFluenceBinRange(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                    const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                                    std::uint32_t generationIdentifier, double saturationFluence,
                                                    double horizonFluence, std::uint32_t bandIndex,
                                                    std::uint64_t& minimumBinOut,
                                                    std::uint64_t& maximumBinOut) noexcept {
    if (cellIndex >= surfaceGrid.totalCellCount ||
        readCellSurfaceGenerationId(catalog, cellIndex) != generationIdentifier) {
        return false;
    }
    const double cellFluence = readCellMesoscaleBandFluence(catalog, cellIndex, bandIndex);
    if (!(cellFluence > 0.0)) {
        return false;
    }
    const double minimumActiveFluence = std::max(0.0, cellFluence - horizonFluence);
    minimumBinOut = static_cast<std::uint64_t>(std::floor(minimumActiveFluence / saturationFluence));
    maximumBinOut = static_cast<std::uint64_t>(std::floor(cellFluence / saturationFluence));
    return true;
}

} // namespace

// Collects the deduplicated active fluence bins across nearestCellIndex and its Voronoi 1-ring for a given surface
// generation and band saturation fluence so every crater centered in the neighborhood is evaluated identically on both
// sides of any Voronoi fluence step.
std::uint32_t collectOneRingActiveFluenceBins(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    std::uint32_t nearestCellIndex, std::uint32_t generationIdentifier, double saturationFluence,
    std::array<std::uint64_t, maximumOneRingActiveFluenceBinCount>& activeBinsOut, std::uint32_t bandIndex) noexcept {
    std::uint32_t count = 0U;
    if (!(saturationFluence > 0.0) || nearestCellIndex >= surfaceGrid.totalCellCount ||
        catalog.cellImpactFluencePerSquareKilometer.size() != surfaceGrid.totalCellCount) {
        return 0U;
    }
    const double horizonFluence = mesoscaleGardeningHorizonSaturationMultiple * saturationFluence;
    const auto insertCellBins = [&](std::uint32_t cellIndex) noexcept {
        std::uint64_t minimumBin = 0U;
        std::uint64_t maximumBin = 0U;
        if (!resolveCellActiveFluenceBinRange(surfaceGrid, catalog, cellIndex, generationIdentifier, saturationFluence,
                                              horizonFluence, bandIndex, minimumBin, maximumBin)) {
            return;
        }
        for (std::uint64_t binIndex = minimumBin; binIndex <= maximumBin; ++binIndex) {
            bool alreadyPresent = false;
            for (std::uint32_t slot = 0U; slot < count; ++slot) {
                if (activeBinsOut[slot] == binIndex) {
                    alreadyPresent = true;
                    break;
                }
            }
            if (!alreadyPresent && count < maximumOneRingActiveFluenceBinCount) {
                activeBinsOut[count++] = binIndex;
            }
        }
    };

    insertCellBins(nearestCellIndex);
    const std::uint8_t neighborCount =
        std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[nearestCellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        insertCellBins(surfaceGrid.cellNeighborIndices[nearestCellIndex][slot]);
    }
    return count;
}

// Exact membership test matching collectOneRingActiveSurfaceGenerations + collectOneRingActiveFluenceBins for a
// single cell's Voronoi 1-ring without building arrays.
bool hasOneRingGenerationAndFluenceBin(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                       const ImpactCraterCatalog& catalog, std::uint32_t nearestCellIndex,
                                       std::uint32_t generationIdentifier, double saturationFluence,
                                       std::uint64_t targetBinIndex, std::uint32_t bandIndex) noexcept {
    if (!(saturationFluence > 0.0) || nearestCellIndex >= surfaceGrid.totalCellCount ||
        catalog.cellImpactFluencePerSquareKilometer.size() != surfaceGrid.totalCellCount) {
        return false;
    }
    const double horizonFluence = mesoscaleGardeningHorizonSaturationMultiple * saturationFluence;
    const auto cellMatches = [&](std::uint32_t cellIndex) noexcept -> bool {
        std::uint64_t minimumBin = 0U;
        std::uint64_t maximumBin = 0U;
        if (!resolveCellActiveFluenceBinRange(surfaceGrid, catalog, cellIndex, generationIdentifier, saturationFluence,
                                              horizonFluence, bandIndex, minimumBin, maximumBin)) {
            return false;
        }
        return targetBinIndex >= minimumBin && targetBinIndex <= maximumBin;
    };
    if (cellMatches(nearestCellIndex)) {
        return true;
    }
    const std::uint8_t neighborCount =
        std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[nearestCellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        if (cellMatches(surfaceGrid.cellNeighborIndices[nearestCellIndex][slot])) {
            return true;
        }
    }
    return false;
}

// Collects sorted unique solid-crust surface generation identifiers across centerCellIndex and its 1-ring neighbors.
std::uint32_t collectOneRingActiveSurfaceGenerations(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                     const ImpactCraterCatalog& catalog, std::uint32_t centerCellIndex,
                                                     std::array<std::uint32_t, 8U>& generationsOut) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (centerCellIndex >= cellCount) {
        return 0U;
    }
    if (catalog.cellSurfaceGenerationId.size() != cellCount) {
        generationsOut[0U] = 0U;
        return 1U;
    }

    std::uint32_t uniqueCount = 0U;
    const auto tryInsertCellGeneration = [&](std::uint32_t cellIndex) noexcept {
        if (cellIndex >= cellCount || cellIndex >= catalog.cellImpactFluencePerSquareKilometer.size() ||
            !(readCellMaximumActiveFluence(catalog, cellIndex) > 0.0)) {
            return;
        }
        const std::uint32_t generation = catalog.cellSurfaceGenerationId[cellIndex];
        for (std::uint32_t existing = 0U; existing < uniqueCount; ++existing) {
            if (generationsOut[existing] == generation) {
                return;
            }
        }
        if (uniqueCount < generationsOut.size()) {
            generationsOut[uniqueCount++] = generation;
        }
    };

    tryInsertCellGeneration(centerCellIndex);
    const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[centerCellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        tryInsertCellGeneration(surfaceGrid.cellNeighborIndices[centerCellIndex][slot]);
    }
    std::sort(generationsOut.begin(), generationsOut.begin() + uniqueCount);
    return uniqueCount;
}

} // namespace derivean::simulation::crustalImpacts
