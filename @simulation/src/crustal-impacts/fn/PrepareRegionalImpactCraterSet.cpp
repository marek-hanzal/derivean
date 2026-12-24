#include "crustal-impacts/fn/PrepareRegionalImpactCraterSet.hpp"

#include "crustal-impacts/fn/RegionalImpactCraterInternal.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <span>

namespace derivean::simulation::crustalImpacts {

void prepareRegionalImpactCraterSet(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                    const ImpactCraterCatalog& catalog, const ImpactCraterSpatialIndex& spatialIndex,
                                    const core::Vector3Double& regionCenterUnit, double regionBoundingRadiusMeters,
                                    std::span<const core::Vector3Double> boundaryDirections,
                                    std::uint32_t centerCellIndex, RegionalImpactCraterSet& regionSetOut,
                                    std::uint32_t endBandIndex) {
    regionSetOut.macroBounds.clear();
    regionSetOut.macroCraters.clear();
    regionSetOut.mesoscaleBounds.clear();
    regionSetOut.mesoscaleCraters.clear();
    regionSetOut.hoistedEndBandIndex = 0U;
    regionSetOut.homogeneousCellIndex = std::numeric_limits<std::uint32_t>::max();
    regionSetOut.homogeneousOneRing = false;
    regionSetOut.valid = false;
    if (!spatialIndex.hasAnyActiveCraters || !(spatialIndex.planetRadiusMeters > 0.0) ||
        centerCellIndex >= surfaceGrid.totalCellCount) {
        return;
    }

    const double planetRadiusMeters = spatialIndex.planetRadiusMeters;
    const double inversePlanetRadiusMeters = 1.0 / planetRadiusMeters;
    const double gravityMetersPerSecondSquared = std::clamp(catalog.referenceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double safeRegionRadiusMeters = std::max(regionBoundingRadiusMeters, 0.0);
    regionSetOut.planetRadiusMeters = planetRadiusMeters;
    regionSetOut.gravityMetersPerSecondSquared = gravityMetersPerSecondSquared;

    const RegionalImpactCellCoverage coverage =
        detail::collectRegionalImpactCellCoverage(surfaceGrid, regionCenterUnit, boundaryDirections, centerCellIndex);
    if (!coverage.valid) {
        return;
    }

    // Only hoist regions smaller than 25% of a Voronoi cell spacing so center+corner cells strictly cover all interior
    // Voronoi cells (larger horizon chunks fall back cleanly to per-vertex evaluation).
    const double characteristicCellSpacingMeters =
        planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(surfaceGrid.totalCellCount));
    if (safeRegionRadiusMeters > 0.25 * characteristicCellSpacingMeters) {
        return;
    }

    detail::gatherRegionalMacroCraters(surfaceGrid, catalog, spatialIndex, coverage, regionCenterUnit,
                                       safeRegionRadiusMeters, inversePlanetRadiusMeters, gravityMetersPerSecondSquared,
                                       regionSetOut);

    const std::uint32_t clampedEndBand = std::min(endBandIndex, mesoscaleBandCount);
    double maximumRegionFluence = 0.0;
    for (std::uint32_t cellSlot = 0U; cellSlot < coverage.uniqueCellCount; ++cellSlot) {
        const std::uint32_t cellIndex = coverage.uniqueRegionCells[cellSlot];
        if (cellIndex < spatialIndex.cellMaximumOneRingFluence.size()) {
            maximumRegionFluence =
                std::max(maximumRegionFluence, static_cast<double>(spatialIndex.cellMaximumOneRingFluence[cellIndex]));
        }
    }
    regionSetOut.homogeneousOneRing = coverage.allPointsStrictlyInCenterCell;
    regionSetOut.homogeneousCellIndex = coverage.allPointsStrictlyInCenterCell
                                            ? coverage.authoritativeCenterCell
                                            : std::numeric_limits<std::uint32_t>::max();
    if (!(maximumRegionFluence > 0.0) ||
        catalog.cellImpactFluencePerSquareKilometer.size() != surfaceGrid.totalCellCount) {
        regionSetOut.hoistedEndBandIndex = clampedEndBand;
        regionSetOut.valid = true;
        return;
    }

    const double chordPaddingFactor = resolveMesoscaleChordPaddingFactor(spatialIndex.hasAnyMaterialOriginDrift);
    const RegionalActiveGenerationTable generationTable = detail::buildRegionalActiveGenerationEnvelopes(
        surfaceGrid, catalog, spatialIndex, coverage, regionCenterUnit, boundaryDirections, safeRegionRadiusMeters,
        planetRadiusMeters, chordPaddingFactor, clampedEndBand);
    if (!generationTable.valid) {
        regionSetOut.hoistedEndBandIndex = 0U;
        regionSetOut.valid = true;
        return;
    }

    regionSetOut.hoistedEndBandIndex = detail::gatherRegionalMesoscaleCraters(
        surfaceGrid, catalog, spatialIndex, coverage, generationTable, regionCenterUnit, safeRegionRadiusMeters,
        planetRadiusMeters, inversePlanetRadiusMeters, gravityMetersPerSecondSquared, chordPaddingFactor, regionSetOut);
    regionSetOut.valid = true;
}

} // namespace derivean::simulation::crustalImpacts
