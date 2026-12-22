#pragma once

#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/MesoscaleBandTileMetrics.hpp"
#include "crustal-impacts/schema/PreparedObliqueCraterGeometry.hpp"
#include "crustal-impacts/schema/RegionalActiveGenerationTable.hpp"
#include "crustal-impacts/schema/RegionalCraterBoundingSphere.hpp"
#include "crustal-impacts/schema/RegionalFaceTileBox.hpp"
#include "crustal-impacts/schema/RegionalGenerationMaterialEnvelope.hpp"
#include "crustal-impacts/schema/RegionalImpactCellCoverage.hpp"
#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalImpacts::detail {

inline constexpr std::uint32_t maximumHoistedTileBoxCount = 36U;
inline constexpr std::uint32_t maximumHoistedFallbackTileCount = 64U;
inline constexpr std::size_t maximumRegionActiveFluenceBinCount = 64U;

inline void appendRegionalCraterBound(std::vector<RegionalCraterBoundingSphere>& boundsOut,
                                      const PreparedObliqueCraterGeometry& geometry, double inversePlanetRadiusMeters) {
    const double maximumArcRadians = geometry.outerBoundingRadiusMeters * inversePlanetRadiusMeters;
    boundsOut.push_back(RegionalCraterBoundingSphere{
        .centerDirectionX = geometry.centerDirection.coordinateX,
        .centerDirectionY = geometry.centerDirection.coordinateY,
        .centerDirectionZ = geometry.centerDirection.coordinateZ,
        .maximumChordSquared = maximumArcRadians * maximumArcRadians * 1.02,
    });
}

[[nodiscard]] bool tryComputeRegionalFaceTileBox(const RegionalGenerationMaterialEnvelope& envelope,
                                                 std::uint32_t gridResolution,
                                                 RegionalFaceTileBox& tileBoxOut) noexcept;

[[nodiscard]] bool collectRegionActiveFluenceBins(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const RegionalImpactCellCoverage& coverage, std::uint32_t generationIdentifier, double saturationFluence,
    std::uint32_t bandIndex, std::array<std::uint64_t, maximumRegionActiveFluenceBinCount>& activeFluenceBinsOut,
    std::uint32_t& activeFluenceBinCountOut) noexcept;

[[nodiscard]] bool collectRegionBandTiles(
    const RegionalGenerationMaterialEnvelope& envelope, std::uint32_t gridResolution,
    const MesoscaleBandTileMetrics& metrics,
    std::array<CubeSphereTileKey, maximumHoistedFallbackTileCount>& uniqueTilesOut, std::uint32_t& uniqueTileCountOut,
    RegionalFaceTileBox& paddedTileBoxOut, bool& hasSameFaceTileBoxOut) noexcept;

[[nodiscard]] RegionalImpactCellCoverage collectRegionalImpactCellCoverage(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const core::Vector3Double& regionCenterUnit,
    std::span<const core::Vector3Double> boundaryDirections, std::uint32_t centerCellIndex) noexcept;

void gatherRegionalMacroCraters(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                const ImpactCraterCatalog& catalog, const ImpactCraterSpatialIndex& spatialIndex,
                                const RegionalImpactCellCoverage& coverage, const core::Vector3Double& regionCenterUnit,
                                double safeRegionRadiusMeters, double inversePlanetRadiusMeters,
                                double gravityMetersPerSecondSquared, RegionalImpactCraterSet& regionSetOut);

[[nodiscard]] RegionalActiveGenerationTable buildRegionalActiveGenerationEnvelopes(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const RegionalImpactCellCoverage& coverage,
    const core::Vector3Double& regionCenterUnit, std::span<const core::Vector3Double> boundaryDirections,
    double safeRegionRadiusMeters, double planetRadiusMeters, double chordPaddingFactor,
    std::uint32_t clampedEndBand) noexcept;

[[nodiscard]] std::uint32_t gatherRegionalMesoscaleCraters(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const RegionalImpactCellCoverage& coverage,
    const RegionalActiveGenerationTable& generationTable, const core::Vector3Double& regionCenterUnit,
    double safeRegionRadiusMeters, double planetRadiusMeters, double inversePlanetRadiusMeters,
    double gravityMetersPerSecondSquared, double chordPaddingFactor, RegionalImpactCraterSet& regionSetOut);

} // namespace derivean::simulation::crustalImpacts::detail
