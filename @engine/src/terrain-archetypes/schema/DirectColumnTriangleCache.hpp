#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::simulation::planetColumns {
struct PlanetColumns;
}

namespace derivean::world::voronoiSphere {
struct VoronoiSphereGrid;
}

namespace derivean::engine::surfaceExplorer {
struct PlanetarySurfaceRelief;
}

namespace derivean::engine::terrainArchetypes {

// Compact 64-slot direct-mapped cache of pre-gathered SCVT Delaunay triangle corner attributes with O(1) lookup and
// generation-stamped invalidation so per-vertex tile sampling avoids re-reading 60+ column arrays per vertex even on
// wide LOD 7..14 tiles spanning dozens of Delaunay triangles.
struct DirectColumnTriangleCache {
    struct ColumnCornerScalars {
        double lithosphereThicknessMeters = 0.0;
        double crustalTotalThicknessMeters = 0.0;
        double soilThicknessMeters = 0.0;
        double poreMoistureFraction = 0.0;
        double snowMassKilogramsPerSquareMeter = 0.0;
        double basaltFraction = 0.0;
        double felsicFraction = 0.0;
        double carbonateFraction = 0.0;
        double biogenicCarbonateFraction = 0.0;
        double surfaceIronFraction = 0.0;
        double coarseSiliciclasticThicknessMeters = 0.0;
        double fineSiliciclasticThicknessMeters = 0.0;
        double carbonateThicknessMeters = 0.0;
        double evaporiteThicknessMeters = 0.0;
        double sedimentLithificationFraction = 0.0;
        double glacialErosionDepthMeters = 0.0;
        double vegetationCarbonKilogramsPerSquareMeter = 0.0;
        double extrusiveEdificeThicknessMeters = 0.0;
        double strainRatePerSecond = 0.0;
        double signedConvergencePerSecond = 0.0;
        double lithosphereFabric = 0.0;
        double liveThermalFluxWattsPerSquareMeter = 0.0;
    };

    struct ProcessCornerScalars {
        float budykoAridityIndex = 100.0f;
        float runoffDischargeCubicMetersPerSecond = 0.0f;
        float signedConvergencePerSecond = 0.0f;
        float principalStrikeEast = 0.0f;
        float principalStrikeNorth = 0.0f;
        float principalStrikeCoherence = 0.0f;
        float surfaceWindEastMetersPerSecond = 0.0f;
        float surfaceWindNorthMetersPerSecond = 0.0f;
        float crustalThicknessMeters = 7'000.0f;
        float soilThicknessMeters = 0.0f;
        float deviatoricShearRatePerSecond = 0.0f;
        float coarseSiliciclasticThicknessMeters = 0.0f;
        float fineSiliciclasticThicknessMeters = 0.0f;
        float carbonateThicknessMeters = 0.0f;
        float biogenicCarbonateThicknessMeters = 0.0f;
        float evaporiteThicknessMeters = 0.0f;
        float sedimentLithificationFraction = 0.0f;
        float glacialErosionDepthMeters = 0.0f;
        float vegetationBiomassKilogramsPerSquareMeter = 0.0f;
        float maficVolcanicEdificeThicknessMeters = 0.0f;
        float felsicVolcanicEdificeThicknessMeters = 0.0f;
        float felsicSilicateFraction = 0.0f;
        glm::dvec3 cornerNormalUnit{0.0, 1.0, 0.0};
        glm::dvec3 principalStrikeWorldVector{0.0, 0.0, 0.0};
    };

    struct CachedTriangleEntry {
        const surfaceExplorer::PlanetarySurfaceRelief* planetaryPointer = nullptr;
        std::uint64_t cachedGeneration = 0U;
        double planetRadiusMeters = 0.0;
        std::array<std::uint32_t, 3U> vertexCellIndices{};
        std::array<double, 3U> vertexElevationsMeters{};
        std::array<double, 3U> vertexTemperaturesKelvin{};
        std::array<double, 3U> vertexLiquidFractions{};
        std::array<double, 3U> vertexDamages{};
        std::array<double, 3U> vertexSlopes{};
        std::array<ColumnCornerScalars, 3U> columnCorners{};
        std::array<ProcessCornerScalars, 3U> processCorners{};
        bool valid = false;
        bool hasTemperatures = false;
        bool hasLiquidFractions = false;
        bool hasDamages = false;
        bool hasSlopes = false;
        bool hasSourceColumns = false;
        bool hasValidProcessFields = false;
        bool allCornersHaveDirections = false;
        bool allCornersZeroStrikeCoherence = true;
        bool hasAnyWetCorner = false;
    };

    struct SeaLevelCacheKey {
        const surfaceExplorer::PlanetarySurfaceRelief* planetaryPointer = nullptr;
        const simulation::planetColumns::PlanetColumns* sourceColumnsPointer = nullptr;
        const world::voronoiSphere::VoronoiSphereGrid* gridPointer = nullptr;
        std::uint64_t planetSeed = 0U;
        std::uint64_t sourceRunIdentity = 0U;
        std::uint64_t sourceMatterRevision = 0U;
        std::uint64_t sourceCrustalSurfaceRevision = 0U;
        bool hasProcessSourceColumns = false;

        bool operator==(const SeaLevelCacheKey&) const = default;
    };

    static constexpr std::size_t slotCapacity = 64U;

    std::array<CachedTriangleEntry, slotCapacity> entries{};
    std::uint64_t generation = 1U;
    SeaLevelCacheKey cachedSeaLevelKey{};
    std::uint64_t cachedSeaLevelGeneration = 0U;
    double cachedSeaLevelReferenceMeters = 0.0;
    bool hasCachedSeaLevel = false;
};

} // namespace derivean::engine::terrainArchetypes
