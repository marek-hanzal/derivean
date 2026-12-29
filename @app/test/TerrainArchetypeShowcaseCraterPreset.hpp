#pragma once

#include "TerrainArchetypeShowcasePresets.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::application::test {

template <typename PoseType>
inline void populateBolideImpactShowcasePreset(simulation::planetColumns::PlanetColumns& columns,
                                               engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                               const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                               double planetRadiusMeters,
                                               const engine::surfaceExplorer::SurfaceRelief& relief,
                                               std::vector<PoseType>& posesOut) {
    using namespace engine::surfaceExplorer;
    using namespace engine::terrainArchetypes;
    using namespace simulation::planetColumns;

    const auto& grid = *columns.grid;
    auto& fields = planetary.processFields;
    constexpr double baseElevationMeters = 420.0;
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double areaSquareMeters = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        columns.elevationMeters[cellIndex] = baseElevationMeters;
        columns.crustalTotalThicknessMeters[cellIndex] = 29'500.0;
        columns.surfaceTemperatureKelvin[cellIndex] = 284.0;
        columns.brittleDamage[cellIndex] = 0.84;
        columns.basaltMassKilograms[cellIndex] =
            areaSquareMeters * referenceBasaltDensityKilogramsPerCubicMeter * 15'500.0;
        columns.felsicMassKilograms[cellIndex] =
            areaSquareMeters * referenceFelsicDensityKilogramsPerCubicMeter * 14'000.0;
        columns.coarseSiliciclasticMassKilograms[cellIndex] = 0.0;
        columns.fineSiliciclasticMassKilograms[cellIndex] = 0.0;
        columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] = 0.0;
        columns.sedimentLithificationFraction[cellIndex] = 0.0;
        columns.crustalPoreFluidMassKilograms[cellIndex] = 0.0;
        columns.soilRegolithMassKilograms[cellIndex] =
            areaSquareMeters * soilRegolithDensityKilogramsPerCubicMeter * 1.25;
        columns.vegetationCarbonMassKilograms[cellIndex] = 0.0;
        columns.waterMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceFraction[cellIndex] = 0.0;
        planetary.cellElevationsMeters[cellIndex] = baseElevationMeters;
        planetary.cellColumns[cellIndex] = makeSurfaceVoxelColumn(baseElevationMeters);
        planetary.cellSurfaceTemperaturesKelvin[cellIndex] = 284.0f;
        planetary.cellPlasticDamages[cellIndex] = 0.84f;
        planetary.cellSlopeMagnitudes[cellIndex] = 0.05f;
        planetary.hydrosphere.cellWaterDepthMeters[cellIndex] = 0.0f;
        planetary.hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] = baseElevationMeters;
        fields.deformation.felsicSilicateFraction[cellIndex] = 0.47f;
        fields.deformation.crustalThicknessMeters[cellIndex] = 29'500.0f;
        fields.deformation.maximumIncidentEdgeDamage[cellIndex] = 0.84f;
        fields.cellCoarseSiliciclasticThicknessMeters[cellIndex] = 0.0f;
        fields.cellFineSiliciclasticThicknessMeters[cellIndex] = 0.0f;
        fields.cellCarbonateThicknessMeters[cellIndex] = 0.0f;
        fields.cellGlacialErosionDepthMeters[cellIndex] = 0.0f;
        fields.cellSoilThicknessMeters[cellIndex] = 1.25f;
        fields.cellVegetationBiomassKilogramsPerSquareMeter[cellIndex] = 0.0f;
        fields.drainage.budykoAridityIndex[cellIndex] = 8.0f;
        fields.drainage.runoffDischargeCubicMetersPerSecond[cellIndex] = 0.0f;
    }
    refreshPlanetarySurfaceReliefBounds(planetary);

    const auto sampleImpactPoint = [&](glm::dvec2 chartMeters) noexcept {
        const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(
            explorer, {chartMeters.x / planetRadiusMeters, 1.0, chartMeters.y / planetRadiusMeters}));
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        const WorldArchetypeContext context = sampleWorldArchetypeContextDirect(
            relief, core::Vector3Double{direction.x, direction.y, direction.z}, planetRadiusMeters, triangleHint);
        const auto& frames = engine::terrainArchetypes::detail::buildGlobalIcosahedralAxisFrames(
            context.planetSeed ^ engine::terrainArchetypes::detail::bolideImpactFrameSeedSalt);
        return engine::terrainArchetypes::detail::evaluateBolideImpactPoint(
            core::Vector3Double{direction.x, direction.y, direction.z}, context, 2.0, frames);
    };

    // 1. Locate the dominant hero complex crater central uplift peak within 4 km of origin.
    glm::dvec2 heroCenterChart{0.0, 0.0};
    double bestCenterScore = -std::numeric_limits<double>::infinity();
    for (int southMeters = -3'600; southMeters <= 3'600; southMeters += 120) {
        for (int eastMeters = -3'600; eastMeters <= 3'600; eastMeters += 120) {
            const glm::dvec2 probeChart{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const auto sample = sampleImpactPoint(probeChart);
            const double score = 3.0 * sample.centralUpliftMask + 0.8 * sample.craterFloorMask -
                                 0.002 * sample.reliefMeters - 0.00015 * glm::length(probeChart);
            if (score > bestCenterScore) {
                bestCenterScore = score;
                heroCenterChart = probeChart;
            }
        }
    }

    // 2. Locate the tallest jagged rim crest overlooking the hero complex crater.
    glm::dvec2 bestRimChart = heroCenterChart + glm::dvec2{1'050.0, 0.0};
    double highestRimElevation = -std::numeric_limits<double>::infinity();
    for (int angleStep = 0; angleStep < 24; ++angleStep) {
        const double angleRadians = static_cast<double>(angleStep) * (std::numbers::pi / 12.0);
        const glm::dvec2 radialUnit{std::cos(angleRadians), std::sin(angleRadians)};
        for (double radiusMeters = 520.0; radiusMeters <= 1'680.0; radiusMeters += 80.0) {
            const glm::dvec2 candidateChart = heroCenterChart + radialUnit * radiusMeters;
            const auto sample = sampleImpactPoint(candidateChart);
            const double score = sample.reliefMeters + 95.0 * sample.rimScarpMask + 45.0 * sample.radialRidgeCrestMask;
            if (score > highestRimElevation) {
                highestRimElevation = score;
                bestRimChart = candidateChart;
            }
        }
    }

    const glm::dvec2 rimToCenter = heroCenterChart - bestRimChart;
    const double rimDistanceMeters = std::max(glm::length(rimToCenter), 1.0);
    const glm::dvec2 rimForwardUnit = rimToCenter / rimDistanceMeters;
    const glm::dvec2 rimCrossUnit{-rimForwardUnit.y, rimForwardUnit.x};
    const double rimYawRadians = std::atan2(rimForwardUnit.x, -rimForwardUnit.y);

    // Pose 1 (rim_overlook): perched above the jagged scalloped rim looking across the terraced bowl & central peak.
    const glm::dvec2 rimOverlookChart = bestRimChart - rimForwardUnit * 260.0;

    // Pose 2 (central_peak_gorge): perched cleanly on the terraced inner shelf overlooking the central peak spire,
    // concentric slump terraces, and sunlit far crater wall.
    const glm::dvec2 peakGorgeChart =
        heroCenterChart - rimForwardUnit * (0.62 * rimDistanceMeters) + rimCrossUnit * (0.24 * rimDistanceMeters);
    const glm::dvec2 gorgeLookVector = glm::normalize((heroCenterChart + rimForwardUnit * 180.0) - peakGorgeChart);
    const double gorgeYawRadians = std::atan2(gorgeLookVector.x, -gorgeLookVector.y);

    // Pose 3 (aerial_crater_field): sweeping high panoramic oblique vista from beyond the deeply dissected outer
    // radial slump apron looking across the hero complex crater and multi-scale crater field toward the horizon.
    const glm::dvec2 aerialChart = bestRimChart - rimForwardUnit * 1'950.0 + rimCrossUnit * 320.0;
    const glm::dvec2 aerialLookVector = glm::normalize((heroCenterChart + rimForwardUnit * 750.0) - aerialChart);
    const double aerialYawRadians = std::atan2(aerialLookVector.x, -aerialLookVector.y);

    // Crisp low raking side sunlight casting bold planetary shadows across crater bowls and radial slump gullies.
    const glm::dvec3 rakingCrossSunLocal = glm::normalize(glm::dvec3{
        rimCrossUnit.x * 0.90 - rimForwardUnit.x * 0.24, 0.30, rimCrossUnit.y * 0.90 - rimForwardUnit.y * 0.24});
    const glm::dvec3 gorgeSunLocal = glm::normalize(glm::dvec3{-rimCrossUnit.x * 0.86 - rimForwardUnit.x * 0.28, 0.36,
                                                               -rimCrossUnit.y * 0.86 - rimForwardUnit.y * 0.28});

    posesOut = {
        PoseType{.suffix = "rim_overlook",
                 .altitudeMeters = 210.0,
                 .yawRadians = rimYawRadians,
                 .pitchRadians = -0.24,
                 .chartMeters = rimOverlookChart,
                 .sunDirectionLocal = rakingCrossSunLocal},
        PoseType{.suffix = "central_peak_gorge",
                 .altitudeMeters = 130.0,
                 .yawRadians = gorgeYawRadians,
                 .pitchRadians = -0.14,
                 .chartMeters = peakGorgeChart,
                 .sunDirectionLocal = gorgeSunLocal},
        PoseType{.suffix = "aerial_crater_field",
                 .altitudeMeters = 720.0,
                 .yawRadians = aerialYawRadians,
                 .pitchRadians = -0.34,
                 .chartMeters = aerialChart,
                 .sunDirectionLocal = rakingCrossSunLocal},
    };
}

} // namespace derivean::application::test
