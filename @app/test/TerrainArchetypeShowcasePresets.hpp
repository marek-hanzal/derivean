#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"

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

struct ShowcaseCameraPose;

[[nodiscard]] inline double sampleShowcaseSculptedElevationMeters(
    const engine::surfaceExplorer::SurfaceRelief& relief, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    double planetRadiusMeters, glm::dvec2 chartMeters) noexcept {
    using namespace engine::terrainArchetypes;
    const glm::dvec3 direction = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, {chartMeters.x / planetRadiusMeters, 1.0, chartMeters.y / planetRadiusMeters}));
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    const WorldArchetypeContext context = sampleWorldArchetypeContextDirect(
        relief, core::Vector3Double{direction.x, direction.y, direction.z}, planetRadiusMeters, triangleHint);
    const RegionalArchetypeWeights weights = evaluateRegionalArchetype(context);
    const LocalFeatureArchetypeResult local = evaluateLocalFeatureArchetype(
        context.worldPositionMeters, context, weights,
        ArchetypeLodContext{.lodLevel = 4U, .tileEdgeMeters = 256.0, .horizontalFilterWidthMeters = 4.0});
    return context.solidSeabedElevationMeters - local.volume.signedDistanceMeters;
}

[[nodiscard]] inline bool hasUnobstructedPeakSightline(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                       const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                       double planetRadiusMeters, glm::dvec2 cameraChart,
                                                       double cameraElevationMeters, glm::dvec2 peakChart,
                                                       double peakElevationMeters) noexcept {
    for (int step = 1; step <= 6; ++step) {
        const double fraction = static_cast<double>(step) / 7.0;
        const glm::dvec2 probeChart = cameraChart + fraction * (peakChart - cameraChart);
        const double rayElevationMeters = std::lerp(cameraElevationMeters, peakElevationMeters - 120.0, fraction);
        const double terrainElevationMeters =
            sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, probeChart);
        if (terrainElevationMeters > rayElevationMeters) {
            return false;
        }
    }
    return true;
}

template <typename PoseType>
inline void populateOrogenicShowcasePreset(simulation::planetColumns::PlanetColumns& columns,
                                           engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                           const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                           double planetRadiusMeters,
                                           const engine::surfaceExplorer::SurfaceRelief& relief,
                                           std::vector<PoseType>& posesOut) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::planetColumns;

    const auto& grid = *columns.grid;
    const std::size_t cellCount = grid.totalCellCount;
    auto& fields = planetary.processFields;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double areaSquareMeters = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        constexpr double baseElevationMeters = 1'850.0;
        columns.elevationMeters[cellIndex] = baseElevationMeters;
        columns.crustalTotalThicknessMeters[cellIndex] = 46'000.0;
        columns.surfaceTemperatureKelvin[cellIndex] = 276.2;
        columns.brittleDamage[cellIndex] = 0.48;
        columns.felsicMassKilograms[cellIndex] =
            areaSquareMeters * referenceFelsicDensityKilogramsPerCubicMeter * 34'960.0;
        columns.basaltMassKilograms[cellIndex] =
            areaSquareMeters * referenceBasaltDensityKilogramsPerCubicMeter * 9'200.0;
        columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] =
            (areaSquareMeters * carbonateRockDensityKilogramsPerCubicMeter * 0.35) /
            stoichiometricCarbonateMassPerCarbonDioxideMass;
        columns.coarseSiliciclasticMassKilograms[cellIndex] = 0.0;
        columns.fineSiliciclasticMassKilograms[cellIndex] = 0.0;
        columns.soilRegolithMassKilograms[cellIndex] =
            areaSquareMeters * soilRegolithDensityKilogramsPerCubicMeter * 0.25;
        columns.surfaceIceMassKilograms[cellIndex] = areaSquareMeters * 180.0;
        columns.vegetationCarbonMassKilograms[cellIndex] = areaSquareMeters * 0.70;
        columns.waterMassKilograms[cellIndex] = 0.0;
        planetary.cellElevationsMeters[cellIndex] = baseElevationMeters;
        planetary.cellColumns[cellIndex] = makeSurfaceVoxelColumn(baseElevationMeters);
        planetary.cellSurfaceTemperaturesKelvin[cellIndex] = 276.2f;
        planetary.cellPlasticDamages[cellIndex] = 0.48f;
        planetary.cellSlopeMagnitudes[cellIndex] = 0.16f;
        planetary.hydrosphere.cellWaterDepthMeters[cellIndex] = 0.0f;
        planetary.hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] = baseElevationMeters;
        fields.deformation.felsicSilicateFraction[cellIndex] = 0.76f;
        fields.deformation.crustalThicknessMeters[cellIndex] = 46'000.0f;
        fields.deformation.maximumIncidentEdgeDamage[cellIndex] = 0.48f;
        fields.deformation.principalStrikeEast[cellIndex] = 0.35f;
        fields.deformation.principalStrikeNorth[cellIndex] = 0.9367f;
        fields.cellCoarseSiliciclasticThicknessMeters[cellIndex] = 0.0f;
        fields.cellFineSiliciclasticThicknessMeters[cellIndex] = 0.0f;
        fields.cellCarbonateThicknessMeters[cellIndex] = 0.35f;
        fields.cellGlacialErosionDepthMeters[cellIndex] = 360.0f;
        fields.cellSoilThicknessMeters[cellIndex] = 0.25f;
        fields.cellVegetationBiomassKilogramsPerSquareMeter[cellIndex] = 0.70f;
    }

    refreshPlanetarySurfaceReliefBounds(planetary);

    // 1. Locate the tallest hero Matterhorn-scale summit near (0, 0).
    glm::dvec2 heroPeakChart{0.0, 0.0};
    double heroPeakElevationMeters = -std::numeric_limits<double>::infinity();
    for (int southMeters = -3'200; southMeters <= 3'200; southMeters += 160) {
        for (int eastMeters = -3'200; eastMeters <= 3'200; eastMeters += 160) {
            const glm::dvec2 probeChart{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const double elevationMeters =
                sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, probeChart);
            if (elevationMeters > heroPeakElevationMeters) {
                heroPeakElevationMeters = elevationMeters;
                heroPeakChart = probeChart;
            }
        }
    }

    // 2. Locate an open sunlit alpine valley vantage 1.9..3.6 km from the hero peak with a verified clear sightline!
    glm::dvec2 valleyVantageChart = heroPeakChart + glm::dvec2{2'400.0, 0.0};
    double valleyVantageElevationMeters = heroPeakElevationMeters - 600.0;
    double bestValleyScore = -std::numeric_limits<double>::infinity();
    for (int southMeters = -3'600; southMeters <= 3'600; southMeters += 180) {
        for (int eastMeters = -3'600; eastMeters <= 3'600; eastMeters += 180) {
            const glm::dvec2 candidateChart =
                heroPeakChart + glm::dvec2{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const double distanceMeters = glm::length(candidateChart - heroPeakChart);
            if (distanceMeters < 1'900.0 || distanceMeters > 3'600.0) {
                continue;
            }
            const double groundMeters =
                sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, candidateChart);
            const double eastNeighborMeters = sampleShowcaseSculptedElevationMeters(
                relief, explorer, planetRadiusMeters, candidateChart + glm::dvec2{140.0, 0.0});
            const double southNeighborMeters = sampleShowcaseSculptedElevationMeters(
                relief, explorer, planetRadiusMeters, candidateChart + glm::dvec2{0.0, 140.0});
            const double localReliefRoughness =
                std::max(std::abs(eastNeighborMeters - groundMeters), std::abs(southNeighborMeters - groundMeters));
            if (!hasUnobstructedPeakSightline(relief, explorer, planetRadiusMeters, candidateChart,
                                              groundMeters + 160.0, heroPeakChart, heroPeakElevationMeters)) {
                continue;
            }
            const double score = (heroPeakElevationMeters - groundMeters) - 1.2 * localReliefRoughness -
                                 0.14 * std::abs(distanceMeters - 2'850.0);
            if (score > bestValleyScore) {
                bestValleyScore = score;
                valleyVantageChart = candidateChart;
                valleyVantageElevationMeters = groundMeters;
            }
        }
    }
    const glm::dvec2 valleyToPeak = heroPeakChart - valleyVantageChart;
    const double valleyDistanceMeters = std::max(glm::length(valleyToPeak), 1.0);
    const double valleyYawRadians = std::atan2(valleyToPeak.x, -valleyToPeak.y);
    const double valleyPitchRadians = std::clamp(
        std::atan2((heroPeakElevationMeters - 460.0) - (valleyVantageElevationMeters + 160.0), valleyDistanceMeters),
        -0.02, 0.16);

    // 3. Locate a sharp high ridge shoulder 1.4..2.4 km from the hero peak with unobstructed sightline along the arete.
    glm::dvec2 ridgeVantageChart = heroPeakChart + glm::dvec2{1'600.0, 900.0};
    double bestRidgeScore = -std::numeric_limits<double>::infinity();
    for (int southMeters = -2'500; southMeters <= 2'500; southMeters += 160) {
        for (int eastMeters = -2'500; eastMeters <= 2'500; eastMeters += 160) {
            const glm::dvec2 candidateChart =
                heroPeakChart + glm::dvec2{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const double distanceMeters = glm::length(candidateChart - heroPeakChart);
            if (distanceMeters < 1'350.0 || distanceMeters > 2'450.0) {
                continue;
            }
            const double groundMeters =
                sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, candidateChart);
            if (!hasUnobstructedPeakSightline(relief, explorer, planetRadiusMeters, candidateChart, groundMeters + 95.0,
                                              heroPeakChart, heroPeakElevationMeters)) {
                continue;
            }
            const double score = groundMeters - 0.06 * std::abs(distanceMeters - 1'850.0);
            if (score > bestRidgeScore) {
                bestRidgeScore = score;
                ridgeVantageChart = candidateChart;
            }
        }
    }
    const glm::dvec2 ridgeToHero = heroPeakChart - ridgeVantageChart;
    const double ridgeYawRadians = std::atan2(ridgeToHero.x, -ridgeToHero.y);

    // Crisp side-front raking morning sunlight illuminating both the emerald valley floor AND the towering hero cliffs!
    const glm::dvec2 valleyForwardLocal = glm::normalize(valleyToPeak);
    const glm::dvec2 crossSunHorizontal = glm::normalize(glm::dvec2{-valleyForwardLocal.y, valleyForwardLocal.x});
    const glm::dvec3 valleySunLocal = glm::normalize(glm::dvec3{
        crossSunHorizontal.x * 0.78 - valleyForwardLocal.x * 0.42,
        0.46,
        crossSunHorizontal.y * 0.78 - valleyForwardLocal.y * 0.42,
    });
    const glm::dvec3 ridgeSunLocal = glm::normalize(glm::dvec3{
        -crossSunHorizontal.x * 0.80 - valleyForwardLocal.x * 0.30,
        0.40,
        -crossSunHorizontal.y * 0.80 - valleyForwardLocal.y * 0.30,
    });

    posesOut = {
        PoseType{
            .suffix = "valley_vista",
            .altitudeMeters = 160.0,
            .yawRadians = valleyYawRadians,
            .pitchRadians = valleyPitchRadians,
            .chartMeters = valleyVantageChart,
            .sunDirectionLocal = valleySunLocal,
        },
        PoseType{
            .suffix = "arete_ridge",
            .altitudeMeters = 95.0,
            .yawRadians = ridgeYawRadians,
            .pitchRadians = -0.06,
            .chartMeters = ridgeVantageChart,
            .sunDirectionLocal = ridgeSunLocal,
        },
        PoseType{
            .suffix = "aerial_cordillera",
            .altitudeMeters = 560.0,
            .yawRadians = valleyYawRadians + 0.38,
            .pitchRadians = -0.22,
            .chartMeters = valleyVantageChart - valleyForwardLocal * 1'200.0,
            .sunDirectionLocal = valleySunLocal,
        },
    };
}

} // namespace derivean::application::test
