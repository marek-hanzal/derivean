#pragma once

#include "TerrainArchetypeShowcasePresets.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::application::test {

[[nodiscard]] inline bool hasUnobstructedCanyonSightline(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                         const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                         double planetRadiusMeters, glm::dvec2 cameraChart,
                                                         double cameraElevationMeters, glm::dvec2 targetChart,
                                                         double targetElevationMeters) noexcept {
    for (int step = 1; step <= 8; ++step) {
        const double fraction = static_cast<double>(step) / 9.0;
        const glm::dvec2 probeChart = cameraChart + fraction * (targetChart - cameraChart);
        const double rayElevationMeters = std::lerp(cameraElevationMeters, targetElevationMeters, fraction);
        if (sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, probeChart) >
            rayElevationMeters - 10.0) {
            return false;
        }
    }
    return true;
}

template <typename PoseType>
inline void populateStratifiedCanyonShowcasePreset(simulation::planetColumns::PlanetColumns& columns,
                                                   engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                   const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                   double planetRadiusMeters,
                                                   const engine::surfaceExplorer::SurfaceRelief& relief,
                                                   std::vector<PoseType>& posesOut) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::planetColumns;

    const auto& grid = *columns.grid;
    auto& fields = planetary.processFields;
    constexpr double baseElevationMeters = 600.0;
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double areaSquareMeters = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        columns.elevationMeters[cellIndex] = baseElevationMeters;
        columns.crustalTotalThicknessMeters[cellIndex] = 35'000.0;
        columns.surfaceTemperatureKelvin[cellIndex] = 296.0;
        columns.brittleDamage[cellIndex] = 0.04;
        columns.felsicMassKilograms[cellIndex] =
            areaSquareMeters * referenceFelsicDensityKilogramsPerCubicMeter * 24'000.0;
        columns.basaltMassKilograms[cellIndex] =
            areaSquareMeters * referenceBasaltDensityKilogramsPerCubicMeter * 11'000.0;
        columns.coarseSiliciclasticMassKilograms[cellIndex] =
            areaSquareMeters * coarseSiliciclasticDensityKilogramsPerCubicMeter * 165.0;
        columns.fineSiliciclasticMassKilograms[cellIndex] =
            areaSquareMeters * fineSiliciclasticDensityKilogramsPerCubicMeter * 135.0;
        columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] =
            (areaSquareMeters * carbonateRockDensityKilogramsPerCubicMeter * 95.0) /
            stoichiometricCarbonateMassPerCarbonDioxideMass;
        columns.sedimentLithificationFraction[cellIndex] = 0.88;
        columns.soilRegolithMassKilograms[cellIndex] =
            areaSquareMeters * soilRegolithDensityKilogramsPerCubicMeter * 0.35;
        columns.vegetationCarbonMassKilograms[cellIndex] = areaSquareMeters * 0.14;
        columns.waterMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceMassKilograms[cellIndex] = 0.0;
        planetary.cellElevationsMeters[cellIndex] = baseElevationMeters;
        planetary.cellColumns[cellIndex] = makeSurfaceVoxelColumn(baseElevationMeters);
        planetary.cellSurfaceTemperaturesKelvin[cellIndex] = 296.0f;
        planetary.cellPlasticDamages[cellIndex] = 0.04f;
        planetary.cellSlopeMagnitudes[cellIndex] = 0.01f;
        planetary.hydrosphere.cellWaterDepthMeters[cellIndex] = 0.0f;
        planetary.hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] = baseElevationMeters;
        fields.deformation.felsicSilicateFraction[cellIndex] = 0.68f;
        fields.deformation.crustalThicknessMeters[cellIndex] = 35'000.0f;
        fields.deformation.maximumIncidentEdgeDamage[cellIndex] = 0.04f;
        fields.cellCoarseSiliciclasticThicknessMeters[cellIndex] = 165.0f;
        fields.cellFineSiliciclasticThicknessMeters[cellIndex] = 135.0f;
        fields.cellCarbonateThicknessMeters[cellIndex] = 95.0f;
        fields.cellSedimentLithificationFraction[cellIndex] = 0.88f;
        fields.cellGlacialErosionDepthMeters[cellIndex] = 0.0f;
        fields.cellSoilThicknessMeters[cellIndex] = 0.35f;
        fields.cellVegetationBiomassKilogramsPerSquareMeter[cellIndex] = 0.14f;
        fields.drainage.budykoAridityIndex[cellIndex] = 2.4f;
        fields.drainage.runoffDischargeCubicMetersPerSecond[cellIndex] = 85.0f;
    }
    refreshPlanetarySurfaceReliefBounds(planetary);

    const auto sampleElevation = [&](glm::dvec2 chartMeters) noexcept {
        return sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, chartMeters);
    };

    // 1. Locate the deepest Inner Gorge channel point, plateau rim elevation, and a downstream meander bend.
    glm::dvec2 gorgeCenterChart{0.0, 0.0};
    double gorgeFloorElevationMeters = std::numeric_limits<double>::infinity();
    double plateauElevationMeters = -std::numeric_limits<double>::infinity();
    for (int southMeters = -5'200; southMeters <= 5'200; southMeters += 200) {
        for (int eastMeters = -5'200; eastMeters <= 5'200; eastMeters += 200) {
            const glm::dvec2 probeChart{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const double elevationMeters = sampleElevation(probeChart);
            plateauElevationMeters = std::max(plateauElevationMeters, elevationMeters);
            if (elevationMeters < gorgeFloorElevationMeters) {
                gorgeFloorElevationMeters = elevationMeters;
                gorgeCenterChart = probeChart;
            }
        }
    }
    glm::dvec2 gorgeDownstreamChart = gorgeCenterChart + glm::dvec2{2'000.0, 0.0};
    double bestDownstreamElevationMeters = std::numeric_limits<double>::infinity();
    for (int southMeters = -3'200; southMeters <= 3'200; southMeters += 200) {
        for (int eastMeters = -3'200; eastMeters <= 3'200; eastMeters += 200) {
            const glm::dvec2 candidateChart =
                gorgeCenterChart + glm::dvec2{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const double distanceMeters = glm::length(candidateChart - gorgeCenterChart);
            if (distanceMeters < 1'600.0 || distanceMeters > 3'200.0) {
                continue;
            }
            const double elevationMeters = sampleElevation(candidateChart);
            if (elevationMeters < bestDownstreamElevationMeters) {
                bestDownstreamElevationMeters = elevationMeters;
                gorgeDownstreamChart = candidateChart;
            }
        }
    }
    const glm::dvec2 gorgeLookTargetChart = gorgeCenterChart * 0.22 + gorgeDownstreamChart * 0.78;
    const glm::dvec2 gorgeAxisUnit = glm::normalize(gorgeDownstreamChart - gorgeCenterChart);

    // 2. Locate a high flat plateau rim promontory aimed diagonally DOWN the meandering gorge & stepped buttes!
    glm::dvec2 rimOverlookChart = gorgeCenterChart - gorgeAxisUnit * 1'200.0 + glm::dvec2{800.0, 0.0};
    double bestRimScore = -std::numeric_limits<double>::infinity();
    for (int southMeters = -3'200; southMeters <= 3'200; southMeters += 160) {
        for (int eastMeters = -3'200; eastMeters <= 3'200; eastMeters += 160) {
            const glm::dvec2 candidateChart =
                gorgeCenterChart + glm::dvec2{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const double distanceToGorgeMeters = glm::length(candidateChart - gorgeCenterChart);
            if (distanceToGorgeMeters < 850.0 || distanceToGorgeMeters > 2'600.0) {
                continue;
            }
            const double groundMeters = sampleElevation(candidateChart);
            if (groundMeters < plateauElevationMeters - 38.0) {
                continue;
            }
            const glm::dvec2 towardTarget = glm::normalize(gorgeLookTargetChart - candidateChart);
            const glm::dvec2 towardGorge = glm::normalize(gorgeCenterChart - candidateChart);
            const double alignmentAlongGorge = glm::dot(towardTarget, gorgeAxisUnit);
            const double dropTowardGorgeMeters = groundMeters - sampleElevation(candidateChart + towardGorge * 320.0);
            if (dropTowardGorgeMeters < 45.0 || alignmentAlongGorge < 0.15 ||
                !hasUnobstructedCanyonSightline(relief, explorer, planetRadiusMeters, candidateChart,
                                                groundMeters + 38.0, gorgeLookTargetChart,
                                                gorgeFloorElevationMeters + 160.0)) {
                continue;
            }
            const double score =
                dropTowardGorgeMeters + 260.0 * alignmentAlongGorge - 0.04 * std::abs(distanceToGorgeMeters - 1'400.0);
            if (score > bestRimScore) {
                bestRimScore = score;
                rimOverlookChart = candidateChart;
            }
        }
    }
    const glm::dvec2 rimForward = glm::normalize(gorgeLookTargetChart - rimOverlookChart);
    const double rimYawRadians = std::atan2(rimForward.x, -rimForward.y);

    // 3. Locate an open Tonto Platform brink looking diagonally along the dark Inner Gorge up at full 500 m cliffs!
    glm::dvec2 innerVantageChart = gorgeCenterChart + glm::dvec2{260.0, 0.0};
    double innerVantageElevationMeters = gorgeFloorElevationMeters + 175.0;
    double bestInnerScore = -std::numeric_limits<double>::infinity();
    for (int southMeters = -900; southMeters <= 900; southMeters += 75) {
        for (int eastMeters = -900; eastMeters <= 900; eastMeters += 75) {
            const glm::dvec2 candidateChart =
                gorgeCenterChart + glm::dvec2{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const double groundMeters = sampleElevation(candidateChart);
            const double heightAboveFloorMeters = groundMeters - gorgeFloorElevationMeters;
            if (heightAboveFloorMeters < 140.0 || heightAboveFloorMeters > 225.0 ||
                !hasUnobstructedCanyonSightline(relief, explorer, planetRadiusMeters, candidateChart,
                                                groundMeters + 50.0, gorgeLookTargetChart,
                                                gorgeFloorElevationMeters + 260.0)) {
                continue;
            }
            const double score = -std::abs(heightAboveFloorMeters - 180.0) -
                                 0.04 * std::abs(glm::length(candidateChart - gorgeCenterChart) - 340.0);
            if (score > bestInnerScore) {
                bestInnerScore = score;
                innerVantageChart = candidateChart;
                innerVantageElevationMeters = groundMeters;
            }
        }
    }
    glm::dvec2 innerCliffTargetChart = gorgeLookTargetChart;
    double bestCliffScore = -std::numeric_limits<double>::infinity();
    for (int southMeters = -2'100; southMeters <= 2'100; southMeters += 140) {
        for (int eastMeters = -2'100; eastMeters <= 2'100; eastMeters += 140) {
            const glm::dvec2 candidateChart =
                innerVantageChart + glm::dvec2{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const double distanceMeters = glm::length(candidateChart - innerVantageChart);
            if (distanceMeters < 1'100.0 || distanceMeters > 1'950.0) {
                continue;
            }
            const double targetElevationMeters = sampleElevation(candidateChart);
            if (targetElevationMeters < plateauElevationMeters - 40.0 ||
                !hasUnobstructedCanyonSightline(relief, explorer, planetRadiusMeters, innerVantageChart,
                                                innerVantageElevationMeters + 50.0, candidateChart,
                                                targetElevationMeters - 120.0)) {
                continue;
            }
            const glm::dvec2 candidateDirection = glm::normalize(candidateChart - innerVantageChart);
            const double gorgeDepthCrossing =
                targetElevationMeters - sampleElevation(0.45 * innerVantageChart + 0.55 * candidateChart);
            const double score = gorgeDepthCrossing + 180.0 * std::abs(glm::dot(candidateDirection, gorgeAxisUnit)) -
                                 0.10 * std::abs(distanceMeters - 1'480.0);
            if (score > bestCliffScore) {
                bestCliffScore = score;
                innerCliffTargetChart = candidateChart;
            }
        }
    }
    const glm::dvec2 innerForward = glm::normalize(innerCliffTargetChart - innerVantageChart);
    const double innerYawRadians = std::atan2(innerForward.x, -innerForward.y);

    // True golden-hour cross-canyon sunlight (~34 deg) sculpting crimson Redwall, terracotta Supai, cream rim & river.
    const glm::dvec2 canyonCrossAxis = glm::normalize(glm::dvec2{-gorgeAxisUnit.y, gorgeAxisUnit.x});
    const glm::dvec3 canyonGoldenSunLocal = glm::normalize(glm::dvec3{
        -gorgeAxisUnit.x * 0.52 - canyonCrossAxis.x * 0.64, 0.56, -gorgeAxisUnit.y * 0.52 - canyonCrossAxis.y * 0.64});
    const glm::dvec2 innerCrossSun = glm::normalize(glm::dvec2{-innerForward.y, innerForward.x});
    const glm::dvec3 innerSunLocal = glm::normalize(glm::dvec3{-innerForward.x * 0.52 - innerCrossSun.x * 0.62, 0.58,
                                                               -innerForward.y * 0.52 - innerCrossSun.y * 0.62});
    const glm::dvec2 aerialChart = rimOverlookChart - rimForward * 1'450.0 + canyonCrossAxis * 350.0;
    const glm::dvec2 aerialForward = glm::normalize(gorgeLookTargetChart - aerialChart);
    const double aerialYawRadians = std::atan2(aerialForward.x, -aerialForward.y);
    posesOut = {
        PoseType{.suffix = "rim_overlook",
                 .altitudeMeters = 38.0,
                 .yawRadians = rimYawRadians,
                 .pitchRadians = -0.17,
                 .chartMeters = rimOverlookChart,
                 .sunDirectionLocal = canyonGoldenSunLocal},
        PoseType{.suffix = "inner_gorge",
                 .altitudeMeters = 52.0,
                 .yawRadians = innerYawRadians,
                 .pitchRadians = 0.09,
                 .chartMeters = innerVantageChart,
                 .sunDirectionLocal = innerSunLocal},
        PoseType{.suffix = "aerial_plateau",
                 .altitudeMeters = 800.0,
                 .yawRadians = aerialYawRadians,
                 .pitchRadians = -0.27,
                 .chartMeters = aerialChart,
                 .sunDirectionLocal = canyonGoldenSunLocal},
    };
}

} // namespace derivean::application::test
