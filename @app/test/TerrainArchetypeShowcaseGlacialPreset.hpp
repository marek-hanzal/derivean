#pragma once

#include "TerrainArchetypeShowcasePresets.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::application::test {

[[nodiscard]] inline bool hasUnobstructedGlacialSightline(const engine::surfaceExplorer::SurfaceRelief& relief,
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

[[nodiscard]] inline bool hasOpenForegroundPanorama(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                    const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                    double planetRadiusMeters, glm::dvec2 cameraChart,
                                                    double cameraElevationMeters, glm::dvec2 forwardUnit) noexcept {
    const glm::dvec2 rightUnit{-forwardUnit.y, forwardUnit.x};
    for (const double sideSlope : {-0.45, -0.22, 0.0, 0.22, 0.45}) {
        const glm::dvec2 rayUnit = glm::normalize(forwardUnit + rightUnit * sideSlope);
        for (const double distanceMeters : {140.0, 320.0, 560.0}) {
            const double groundMeters = sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters,
                                                                              cameraChart + rayUnit * distanceMeters);
            if (groundMeters > cameraElevationMeters - 18.0) {
                return false;
            }
        }
    }
    return true;
}

template <typename PoseType>
inline void populateGlacialIcefieldShowcasePreset(simulation::planetColumns::PlanetColumns& columns,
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
    constexpr double baseElevationMeters = 450.0;
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double areaSquareMeters = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        columns.elevationMeters[cellIndex] = baseElevationMeters;
        columns.crustalTotalThicknessMeters[cellIndex] = 36'000.0;
        columns.surfaceTemperatureKelvin[cellIndex] = 258.0;
        columns.brittleDamage[cellIndex] = 0.22;
        columns.felsicMassKilograms[cellIndex] =
            areaSquareMeters * referenceFelsicDensityKilogramsPerCubicMeter * 22'500.0;
        columns.basaltMassKilograms[cellIndex] =
            areaSquareMeters * referenceBasaltDensityKilogramsPerCubicMeter * 12'500.0;
        columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] =
            (areaSquareMeters * carbonateRockDensityKilogramsPerCubicMeter * 12.0) /
            stoichiometricCarbonateMassPerCarbonDioxideMass;
        columns.coarseSiliciclasticMassKilograms[cellIndex] = 0.0;
        columns.fineSiliciclasticMassKilograms[cellIndex] = 0.0;
        columns.sedimentLithificationFraction[cellIndex] = 0.20;
        columns.glacialErosionDepthMeters[cellIndex] = 280.0;
        columns.soilRegolithMassKilograms[cellIndex] = 0.0;
        columns.vegetationCarbonMassKilograms[cellIndex] = 0.0;
        columns.waterMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceFraction[cellIndex] = 0.92;
        columns.surfaceIceMassKilograms[cellIndex] = areaSquareMeters * 45'000.0;
        planetary.cellElevationsMeters[cellIndex] = baseElevationMeters;
        planetary.cellColumns[cellIndex] = makeSurfaceVoxelColumn(baseElevationMeters);
        planetary.cellSurfaceTemperaturesKelvin[cellIndex] = 258.0f;
        planetary.cellPlasticDamages[cellIndex] = 0.22f;
        planetary.cellSlopeMagnitudes[cellIndex] = 0.06f;
        planetary.hydrosphere.cellWaterDepthMeters[cellIndex] = 0.0f;
        planetary.hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] = baseElevationMeters;
        planetary.hydrosphere.cellSurfaceIceFraction[cellIndex] = 0.92f;
        fields.deformation.felsicSilicateFraction[cellIndex] = 0.62f;
        fields.deformation.crustalThicknessMeters[cellIndex] = 36'000.0f;
        fields.deformation.maximumIncidentEdgeDamage[cellIndex] = 0.22f;
        fields.cellCoarseSiliciclasticThicknessMeters[cellIndex] = 0.0f;
        fields.cellFineSiliciclasticThicknessMeters[cellIndex] = 0.0f;
        fields.cellCarbonateThicknessMeters[cellIndex] = 12.0f;
        fields.cellGlacialErosionDepthMeters[cellIndex] = 280.0f;
        fields.cellSoilThicknessMeters[cellIndex] = 0.0f;
        fields.cellVegetationBiomassKilogramsPerSquareMeter[cellIndex] = 0.0f;
        fields.drainage.equilibriumSnowIceFraction[cellIndex] = 0.92f;
        fields.drainage.equilibriumGlacierFraction[cellIndex] = 0.92f;
    }
    refreshPlanetarySurfaceReliefBounds(planetary);

    const auto sampleGlacialPoint = [&](glm::dvec2 chartMeters) noexcept {
        const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(
            explorer, {chartMeters.x / planetRadiusMeters, 1.0, chartMeters.y / planetRadiusMeters}));
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        const WorldArchetypeContext context = sampleWorldArchetypeContextDirect(
            relief, core::Vector3Double{direction.x, direction.y, direction.z}, planetRadiusMeters, triangleHint);
        const auto basis = engine::terrainArchetypes::detail::buildGlobalSeededRotationBasis(context.planetSeed ^
                                                                                             0x474C414349414C31ULL);
        const auto frames = engine::terrainArchetypes::detail::buildGlobalIcosahedralAxisFrames(context.planetSeed ^
                                                                                                0x474C414349414C32ULL);
        return engine::terrainArchetypes::detail::evaluateGlacialCryospherePoint(
            core::Vector3Double{direction.x, direction.y, direction.z}, context, 2.0, basis, frames);
    };
    const auto sampleElevation = [&](glm::dvec2 chartMeters) noexcept {
        return sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, chartMeters);
    };
    glm::dvec2 heroNunatakChart{0.0, 0.0};
    double heroNunatakElevationMeters = -std::numeric_limits<double>::infinity();
    for (int southMeters = -5'600; southMeters <= 5'600; southMeters += 200) {
        for (int eastMeters = -5'600; eastMeters <= 5'600; eastMeters += 200) {
            const glm::dvec2 probeChart{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const auto glacialSample = sampleGlacialPoint(probeChart);
            const double elevationMeters = baseElevationMeters + glacialSample.reliefMeters;
            if (glacialSample.nunatakExposure > 0.50 && elevationMeters > heroNunatakElevationMeters) {
                heroNunatakElevationMeters = elevationMeters;
                heroNunatakChart = probeChart;
            }
        }
    }

    // 2. Locate a crevasse-rich glacier tongue vantage beside a sinuous medial moraine looking toward the hero nunatak.
    glm::dvec2 tongueVantageChart = heroNunatakChart + glm::dvec2{1'800.0, 0.0};
    double tongueVantageElevationMeters = baseElevationMeters + 60.0;
    double bestTongueScore = -std::numeric_limits<double>::infinity();
    for (int southMeters = -3'600; southMeters <= 3'600; southMeters += 120) {
        for (int eastMeters = -3'600; eastMeters <= 3'600; eastMeters += 120) {
            const glm::dvec2 candidateChart =
                heroNunatakChart + glm::dvec2{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const double distanceMeters = glm::length(candidateChart - heroNunatakChart);
            if (distanceMeters < 1'350.0 || distanceMeters > 3'200.0) {
                continue;
            }
            const auto glacialSample = sampleGlacialPoint(candidateChart);
            if (glacialSample.combinedWallCoordinate > 0.52 || glacialSample.medialMoraineWeight > 0.30) {
                continue;
            }
            const glm::dvec2 toNunatak = glm::normalize(heroNunatakChart - candidateChart);
            const glm::dvec2 sideAxis{-toNunatak.y, toNunatak.x};
            double foregroundCrevasseSum = 0.0;
            double foregroundMoraineMax = 0.0;
            for (int probe = 1; probe <= 6; ++probe) {
                const glm::dvec2 ahead = candidateChart + toNunatak * (48.0 * static_cast<double>(probe));
                const auto aheadCenter = sampleGlacialPoint(ahead);
                const auto aheadLeft = sampleGlacialPoint(ahead + sideAxis * 85.0);
                const auto aheadRight = sampleGlacialPoint(ahead - sideAxis * 85.0);
                foregroundCrevasseSum += std::max({aheadCenter.crevasseDepthFraction, aheadLeft.crevasseDepthFraction,
                                                   aheadRight.crevasseDepthFraction});
                foregroundMoraineMax = std::max({foregroundMoraineMax, aheadCenter.medialMoraineWeight,
                                                 aheadLeft.medialMoraineWeight, aheadRight.medialMoraineWeight});
            }
            const double groundMeters = sampleElevation(candidateChart);
            if (!hasUnobstructedGlacialSightline(relief, explorer, planetRadiusMeters, candidateChart,
                                                 groundMeters + 26.0, heroNunatakChart,
                                                 heroNunatakElevationMeters - 130.0)) {
                continue;
            }
            const double score = 280.0 * foregroundCrevasseSum + 440.0 * foregroundMoraineMax -
                                 0.08 * std::abs(distanceMeters - 2'150.0) -
                                 120.0 * glacialSample.combinedWallCoordinate;
            if (score > bestTongueScore) {
                bestTongueScore = score;
                tongueVantageChart = candidateChart;
                tongueVantageElevationMeters = groundMeters;
            }
        }
    }
    const glm::dvec2 tongueForward = glm::normalize(heroNunatakChart - tongueVantageChart);
    const double tongueYawRadians = std::atan2(tongueForward.x, -tongueForward.y);
    glm::dvec2 overlookChart =
        tongueVantageChart - tongueForward * 650.0 + glm::dvec2{-tongueForward.y, tongueForward.x} * 780.0;
    const glm::dvec2 overlookTargetChart = tongueVantageChart * 0.45 + heroNunatakChart * 0.55;
    double bestOverlookScore = -std::numeric_limits<double>::infinity();
    for (int southMeters = -3'000; southMeters <= 3'000; southMeters += 150) {
        for (int eastMeters = -3'000; eastMeters <= 3'000; eastMeters += 150) {
            const glm::dvec2 candidateChart =
                tongueVantageChart + glm::dvec2{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const double distanceToTarget = glm::length(candidateChart - overlookTargetChart);
            if (distanceToTarget < 1'350.0 || distanceToTarget > 3'100.0) {
                continue;
            }
            const double groundMeters = sampleElevation(candidateChart);
            const double heightAboveFloorMeters = groundMeters - tongueVantageElevationMeters;
            if (heightAboveFloorMeters < 110.0 || heightAboveFloorMeters > 235.0) {
                continue;
            }
            const glm::dvec2 forwardCandidate = glm::normalize(overlookTargetChart - candidateChart);
            const double cameraElevationMeters = groundMeters + 58.0;
            if (!hasUnobstructedGlacialSightline(relief, explorer, planetRadiusMeters, candidateChart,
                                                 cameraElevationMeters, overlookTargetChart,
                                                 tongueVantageElevationMeters + 45.0) ||
                !hasOpenForegroundPanorama(relief, explorer, planetRadiusMeters, candidateChart, cameraElevationMeters,
                                           forwardCandidate)) {
                continue;
            }
            const double score = 260.0 * glm::dot(forwardCandidate, tongueForward) -
                                 std::abs(heightAboveFloorMeters - 165.0) - 0.04 * std::abs(distanceToTarget - 2'100.0);
            if (score > bestOverlookScore) {
                bestOverlookScore = score;
                overlookChart = candidateChart;
            }
        }
    }
    const glm::dvec2 overlookForward = glm::normalize(overlookTargetChart - overlookChart);
    const double overlookYawRadians = std::atan2(overlookForward.x, -overlookForward.y);

    const glm::dvec2 tongueCrossAxis = glm::normalize(glm::dvec2{-tongueForward.y, tongueForward.x});
    const glm::dvec3 arcticCrossSunLocal = glm::normalize(glm::dvec3{
        tongueCrossAxis.x * 0.78 - tongueForward.x * 0.34, 0.44, tongueCrossAxis.y * 0.78 - tongueForward.y * 0.34});
    const glm::dvec2 overlookCrossAxis = glm::normalize(glm::dvec2{-overlookForward.y, overlookForward.x});
    const glm::dvec3 overlookSunLocal =
        glm::normalize(glm::dvec3{overlookCrossAxis.x * 0.76 - overlookForward.x * 0.38, 0.44,
                                  overlookCrossAxis.y * 0.76 - overlookForward.y * 0.38});
    const glm::dvec2 aerialChart = tongueVantageChart - tongueForward * 1'600.0 + tongueCrossAxis * 550.0;
    const glm::dvec2 aerialForward = glm::normalize(overlookTargetChart - aerialChart);
    const double aerialYawRadians = std::atan2(aerialForward.x, -aerialForward.y);
    posesOut = {
        PoseType{.suffix = "crevasse_tongue",
                 .altitudeMeters = 26.0,
                 .yawRadians = tongueYawRadians,
                 .pitchRadians = 0.02,
                 .chartMeters = tongueVantageChart,
                 .sunDirectionLocal = arcticCrossSunLocal},
        PoseType{.suffix = "nunatak_overlook",
                 .altitudeMeters = 58.0,
                 .yawRadians = overlookYawRadians,
                 .pitchRadians = -0.14,
                 .chartMeters = overlookChart,
                 .sunDirectionLocal = overlookSunLocal},
        PoseType{.suffix = "aerial_icefield",
                 .altitudeMeters = 780.0,
                 .yawRadians = aerialYawRadians,
                 .pitchRadians = -0.24,
                 .chartMeters = aerialChart,
                 .sunDirectionLocal = arcticCrossSunLocal},
    };
}

} // namespace derivean::application::test
