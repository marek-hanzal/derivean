// Cohesive jointed-arenite pillar showcase preset (291 lines): populates a uniform quartz-arenite plateau fixture and
// locates escarpment-backed pillar massif chasm, flat-crowned summit, and aerial rock-city verification camera poses.
#pragma once

#include "TerrainArchetypeShowcasePresets.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"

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

[[nodiscard]] inline bool hasClearChasmCorridor(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                double planetRadiusMeters, glm::dvec2 cameraChart,
                                                double floorElevationMeters, glm::dvec2 forwardUnit,
                                                double corridorLengthMeters) noexcept {
    for (double distanceMeters = 6.0; distanceMeters <= corridorLengthMeters; distanceMeters += 6.0) {
        if (sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters,
                                                  cameraChart + forwardUnit * distanceMeters) >
            floorElevationMeters + 5.0) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool hasUnobstructedPillarOverlook(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                        const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                        double planetRadiusMeters, glm::dvec2 cameraChart,
                                                        double cameraElevationMeters, glm::dvec2 forwardUnit) noexcept {
    const glm::dvec2 rightUnit{-forwardUnit.y, forwardUnit.x};
    for (const double lateralSlope : {-0.30, 0.0, 0.30}) {
        const glm::dvec2 rayUnit = glm::normalize(forwardUnit + rightUnit * lateralSlope);
        for (const double distanceMeters : {14.0, 30.0, 52.0}) {
            if (sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters,
                                                      cameraChart + rayUnit * distanceMeters) >
                cameraElevationMeters - 3.0) {
                return false;
            }
        }
    }
    return true;
}

template <typename PoseType>
inline void populateJointedArenitePillarShowcasePreset(simulation::planetColumns::PlanetColumns& columns,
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
        columns.crustalTotalThicknessMeters[cellIndex] = 34'000.0;
        columns.surfaceTemperatureKelvin[cellIndex] = 286.0;
        columns.brittleDamage[cellIndex] = 0.18;
        columns.felsicMassKilograms[cellIndex] =
            areaSquareMeters * referenceFelsicDensityKilogramsPerCubicMeter * 24'000.0;
        columns.basaltMassKilograms[cellIndex] =
            areaSquareMeters * referenceBasaltDensityKilogramsPerCubicMeter * 10'000.0;
        columns.coarseSiliciclasticMassKilograms[cellIndex] =
            areaSquareMeters * coarseSiliciclasticDensityKilogramsPerCubicMeter * 165.0;
        columns.fineSiliciclasticMassKilograms[cellIndex] =
            areaSquareMeters * fineSiliciclasticDensityKilogramsPerCubicMeter * 28.0;
        columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] =
            (areaSquareMeters * carbonateRockDensityKilogramsPerCubicMeter * 10.0) /
            stoichiometricCarbonateMassPerCarbonDioxideMass;
        columns.sedimentLithificationFraction[cellIndex] = 0.88;
        columns.soilRegolithMassKilograms[cellIndex] =
            areaSquareMeters * soilRegolithDensityKilogramsPerCubicMeter * 0.45;
        columns.vegetationCarbonMassKilograms[cellIndex] = areaSquareMeters * 0.55;
        planetary.cellElevationsMeters[cellIndex] = baseElevationMeters;
        planetary.cellColumns[cellIndex] = makeSurfaceVoxelColumn(baseElevationMeters);
        planetary.cellSurfaceTemperaturesKelvin[cellIndex] = 286.0f;
        planetary.cellPlasticDamages[cellIndex] = 0.18f;
        planetary.cellSlopeMagnitudes[cellIndex] = 0.04f;
        planetary.hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] = baseElevationMeters;
        fields.deformation.felsicSilicateFraction[cellIndex] = 0.70f;
        fields.deformation.crustalThicknessMeters[cellIndex] = 34'000.0f;
        fields.deformation.maximumIncidentEdgeDamage[cellIndex] = 0.18f;
        fields.cellCoarseSiliciclasticThicknessMeters[cellIndex] = 165.0f;
        fields.cellFineSiliciclasticThicknessMeters[cellIndex] = 28.0f;
        fields.cellCarbonateThicknessMeters[cellIndex] = 10.0f;
        fields.cellSedimentLithificationFraction[cellIndex] = 0.88f;
        fields.cellSoilThicknessMeters[cellIndex] = 0.45f;
        fields.cellVegetationBiomassKilogramsPerSquareMeter[cellIndex] = 0.55f;
        fields.drainage.budykoAridityIndex[cellIndex] = 0.95f;
        fields.drainage.runoffDischargeCubicMetersPerSecond[cellIndex] = 35.0f;
    }
    refreshPlanetarySurfaceReliefBounds(planetary);

    struct PillarPresetProbe {
        engine::terrainArchetypes::detail::JointedArenitePointSample point{};
        double pillarArchetypeWeight = 0.0;
    };

    const auto samplePillarProbe = [&](glm::dvec2 chartMeters) noexcept {
        const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(
            explorer, {chartMeters.x / planetRadiusMeters, 1.0, chartMeters.y / planetRadiusMeters}));
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        const WorldArchetypeContext context = sampleWorldArchetypeContextDirect(
            relief, core::Vector3Double{direction.x, direction.y, direction.z}, planetRadiusMeters, triangleHint);
        const engine::multiscaleField::MultiscaleFieldContext multiscaleContext =
            evaluateWorldArchetypeMultiscaleField(context);
        const RegionalArchetypeWeights weights = evaluateRegionalArchetype(context, multiscaleContext, {}, false);
        const auto basis = engine::terrainArchetypes::detail::buildGlobalSeededRotationBasis(context.planetSeed ^
                                                                                             0x4152454E49544531ULL);
        const auto frames = engine::terrainArchetypes::detail::buildGlobalIcosahedralAxisFrames(context.planetSeed ^
                                                                                                0x4152454E49544532ULL);
        return PillarPresetProbe{
            .point = engine::terrainArchetypes::detail::evaluateJointedArenitePoint(
                core::Vector3Double{direction.x, direction.y, direction.z}, context, 1.0, basis, frames,
                &multiscaleContext),
            .pillarArchetypeWeight = static_cast<double>(
                weights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::JointedArenitePillarField)]),
        };
    };
    const auto samplePillarPoint = [&](glm::dvec2 chartMeters) noexcept {
        return samplePillarProbe(chartMeters).point;
    };
    const auto sampleElevation = [&](glm::dvec2 chartMeters) noexcept {
        return sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, chartMeters);
    };
    glm::dvec2 massifCenterChart{0.0, 0.0};
    double bestMassifCoreScore = -std::numeric_limits<double>::infinity();
    for (int southMeters = -5'400; southMeters <= 5'400; southMeters += 180) {
        for (int eastMeters = -5'400; eastMeters <= 5'400; eastMeters += 180) {
            const glm::dvec2 probeChart{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const PillarPresetProbe probe = samplePillarProbe(probeChart);
            if (probe.pillarArchetypeWeight < 0.92) {
                continue;
            }
            const double score =
                probe.point.massifClusterMask + 0.50 * probe.pillarArchetypeWeight - 0.00008 * glm::length(probeChart);
            if (score > bestMassifCoreScore) {
                bestMassifCoreScore = score;
                massifCenterChart = probeChart;
            }
        }
    }
    glm::dvec2 chasmCameraChart = massifCenterChart, chasmForwardUnit{0.0, -1.0};
    double bestChasmScore = -std::numeric_limits<double>::infinity();
    for (int southOffset = -260; southOffset <= 260; southOffset += 12) {
        for (int eastOffset = -260; eastOffset <= 260; eastOffset += 12) {
            const glm::dvec2 candidateChart =
                massifCenterChart + glm::dvec2{static_cast<double>(eastOffset), static_cast<double>(southOffset)};
            const PillarPresetProbe centerProbe = samplePillarProbe(candidateChart);
            const auto& centerSample = centerProbe.point;
            if (centerProbe.pillarArchetypeWeight < 0.90 || centerSample.massifClusterMask < 0.85 ||
                centerSample.heightAboveChasmFloorMeters > 1.2) {
                continue;
            }
            const double floorElevationMeters = sampleElevation(candidateChart);
            for (int angleStep = 0; angleStep < 12; ++angleStep) {
                const double angleRadians = static_cast<double>(angleStep) * (std::numbers::pi / 6.0);
                const glm::dvec2 forward{std::cos(angleRadians), std::sin(angleRadians)};
                const glm::dvec2 right{-forward.y, forward.x};
                if (samplePillarPoint(candidateChart - right * 4.5).heightAboveChasmFloorMeters > 3.0 ||
                    samplePillarPoint(candidateChart + right * 4.5).heightAboveChasmFloorMeters > 3.0 ||
                    !hasClearChasmCorridor(relief, explorer, planetRadiusMeters, candidateChart, floorElevationMeters,
                                           forward, 48.0)) {
                    continue;
                }
                const double leftNear =
                    samplePillarPoint(candidateChart + forward * 28.0 - right * 23.0).heightAboveChasmFloorMeters;
                const double rightNear =
                    samplePillarPoint(candidateChart + forward * 28.0 + right * 23.0).heightAboveChasmFloorMeters;
                const double leftMid =
                    samplePillarPoint(candidateChart + forward * 66.0 - right * 25.0).heightAboveChasmFloorMeters;
                const double rightMid =
                    samplePillarPoint(candidateChart + forward * 66.0 + right * 25.0).heightAboveChasmFloorMeters;
                if (leftNear < 44.0 || rightNear < 44.0 || leftMid < 38.0 || rightMid < 38.0) {
                    continue;
                }
                const double farTower = samplePillarPoint(candidateChart + forward * 112.0).heightAboveChasmFloorMeters;
                const double score = std::min(leftNear, rightNear) + std::min(leftMid, rightMid) + 0.70 * farTower -
                                     18.0 * centerSample.heightAboveChasmFloorMeters;
                if (score > bestChasmScore) {
                    bestChasmScore = score;
                    chasmCameraChart = candidateChart;
                    chasmForwardUnit = forward;
                }
            }
        }
    }
    const double chasmYawRadians = std::atan2(chasmForwardUnit.x, -chasmForwardUnit.y);

    // 3. Pose 2 (pillar_summits): High perched vantage looking across broad flat-crowned cathedral towers & chasms.
    glm::dvec2 summitCameraChart = massifCenterChart;
    double summitGroundElevationMeters = baseElevationMeters + 75.0;
    double bestSummitHeightMeters = -std::numeric_limits<double>::infinity();
    for (int southOffset = -260; southOffset <= 260; southOffset += 16) {
        for (int eastOffset = -260; eastOffset <= 260; eastOffset += 16) {
            const glm::dvec2 candidateChart =
                massifCenterChart + glm::dvec2{static_cast<double>(eastOffset), static_cast<double>(southOffset)};
            const PillarPresetProbe probe = samplePillarProbe(candidateChart);
            const auto& sample = probe.point;
            if (probe.pillarArchetypeWeight >= 0.90 && sample.massifClusterMask >= 0.85 &&
                sample.heightAboveChasmFloorMeters > bestSummitHeightMeters) {
                bestSummitHeightMeters = sample.heightAboveChasmFloorMeters;
                summitCameraChart = candidateChart;
                summitGroundElevationMeters = sampleElevation(candidateChart);
            }
        }
    }
    glm::dvec2 summitForwardUnit = chasmForwardUnit;
    double bestSkylineScore = -std::numeric_limits<double>::infinity();
    for (int angleStep = 0; angleStep < 16; ++angleStep) {
        const double angleRadians = static_cast<double>(angleStep) * (std::numbers::pi / 8.0);
        const glm::dvec2 forward{std::cos(angleRadians), std::sin(angleRadians)};
        if (!hasUnobstructedPillarOverlook(relief, explorer, planetRadiusMeters, summitCameraChart,
                                           summitGroundElevationMeters + 18.0, forward)) {
            continue;
        }
        double minRelief = 999.0, maxRelief = 0.0, massifSum = 0.0;
        for (double distanceMeters = 60.0; distanceMeters <= 280.0; distanceMeters += 24.0) {
            const auto ahead = samplePillarPoint(summitCameraChart + forward * distanceMeters);
            minRelief = std::min(minRelief, ahead.heightAboveChasmFloorMeters);
            maxRelief = std::max(maxRelief, ahead.heightAboveChasmFloorMeters);
            massifSum += ahead.massifClusterMask;
        }
        const double score = (maxRelief - minRelief) + 18.0 * massifSum;
        if (score > bestSkylineScore) {
            bestSkylineScore = score;
            summitForwardUnit = forward;
        }
    }
    const double summitYawRadians = std::atan2(summitForwardUnit.x, -summitForwardUnit.y);

    // 4. Pose 3 (aerial_rock_city): Sweeping golden-hour aerial vista over clustered sandstone fortresses & valleys.
    const glm::dvec2 aerialCrossUnit{-summitForwardUnit.y, summitForwardUnit.x};
    const glm::dvec2 aerialCameraChart = massifCenterChart - summitForwardUnit * 540.0 + aerialCrossUnit * 190.0;
    const glm::dvec2 aerialLookDirection =
        glm::normalize((massifCenterChart + summitForwardUnit * 220.0) - aerialCameraChart);
    const double aerialYawRadians = std::atan2(aerialLookDirection.x, -aerialLookDirection.y);

    const glm::dvec2 chasmCrossUnit{-chasmForwardUnit.y, chasmForwardUnit.x};
    const glm::dvec3 chasmGoldenSunLocal =
        glm::normalize(glm::dvec3{chasmCrossUnit.x * 0.42 + chasmForwardUnit.x * 0.56, 0.72,
                                  chasmCrossUnit.y * 0.42 + chasmForwardUnit.y * 0.56});
    const glm::dvec2 summitCrossUnit{-summitForwardUnit.y, summitForwardUnit.x};
    const glm::dvec3 goldenHourSideSunLocal =
        glm::normalize(glm::dvec3{summitCrossUnit.x * 0.82 - summitForwardUnit.x * 0.34, 0.44,
                                  summitCrossUnit.y * 0.82 - summitForwardUnit.y * 0.34});

    posesOut = {
        PoseType{.suffix = "chasm_labyrinth",
                 .altitudeMeters = 6.0,
                 .yawRadians = chasmYawRadians,
                 .pitchRadians = 0.19,
                 .chartMeters = chasmCameraChart,
                 .sunDirectionLocal = chasmGoldenSunLocal},
        PoseType{.suffix = "pillar_summits",
                 .altitudeMeters = 20.0,
                 .yawRadians = summitYawRadians,
                 .pitchRadians = -0.14,
                 .chartMeters = summitCameraChart,
                 .sunDirectionLocal = goldenHourSideSunLocal},
        PoseType{.suffix = "aerial_rock_city",
                 .altitudeMeters = 340.0,
                 .yawRadians = aerialYawRadians,
                 .pitchRadians = -0.29,
                 .chartMeters = aerialCameraChart,
                 .sunDirectionLocal = goldenHourSideSunLocal},
    };
}

} // namespace derivean::application::test
