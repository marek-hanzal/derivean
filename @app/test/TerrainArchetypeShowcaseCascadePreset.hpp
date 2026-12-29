#pragma once

#include "TerrainArchetypeShowcasePresets.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"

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

[[nodiscard]] inline bool hasUnobstructedCascadeSightline(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                          const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                          double planetRadiusMeters, glm::dvec2 cameraChart,
                                                          double cameraElevationMeters, glm::dvec2 targetChart,
                                                          double targetElevationMeters) noexcept {
    for (int stepIndex = 1; stepIndex <= 6; ++stepIndex) {
        const double fraction = static_cast<double>(stepIndex) / 7.0;
        const glm::dvec2 probeChart = cameraChart + fraction * (targetChart - cameraChart);
        const double rayElevationMeters = std::lerp(cameraElevationMeters, targetElevationMeters, fraction);
        if (sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, probeChart) >
            rayElevationMeters - 2.0) {
            return false;
        }
    }
    return true;
}

template <typename PoseType>
inline void populateCarbonateCascadeShowcasePreset(simulation::planetColumns::PlanetColumns& columns,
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
    constexpr double baseElevationMeters = 360.0;
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double areaSquareMeters = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        columns.elevationMeters[cellIndex] = baseElevationMeters;
        columns.crustalTotalThicknessMeters[cellIndex] = 34'000.0;
        columns.surfaceTemperatureKelvin[cellIndex] = 291.0;
        columns.brittleDamage[cellIndex] = 0.08;
        columns.felsicMassKilograms[cellIndex] =
            areaSquareMeters * referenceFelsicDensityKilogramsPerCubicMeter * 22'000.0;
        columns.basaltMassKilograms[cellIndex] =
            areaSquareMeters * referenceBasaltDensityKilogramsPerCubicMeter * 12'000.0;
        columns.coarseSiliciclasticMassKilograms[cellIndex] =
            areaSquareMeters * coarseSiliciclasticDensityKilogramsPerCubicMeter * 18.0;
        columns.fineSiliciclasticMassKilograms[cellIndex] =
            areaSquareMeters * fineSiliciclasticDensityKilogramsPerCubicMeter * 12.0;
        columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] =
            (areaSquareMeters * carbonateRockDensityKilogramsPerCubicMeter * 145.0) /
            stoichiometricCarbonateMassPerCarbonDioxideMass;
        columns.sedimentLithificationFraction[cellIndex] = 0.86;
        columns.soilRegolithMassKilograms[cellIndex] =
            areaSquareMeters * soilRegolithDensityKilogramsPerCubicMeter * 0.65;
        columns.crustalPoreFluidMassKilograms[cellIndex] = areaSquareMeters * 450.0;
        columns.vegetationCarbonMassKilograms[cellIndex] = areaSquareMeters * 0.72;
        columns.waterMassKilograms[cellIndex] = 0.0;
        columns.surfaceIceMassKilograms[cellIndex] = 0.0;
        planetary.cellElevationsMeters[cellIndex] = baseElevationMeters;
        planetary.cellColumns[cellIndex] = makeSurfaceVoxelColumn(baseElevationMeters);
        planetary.cellSurfaceTemperaturesKelvin[cellIndex] = 291.0f;
        planetary.cellPlasticDamages[cellIndex] = 0.08f;
        planetary.cellSlopeMagnitudes[cellIndex] = 0.045f;
        planetary.hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] = baseElevationMeters;
        fields.deformation.felsicSilicateFraction[cellIndex] = 0.64f;
        fields.deformation.crustalThicknessMeters[cellIndex] = 34'000.0f;
        fields.deformation.maximumIncidentEdgeDamage[cellIndex] = 0.08f;
        fields.cellCoarseSiliciclasticThicknessMeters[cellIndex] = 18.0f;
        fields.cellFineSiliciclasticThicknessMeters[cellIndex] = 12.0f;
        fields.cellCarbonateThicknessMeters[cellIndex] = 145.0f;
        fields.cellSedimentLithificationFraction[cellIndex] = 0.86f;
        fields.cellSoilThicknessMeters[cellIndex] = 0.65f;
        fields.cellVegetationBiomassKilogramsPerSquareMeter[cellIndex] = 0.72f;
        fields.drainage.budykoAridityIndex[cellIndex] = 0.68f;
        fields.drainage.runoffDischargeCubicMetersPerSecond[cellIndex] = 68.0f;
    }
    refreshPlanetarySurfaceReliefBounds(planetary);

    const auto sampleCascadePoint = [&](glm::dvec2 chartMeters) noexcept {
        const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(
            explorer, {chartMeters.x / planetRadiusMeters, 1.0, chartMeters.y / planetRadiusMeters}));
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        const WorldArchetypeContext context = sampleWorldArchetypeContextDirect(
            relief, core::Vector3Double{direction.x, direction.y, direction.z}, planetRadiusMeters, triangleHint);
        const auto basis = engine::terrainArchetypes::detail::buildGlobalSeededRotationBasis(context.planetSeed ^
                                                                                             0x4341534341444531ULL);
        const auto frames = engine::terrainArchetypes::detail::buildGlobalIcosahedralAxisFrames(context.planetSeed ^
                                                                                                0x4341534341444532ULL);
        return engine::terrainArchetypes::detail::evaluateCarbonateCascadePoint(
            core::Vector3Double{direction.x, direction.y, direction.z}, context, 1.0, basis, frames);
    };
    const auto sampleElevation = [&](glm::dvec2 chartMeters) noexcept {
        return sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, chartMeters);
    };

    // 1. Locate the heart of the descending karst travertine cascade flight near the chart origin.
    glm::dvec2 cascadeMidChart{0.0, 0.0};
    double bestCorridorScore = -std::numeric_limits<double>::infinity();
    for (int southMeters = -2'400; southMeters <= 2'400; southMeters += 80) {
        for (int eastMeters = -2'400; eastMeters <= 2'400; eastMeters += 80) {
            const glm::dvec2 probeChart{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const auto sample = sampleCascadePoint(probeChart);
            if (sample.corridorInteriorMask < 0.94 || sample.effectiveUpslopeMeters < 280.0 ||
                sample.effectiveUpslopeMeters > 580.0) {
                continue;
            }
            const double centerFit = 1.0 - sample.lateralNormalizedDistance;
            const double upslopeFit = 1.0 - std::abs(sample.effectiveUpslopeMeters - 430.0) / 300.0;
            const double score = 2.4 * centerFit + 1.6 * upslopeFit - 0.00018 * glm::length(probeChart);
            if (score > bestCorridorScore) {
                bestCorridorScore = score;
                cascadeMidChart = probeChart;
            }
        }
    }

    // 2. Measure the local upslope vector along the cascade staircase.
    const double upslopeEast = sampleCascadePoint(cascadeMidChart + glm::dvec2{32.0, 0.0}).effectiveUpslopeMeters -
                               sampleCascadePoint(cascadeMidChart - glm::dvec2{32.0, 0.0}).effectiveUpslopeMeters;
    const double upslopeSouth = sampleCascadePoint(cascadeMidChart + glm::dvec2{0.0, 32.0}).effectiveUpslopeMeters -
                                sampleCascadePoint(cascadeMidChart - glm::dvec2{0.0, 32.0}).effectiveUpslopeMeters;
    glm::dvec2 upslopeUnit{upslopeEast, upslopeSouth};
    upslopeUnit = glm::length(upslopeUnit) > 1.0e-4 ? glm::normalize(upslopeUnit) : glm::dvec2{0.0, -1.0};
    const glm::dvec2 acrossUnit{-upslopeUnit.y, upslopeUnit.x};
    const double midCascadeElevationMeters = sampleElevation(cascadeMidChart);

    // 3. Pose 1 (rimstone_pools): Low eye-level cascade shot (+12 m above lower-mid pool) looking gently UP the grand
    //    staircase of curved ivory travertine dams, foaming turquoise waterfalls, and mirror pools.
    glm::dvec2 poolCameraChart = cascadeMidChart - upslopeUnit * 140.0;
    double bestPoolVantageScore = -std::numeric_limits<double>::infinity();
    for (int alongOffset = -230; alongOffset <= -50; alongOffset += 15) {
        for (int acrossOffset = -90; acrossOffset <= 90; acrossOffset += 15) {
            const glm::dvec2 candidateChart = cascadeMidChart + upslopeUnit * static_cast<double>(alongOffset) +
                                              acrossUnit * static_cast<double>(acrossOffset);
            const auto sample = sampleCascadePoint(candidateChart);
            if (sample.poolWaterMask < 0.88 || sample.lateralNormalizedDistance > 0.35) {
                continue;
            }
            const double cameraGroundMeters = sampleElevation(candidateChart);
            // Require clear foreground pool (18 m ahead) before the first curved travertine waterfall dam rises!
            if (sampleElevation(candidateChart + upslopeUnit * 18.0) > cameraGroundMeters + 2.2) {
                continue;
            }
            const glm::dvec2 targetChart = candidateChart + upslopeUnit * 160.0;
            const double targetElevationMeters = sampleElevation(targetChart) + 6.0;
            if (!hasUnobstructedCascadeSightline(relief, explorer, planetRadiusMeters, candidateChart,
                                                 cameraGroundMeters + 12.0, targetChart, targetElevationMeters)) {
                continue;
            }
            double spillwayCount = 0.0;
            for (const double probeMeters : {34.0, 52.0, 76.0, 108.0}) {
                const auto ahead = sampleCascadePoint(candidateChart + upslopeUnit * probeMeters);
                spillwayCount += ahead.spillwayWaterfallMask + 0.6 * ahead.travertineRimMask;
            }
            const double score = sample.poolWaterMask * 3.0 + (1.0 - sample.lateralNormalizedDistance) * 2.0 +
                                 1.8 * spillwayCount + 0.02 * (targetElevationMeters - cameraGroundMeters);
            if (score > bestPoolVantageScore) {
                bestPoolVantageScore = score;
                poolCameraChart = candidateChart;
            }
        }
    }
    const glm::dvec2 poolLookDirection = glm::normalize(upslopeUnit + acrossUnit * 0.16);
    const double poolYawRadians = std::atan2(poolLookDirection.x, -poolLookDirection.y);

    // 4. Pose 2 (terrace_overlook): Elevated valley-shoulder overlook (~+85 m above mid-cascade, pitch = -0.22 rad)
    //    looking straight down across 8-12 overlapping scalloped turquoise crescent pools stepping down the valley.
    glm::dvec2 overlookChart = cascadeMidChart + upslopeUnit * 220.0 + acrossUnit * 210.0;
    double overlookAltitudeMeters = 70.0;
    double bestOverlookScore = -std::numeric_limits<double>::infinity();
    for (const double sideSign : {1.0, -1.0}) {
        for (int alongOffset = 140; alongOffset <= 340; alongOffset += 40) {
            for (int acrossOffset = 120; acrossOffset <= 270; acrossOffset += 30) {
                const glm::dvec2 candidateChart = cascadeMidChart + upslopeUnit * static_cast<double>(alongOffset) +
                                                  acrossUnit * (sideSign * static_cast<double>(acrossOffset));
                const double groundMeters = sampleElevation(candidateChart);
                const double desiredCameraElevation = midCascadeElevationMeters + 92.0;
                const double altitudeAboveGround = std::clamp(desiredCameraElevation - groundMeters, 28.0, 92.0);
                const glm::dvec2 targetChart = cascadeMidChart - upslopeUnit * 150.0;
                if (!hasUnobstructedCascadeSightline(relief, explorer, planetRadiusMeters, candidateChart,
                                                     groundMeters + altitudeAboveGround, targetChart,
                                                     sampleElevation(targetChart) + 6.0)) {
                    continue;
                }
                const double poolCountProxy = sampleCascadePoint(cascadeMidChart).poolWaterMask +
                                              sampleCascadePoint(cascadeMidChart - upslopeUnit * 80.0).poolWaterMask +
                                              sampleCascadePoint(cascadeMidChart + upslopeUnit * 70.0).poolWaterMask;
                const double score = 2.0 * poolCountProxy - 0.025 * std::abs(altitudeAboveGround - 55.0);
                if (score > bestOverlookScore) {
                    bestOverlookScore = score;
                    overlookChart = candidateChart;
                    overlookAltitudeMeters = altitudeAboveGround;
                }
            }
        }
    }
    const glm::dvec2 overlookLookDirection = glm::normalize((cascadeMidChart - upslopeUnit * 150.0) - overlookChart);
    const double overlookYawRadians = std::atan2(overlookLookDirection.x, -overlookLookDirection.y);

    // 5. Pose 3 (aerial_cascades): Sweeping aerial vista (+420 m above base, pitch = -0.26 rad) showcasing the entire
    //    winding turquoise travertine cascade chain nestled between lush karst hills across Band A -> B -> C.
    const glm::dvec2 aerialCameraChart = cascadeMidChart - upslopeUnit * 640.0 + acrossUnit * 280.0;
    const glm::dvec2 aerialLookDirection = glm::normalize((cascadeMidChart + upslopeUnit * 160.0) - aerialCameraChart);
    const double aerialYawRadians = std::atan2(aerialLookDirection.x, -aerialLookDirection.y);

    // Raking golden-hour sunlight shining across and onto the downhill-facing curved ivory travertine waterfall dams!
    const glm::dvec3 cascadeFrontSideSunLocal = glm::normalize(
        glm::dvec3{acrossUnit.x * 0.72 - upslopeUnit.x * 0.48, 0.50, acrossUnit.y * 0.72 - upslopeUnit.y * 0.48});
    const glm::dvec3 overlookGoldenSunLocal = glm::normalize(
        glm::dvec3{acrossUnit.x * 0.78 + upslopeUnit.x * 0.34, 0.52, acrossUnit.y * 0.78 + upslopeUnit.y * 0.34});

    posesOut = {
        PoseType{.suffix = "rimstone_pools",
                 .altitudeMeters = 16.0,
                 .yawRadians = poolYawRadians,
                 .pitchRadians = -0.02,
                 .chartMeters = poolCameraChart,
                 .sunDirectionLocal = cascadeFrontSideSunLocal},
        PoseType{.suffix = "terrace_overlook",
                 .altitudeMeters = overlookAltitudeMeters,
                 .yawRadians = overlookYawRadians,
                 .pitchRadians = -0.22,
                 .chartMeters = overlookChart,
                 .sunDirectionLocal = overlookGoldenSunLocal},
        PoseType{.suffix = "aerial_cascades",
                 .altitudeMeters = 420.0,
                 .yawRadians = aerialYawRadians,
                 .pitchRadians = -0.26,
                 .chartMeters = aerialCameraChart,
                 .sunDirectionLocal = cascadeFrontSideSunLocal},
    };
}

} // namespace derivean::application::test
