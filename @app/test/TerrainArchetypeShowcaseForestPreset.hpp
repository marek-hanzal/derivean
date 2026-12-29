#pragma once

#include "TerrainArchetypeShowcasePresets.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"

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

[[nodiscard]] inline bool hasUnobstructedForestSightline(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                         const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                         double planetRadiusMeters, glm::dvec2 cameraChart,
                                                         double cameraElevationMeters, glm::dvec2 targetChart,
                                                         double targetElevationMeters) noexcept {
    for (int stepIndex = 1; stepIndex <= 6; ++stepIndex) {
        const double fraction = static_cast<double>(stepIndex) / 7.0;
        const glm::dvec2 probeChart = cameraChart + fraction * (targetChart - cameraChart);
        const double rayElevationMeters = std::lerp(cameraElevationMeters, targetElevationMeters, fraction);
        if (sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, probeChart) >
            rayElevationMeters - 1.5) {
            return false;
        }
    }
    return true;
}

template <typename PoseType>
inline void populateForestFloorShowcasePreset(simulation::planetColumns::PlanetColumns& columns,
                                              engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                              const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                              double planetRadiusMeters,
                                              const engine::surfaceExplorer::SurfaceRelief& relief,
                                              std::vector<PoseType>& posesOut) {
    using namespace engine::surfaceExplorer;
    using namespace engine::terrainArchetypes;
    using namespace simulation::planetColumns;

    const auto& grid = *columns.grid;
    const std::size_t cellCount = grid.totalCellCount;
    auto& fields = planetary.processFields;
    constexpr double baseElevationMeters = 240.0;
    columns.elevationMeters.assign(cellCount, baseElevationMeters);
    columns.crustalTotalThicknessMeters.assign(cellCount, 33'500.0);
    columns.surfaceTemperatureKelvin.assign(cellCount, 287.5);
    columns.brittleDamage.assign(cellCount, 0.04);
    columns.sedimentLithificationFraction.assign(cellCount, 0.30);
    columns.waterMassKilograms.assign(cellCount, 0.0);
    columns.surfaceIceMassKilograms.assign(cellCount, 0.0);
    planetary.cellElevationsMeters.assign(cellCount, baseElevationMeters);
    planetary.cellColumns.assign(cellCount, makeSurfaceVoxelColumn(baseElevationMeters));
    planetary.cellSurfaceTemperaturesKelvin.assign(cellCount, 287.5f);
    planetary.cellPlasticDamages.assign(cellCount, 0.04f);
    planetary.cellSlopeMagnitudes.assign(cellCount, 0.03f);
    planetary.hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, baseElevationMeters);
    fields.deformation.felsicSilicateFraction.assign(cellCount, 0.72f);
    fields.deformation.crustalThicknessMeters.assign(cellCount, 33'500.0f);
    fields.deformation.maximumIncidentEdgeDamage.assign(cellCount, 0.04f);
    fields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 6.0f);
    fields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 6.0f);
    fields.cellCarbonateThicknessMeters.assign(cellCount, 2.0f);
    fields.cellSedimentLithificationFraction.assign(cellCount, 0.30f);
    fields.cellSoilThicknessMeters.assign(cellCount, 1.15f);
    fields.cellVegetationBiomassKilogramsPerSquareMeter.assign(cellCount, 4.2f);
    fields.drainage.budykoAridityIndex.assign(cellCount, 0.62f);
    fields.drainage.runoffDischargeCubicMetersPerSecond.assign(cellCount, 52.0f);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double areaSquareMeters = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        columns.felsicMassKilograms[cellIndex] =
            areaSquareMeters * referenceFelsicDensityKilogramsPerCubicMeter * 24'000.0;
        columns.basaltMassKilograms[cellIndex] =
            areaSquareMeters * referenceBasaltDensityKilogramsPerCubicMeter * 9'500.0;
        columns.coarseSiliciclasticMassKilograms[cellIndex] =
            areaSquareMeters * coarseSiliciclasticDensityKilogramsPerCubicMeter * 6.0;
        columns.fineSiliciclasticMassKilograms[cellIndex] =
            areaSquareMeters * fineSiliciclasticDensityKilogramsPerCubicMeter * 6.0;
        columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] =
            (areaSquareMeters * carbonateRockDensityKilogramsPerCubicMeter * 2.0) /
            stoichiometricCarbonateMassPerCarbonDioxideMass;
        columns.soilRegolithMassKilograms[cellIndex] =
            areaSquareMeters * soilRegolithDensityKilogramsPerCubicMeter * 1.15;
        columns.crustalPoreFluidMassKilograms[cellIndex] = areaSquareMeters * 280.0;
        columns.vegetationCarbonMassKilograms[cellIndex] = areaSquareMeters * 4.2;
    }
    refreshPlanetarySurfaceReliefBounds(planetary);

    const auto sampleForestPoint = [&](glm::dvec2 chartMeters) noexcept {
        const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(
            explorer, {chartMeters.x / planetRadiusMeters, 1.0, chartMeters.y / planetRadiusMeters}));
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        const WorldArchetypeContext context = sampleWorldArchetypeContextDirect(
            relief, core::Vector3Double{direction.x, direction.y, direction.z}, planetRadiusMeters, triangleHint);
        return engine::terrainArchetypes::detail::evaluateHumusCanopyFloorPoint(
            core::Vector3Double{direction.x, direction.y, direction.z}, context, 0.5,
            engine::terrainArchetypes::detail::buildGlobalSeededRotationBasis(
                context.planetSeed ^ engine::terrainArchetypes::detail::humusCanopyFloorBasisSeedSalt),
            engine::terrainArchetypes::detail::buildGlobalIcosahedralAxisFrames(
                context.planetSeed ^ engine::terrainArchetypes::detail::humusCanopyFloorFrameSeedSalt));
    };
    const auto sampleElevation = [&](glm::dvec2 chartMeters) noexcept {
        return sampleShowcaseSculptedElevationMeters(relief, explorer, planetRadiusMeters, chartMeters);
    };

    // 1. Locate a curving incised brook bend near the origin and measure local along-channel direction.
    glm::dvec2 brookCenterChart{0.0, 0.0}, alongStreamUnit{0.0, -1.0};
    double bestBrookScore = -std::numeric_limits<double>::infinity(), bestStepStreamMask = -1.0;
    for (int southMeters = -1'400; southMeters <= 1'400; southMeters += 24) {
        for (int eastMeters = -1'400; eastMeters <= 1'400; eastMeters += 24) {
            const glm::dvec2 probeChart{static_cast<double>(eastMeters), static_cast<double>(southMeters)};
            const auto sample = sampleForestPoint(probeChart);
            const double score = 3.0 * (1.0 - sample.streamShallowFactor) - 0.0004 * glm::length(probeChart);
            if (sample.streamWaterMask >= 0.90 && score > bestBrookScore) {
                bestBrookScore = score;
                brookCenterChart = probeChart;
            }
        }
    }
    for (int angleIndex = 0; angleIndex < 36; ++angleIndex) {
        const double radians = (2.0 * std::numbers::pi * static_cast<double>(angleIndex)) / 36.0;
        const glm::dvec2 directionUnit{std::cos(radians), std::sin(radians)};
        const double alignment = sampleForestPoint(brookCenterChart + directionUnit * 32.0).streamWaterMask +
                                 sampleForestPoint(brookCenterChart + directionUnit * 68.0).streamWaterMask;
        if (alignment > bestStepStreamMask) {
            bestStepStreamMask = alignment;
            alongStreamUnit = directionUnit;
        }
    }
    const glm::dvec2 acrossStreamUnit{-alongStreamUnit.y, alongStreamUnit.x};

    // 2. Pose 1 (gully_stream): Intimate curving meander-bend shot (+15 m) looking across gleaming brook onto
    //    stratified O -> A -> B soil cut-bank headland, mottled cobble point bar, and rolling mossy woodland hills.
    glm::dvec2 gullyCameraChart = brookCenterChart - alongStreamUnit * 20.0, gullyLookUnit = alongStreamUnit;
    double bestGullyViewScore = -std::numeric_limits<double>::infinity();
    for (int alongOffset = -200; alongOffset <= 200; alongOffset += 20) {
        for (int acrossOffset = -24; acrossOffset <= 24; acrossOffset += 6) {
            const glm::dvec2 candidateChart = brookCenterChart + alongStreamUnit * static_cast<double>(alongOffset) +
                                              acrossStreamUnit * static_cast<double>(acrossOffset);
            const auto cameraSample = sampleForestPoint(candidateChart);
            if (cameraSample.streamWaterMask < 0.40 && cameraSample.gravelBarMask < 0.35) {
                continue;
            }
            const double cameraGroundMeters = sampleElevation(candidateChart);
            for (const double forwardSign : {1.0, -1.0}) {
                for (const double obliqueBias : {-0.26, 0.0, 0.26}) {
                    const glm::dvec2 lookUnit =
                        glm::normalize(alongStreamUnit * forwardSign + acrossStreamUnit * obliqueBias);
                    const glm::dvec2 targetChart = candidateChart + lookUnit * 95.0;
                    if (!hasUnobstructedForestSightline(relief, explorer, planetRadiusMeters, candidateChart,
                                                        cameraGroundMeters + 15.0, targetChart,
                                                        sampleElevation(targetChart) + 4.0)) {
                        continue;
                    }
                    double curveFeatureScore = 0.0;
                    for (const double forwardDistance : {26.0, 48.0, 74.0, 102.0}) {
                        const glm::dvec2 ahead = candidateChart + lookUnit * forwardDistance;
                        const auto center = sampleForestPoint(ahead);
                        curveFeatureScore += center.streamWaterMask * 1.1 + center.gravelBarMask * 1.3 +
                                             center.cutBankWallMask * 1.6 * center.outerBendMask;
                        for (const double sideOffset : {-18.0, 18.0}) {
                            const auto side = sampleForestPoint(ahead + acrossStreamUnit * sideOffset);
                            curveFeatureScore +=
                                side.cutBankWallMask * 1.2 + side.gravelBarMask * 1.0 + side.moundKnollMask * 0.6;
                        }
                    }
                    if (curveFeatureScore > bestGullyViewScore) {
                        bestGullyViewScore = curveFeatureScore;
                        gullyCameraChart = candidateChart;
                        gullyLookUnit = lookUnit;
                    }
                }
            }
        }
    }
    const double gullyYawRadians = std::atan2(gullyLookUnit.x, -gullyLookUnit.y);

    // 3. Pose 2 (pit_and_mound): Walk-height oblique (+8.5 m) sweeping over asymmetric emerald moss knolls & russet
    //    cradle pits on a sunlit woodland bench with the meandering stream hollow & sculptural hills receding beyond.
    glm::dvec2 pitMoundCameraChart = brookCenterChart + acrossStreamUnit * 95.0;
    glm::dvec2 pitMoundLookUnit = glm::normalize(-acrossStreamUnit * 0.55 + alongStreamUnit * 0.83);
    double bestPitMoundScore = -std::numeric_limits<double>::infinity();
    for (const double sideSign : {1.0, -1.0}) {
        for (int alongOffset = -220; alongOffset <= 220; alongOffset += 26) {
            for (int acrossOffset = 68; acrossOffset <= 165; acrossOffset += 18) {
                const glm::dvec2 candidateChart = brookCenterChart +
                                                  alongStreamUnit * static_cast<double>(alongOffset) +
                                                  acrossStreamUnit * (sideSign * static_cast<double>(acrossOffset));
                const auto candidateSample = sampleForestPoint(candidateChart);
                if (candidateSample.cutBankWallMask > 0.12 || candidateSample.streamWaterMask > 0.05) {
                    continue;
                }
                const glm::dvec2 lookUnit =
                    glm::normalize(alongStreamUnit * 0.84 - acrossStreamUnit * (0.54 * sideSign));
                const glm::dvec2 targetChart = candidateChart + lookUnit * 85.0;
                if (!hasUnobstructedForestSightline(relief, explorer, planetRadiusMeters, candidateChart,
                                                    sampleElevation(candidateChart) + 8.5, targetChart,
                                                    sampleElevation(targetChart) + 1.0)) {
                    continue;
                }
                double dipoleRichness = 0.0;
                for (int probeStep = 1; probeStep <= 6; ++probeStep) {
                    const glm::dvec2 probeBase = candidateChart + lookUnit * (13.0 * static_cast<double>(probeStep));
                    for (const double spread : {-12.0, 0.0, 12.0}) {
                        const auto probe = sampleForestPoint(probeBase + glm::dvec2{-lookUnit.y, lookUnit.x} * spread);
                        dipoleRichness += probe.moundKnollMask * 1.5 + probe.cradlePitMask * 1.7 +
                                          probe.moundSlumpMask * 0.9 - probe.cutBankWallMask * 1.2;
                    }
                }
                if (dipoleRichness > bestPitMoundScore) {
                    bestPitMoundScore = dipoleRichness;
                    pitMoundCameraChart = candidateChart;
                    pitMoundLookUnit = lookUnit;
                }
            }
        }
    }
    const double pitMoundYawRadians = std::atan2(pitMoundLookUnit.x, -pitMoundLookUnit.y);

    // 4. Pose 3 (aerial_woodland): Sweeping golden-hour panorama (+245 m) over rolling hills & dendritic gullies.
    const glm::dvec2 aerialCameraChart = brookCenterChart - alongStreamUnit * 430.0 + acrossStreamUnit * 220.0;
    const glm::dvec2 aerialLookDirection =
        glm::normalize((brookCenterChart + alongStreamUnit * 150.0) - aerialCameraChart);
    const double aerialYawRadians = std::atan2(aerialLookDirection.x, -aerialLookDirection.y);

    // Crisp golden morning cross-light (~26-32 deg sun elevation) sculpting mounds, O->A->B cut-banks, and hills!
    const glm::dvec2 gullyRight{-gullyLookUnit.y, gullyLookUnit.x};
    const glm::dvec3 gullySunLocal = glm::normalize(
        glm::dvec3{-gullyRight.x * 0.22 - gullyLookUnit.x * 0.64, 0.58, -gullyRight.y * 0.22 - gullyLookUnit.y * 0.64});
    const glm::dvec2 pitMoundRight{-pitMoundLookUnit.y, pitMoundLookUnit.x};
    const glm::dvec3 pitMoundRakingSunLocal =
        glm::normalize(glm::dvec3{-pitMoundRight.x * 0.68 + pitMoundLookUnit.x * 0.34, 0.56,
                                  -pitMoundRight.y * 0.68 + pitMoundLookUnit.y * 0.34});
    const glm::dvec3 aerialGoldenSunLocal =
        glm::normalize(glm::dvec3{acrossStreamUnit.x * 0.74 + alongStreamUnit.x * 0.34, 0.56,
                                  acrossStreamUnit.y * 0.74 + alongStreamUnit.y * 0.34});

    posesOut = {
        PoseType{.suffix = "gully_stream",
                 .altitudeMeters = 15.0,
                 .yawRadians = gullyYawRadians,
                 .pitchRadians = -0.16,
                 .chartMeters = gullyCameraChart,
                 .sunDirectionLocal = gullySunLocal},
        PoseType{.suffix = "pit_and_mound",
                 .altitudeMeters = 8.5,
                 .yawRadians = pitMoundYawRadians,
                 .pitchRadians = -0.19,
                 .chartMeters = pitMoundCameraChart,
                 .sunDirectionLocal = pitMoundRakingSunLocal},
        PoseType{.suffix = "aerial_woodland",
                 .altitudeMeters = 265.0,
                 .yawRadians = aerialYawRadians,
                 .pitchRadians = -0.24,
                 .chartMeters = aerialCameraChart,
                 .sunDirectionLocal = aerialGoldenSunLocal},
    };
}

} // namespace derivean::application::test
