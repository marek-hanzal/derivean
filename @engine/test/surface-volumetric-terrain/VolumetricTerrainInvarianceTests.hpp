// Cohesive volumetric terrain invariance regression suite covering Nyquist regional mesh filter attenuation,
// chunk-LOD skirt sealing, aim-column invariance, and multi-resolution parity (328 lines).
#pragma once

#include "regional-landscape/fn/SampleRegionalLandscapeTile.hpp"
#include "surface-explorer/fn/SampleVolumetricAimColumn.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>

namespace derivean::engine::test::volumetricInvariance {

using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] inline bool checkObserverInvarianceAndCoarseLevelOfDetailHandoff() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto canyonPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                           .baseElevationMeters = 120.0,
                                                                           .eastSlopeGradient = 1.15,
                                                                           .coarseSiliciclasticMeters = 240.0f,
                                                                           .fineSiliciclasticMeters = 160.0f,
                                                                           .lithificationFraction = 0.90f,
                                                                           .brittleDamage = 0.45f,
                                                                       });

    if (computeVolumetricLevelOfDetailSculptingWeight(4U) != 1.0 ||
        computeVolumetricLevelOfDetailSculptingWeight(32U) != 1.0 ||
        computeVolumetricLevelOfDetailSculptingWeight(64U) != 1.0 ||
        computeVolumetricLevelOfDetailSculptingWeight(128U) != 1.0 ||
        computeVolumetricLevelOfDetailSculptingWeight(256U) != 0.0) {
        std::fprintf(stderr, "[FAIL] VolumetricInvariance: LOD sculpting weights incorrect\n");
        return false;
    }

    const VolumetricTerrainColumnGrid fineGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *canyonPlanet, testEarthRadiusMeters, 0, 0, 4U);
    const auto fineKeys = planVolumetricTerrainBricksFromColumnGrid(fineGrid);
    if (fineKeys.empty()) {
        return false;
    }
    const VolumetricTerrainBrickKey testKey = fineKeys[fineKeys.size() / 2U];
    const VolumetricTerrainBrickMesh firstBuild =
        buildVolumetricTerrainBrickMesh(explorer, *canyonPlanet, testEarthRadiusMeters, testKey);
    const VolumetricTerrainBrickMesh secondBuild =
        buildVolumetricTerrainBrickMesh(explorer, *canyonPlanet, testEarthRadiusMeters, testKey);
    const bool bitwiseIdentical = firstBuild.vertices.size() == secondBuild.vertices.size() &&
                                  firstBuild.triangleIndices == secondBuild.triangleIndices &&
                                  !firstBuild.vertices.empty() &&
                                  std::memcmp(firstBuild.vertices.data(), secondBuild.vertices.data(),
                                              firstBuild.vertices.size() * sizeof(VolumetricTerrainVertex)) == 0;

    // Far heightfield handoff (edge > 128 m) has sculptingWeight == 0.0 and evaluates exact solidBedElevationMeters.
    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    const VolumetricTerrainColumnContext coarseColumn =
        sampleVolumetricTerrainColumn(explorer, *canyonPlanet, testEarthRadiusMeters, {16.0, 16.0}, hint, 16.0,
                                      computeVolumetricLevelOfDetailSculptingWeight(256U));
    const double coarseBedErrorMeters = std::abs(evaluateVolumetricTerrainSignedDistanceMeters(
        coarseColumn, {16.0, coarseColumn.solidBedElevationMeters, 16.0}));

    // Verify snow, glacier, vegetation, soil, and talus continue shading on edge == 128 m (sculpting == 1.0) vs
    // far-field edge == 256 m (sculpting == 0.0 checked above).
    const auto checkCoarseMatterClass = [&](const SyntheticVolumetricPlanetConfiguration& configuration,
                                            std::uint8_t expectedClass, glm::dvec3 outwardNormal = {0.0, 1.0, 0.0},
                                            bool forceTalusLayer = false) -> bool {
        const auto planet = buildSyntheticVolumetricPlanet(explorer, configuration);
        std::uint32_t localHint = surfaceExplorer::invalidDelaunayTriangleHint;
        VolumetricTerrainColumnContext column =
            sampleVolumetricTerrainColumn(explorer, *planet, testEarthRadiusMeters, {0.0, 0.0}, localHint, 8.0,
                                          computeVolumetricLevelOfDetailSculptingWeight(128U));
        if (forceTalusLayer) {
            column.macroGradientEast = 0.65;
            column.layerStack.talusScreeCoverFraction = 0.75f;
            column.layerStack.soilCoverFraction = 0.0f;
            column.layerStack.vegetationCoverFraction = 0.0f;
            column.soilThicknessMeters = 0.0;
        }
        const VolumetricTerrainMatterSample sample =
            evaluateVolumetricTerrainMatter(column, {0.0, column.solidBedElevationMeters, 0.0}, outwardNormal);
        return sample.primaryMatterClass == expectedClass;
    };

    const bool coarseSnowMatched = checkCoarseMatterClass({.baseElevationMeters = 120.0,
                                                           .eastSlopeGradient = 0.04,
                                                           .surfaceTemperatureKelvin = 256.0f,
                                                           .snowIceFraction = 0.92f},
                                                          volumetricMatterSnowFirn);
    const bool coarseGlacierMatched =
        checkCoarseMatterClass({.baseElevationMeters = 120.0,
                                .eastSlopeGradient = 0.22,
                                .surfaceTemperatureKelvin = 248.0f,
                                .snowIceFraction = 0.90f,
                                .glacierFraction = 0.95f},
                               volumetricMatterGlacialBlueIce, glm::normalize(glm::dvec3{-0.72, 0.69, 0.0}));
    const bool coarseVegetationMatched = checkCoarseMatterClass({.baseElevationMeters = 120.0,
                                                                 .eastSlopeGradient = 0.08,
                                                                 .soilThicknessMeters = 0.8f,
                                                                 .vegetationBiomass = 4.5f,
                                                                 .budykoAridityIndex = 0.65f},
                                                                volumetricMatterOrganicTurfMoss);
    const bool coarseSoilMatched = checkCoarseMatterClass({.baseElevationMeters = 120.0,
                                                           .eastSlopeGradient = 0.08,
                                                           .soilThicknessMeters = 1.25f,
                                                           .budykoAridityIndex = 1.40f},
                                                          volumetricMatterSoilClayLoam);
    const bool coarseTalusMatched = checkCoarseMatterClass({.baseElevationMeters = 120.0, .eastSlopeGradient = 0.65},
                                                           volumetricMatterTalusScree, {0.0, 1.0, 0.0}, true);

    const bool passed = bitwiseIdentical && coarseColumn.sculptingLevelOfDetailWeight == 0.0 &&
                        coarseBedErrorMeters < 1.0e-6 && coarseSnowMatched && coarseGlacierMatched &&
                        coarseVegetationMatched && coarseSoilMatched && coarseTalusMatched;
    std::printf("[volumetric-terrain] observer-invariance-lod128 bitwise=%d bedErr=%.2e m "
                "lod128Shade=(snow=%d,glacier=%d,veg=%d,soil=%d,talus=%d)\n",
                bitwiseIdentical ? 1 : 0, coarseBedErrorMeters, coarseSnowMatched ? 1 : 0, coarseGlacierMatched ? 1 : 0,
                coarseVegetationMatched ? 1 : 0, coarseSoilMatched ? 1 : 0, coarseTalusMatched ? 1 : 0);
    return passed;
}

[[nodiscard]] inline bool checkChartRebaseInvariance() {
    const auto firstExplorer = makeMidLatitudeVolumetricExplorer();
    // Anchor secondExplorer 50 km away and rotate its tangent basis by 37 degrees for full chart-rebase invariance.
    const glm::dvec3 shiftedUp = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
        firstExplorer, {40'000.0 / testEarthRadiusMeters, 1.0, 30'000.0 / testEarthRadiusMeters}));
    glm::dvec3 shiftedEast{};
    glm::dvec3 shiftedNorth{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(shiftedUp, shiftedEast, shiftedNorth);
    constexpr double twistRadians = 0.6457718232379019; // 37 degrees
    const double cosineTwist = std::cos(twistRadians);
    const double sineTwist = std::sin(twistRadians);
    surfaceExplorer::SurfaceExplorer secondExplorer{};
    secondExplorer.up = shiftedUp;
    secondExplorer.east = glm::normalize(cosineTwist * shiftedEast - sineTwist * shiftedNorth);
    secondExplorer.south = glm::normalize(glm::cross(secondExplorer.up, secondExplorer.east));

    const auto projectToChart = [](const surfaceExplorer::SurfaceExplorer& explorer,
                                   const glm::dvec3& directionUnit) noexcept -> glm::dvec2 {
        const double projectionUp = glm::dot(directionUnit, explorer.up);
        return {testEarthRadiusMeters * (glm::dot(directionUnit, explorer.east) / projectionUp),
                testEarthRadiusMeters * (glm::dot(directionUnit, explorer.south) / projectionUp)};
    };

    const auto verifyPlanetRegime = [&](const SyntheticVolumetricPlanetConfiguration& configuration, const char* label,
                                        double& maximumSignedDistanceDeltaOut) -> bool {
        const auto planet = buildSyntheticVolumetricPlanet(firstExplorer, configuration);
        const glm::dvec3 targetDirection = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
            firstExplorer, {12.5 / testEarthRadiusMeters, 1.0, -7.25 / testEarthRadiusMeters}));
        const glm::dvec2 firstChart = projectToChart(firstExplorer, targetDirection);
        const glm::dvec2 secondChart = projectToChart(secondExplorer, targetDirection);
        std::uint32_t firstHint = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t secondHint = surfaceExplorer::invalidDelaunayTriangleHint;
        VolumetricTerrainColumnContext firstColumn = sampleVolumetricTerrainColumn(
            firstExplorer, *planet, testEarthRadiusMeters, firstChart, firstHint, 0.25, 1.0);
        VolumetricTerrainColumnContext secondColumn = sampleVolumetricTerrainColumn(
            secondExplorer, *planet, testEarthRadiusMeters, secondChart, secondHint, 0.25, 1.0);
        // Project the exact same physical planet-fixed slope vector onto each rotated chart basis.
        const glm::dvec3 physicalSlopeGradientWorld = firstExplorer.east * configuration.eastSlopeGradient;
        firstColumn.macroGradientEast = glm::dot(physicalSlopeGradientWorld, firstExplorer.east);
        firstColumn.macroGradientSouth = glm::dot(physicalSlopeGradientWorld, firstExplorer.south);
        secondColumn.macroGradientEast = glm::dot(physicalSlopeGradientWorld, secondExplorer.east);
        secondColumn.macroGradientSouth = glm::dot(physicalSlopeGradientWorld, secondExplorer.south);

        double regimeMaximumDelta = 0.0;
        bool allMatterMatched = true;
        for (const double elevationOffset : {-1.4, -0.35, 0.0, 0.45, 1.2}) {
            const double elevationMeters = firstColumn.solidBedElevationMeters + elevationOffset;
            const double firstSignedDistance = evaluateVolumetricTerrainSignedDistanceMeters(
                firstColumn, {firstChart.x, elevationMeters, firstChart.y});
            const double secondSignedDistance = evaluateVolumetricTerrainSignedDistanceMeters(
                secondColumn, {secondChart.x, elevationMeters, secondChart.y});
            regimeMaximumDelta = std::max(regimeMaximumDelta, std::abs(firstSignedDistance - secondSignedDistance));
            const VolumetricTerrainMatterSample firstMatter = evaluateVolumetricTerrainMatter(
                firstColumn, {firstChart.x, elevationMeters, firstChart.y}, {0.0, 1.0, 0.0});
            const VolumetricTerrainMatterSample secondMatter = evaluateVolumetricTerrainMatter(
                secondColumn, {secondChart.x, elevationMeters, secondChart.y}, {0.0, 1.0, 0.0});
            if (firstMatter.primaryMatterClass != secondMatter.primaryMatterClass) {
                allMatterMatched = false;
            }
        }
        maximumSignedDistanceDeltaOut = std::max(maximumSignedDistanceDeltaOut, regimeMaximumDelta);
        if (!(regimeMaximumDelta < 1.0e-4) || !allMatterMatched) {
            std::fprintf(stderr, "[FAIL] VolumetricInvariance(%s): maxSignedDistanceDelta=%.3e m matterMatched=%d\n",
                         label, regimeMaximumDelta, allMatterMatched ? 1 : 0);
            return false;
        }
        return true;
    };

    double maximumDeltaMeters = 0.0;
    const SyntheticVolumetricPlanetConfiguration canyonConfiguration{.baseElevationMeters = 120.0,
                                                                     .eastSlopeGradient = 1.15,
                                                                     .coarseSiliciclasticMeters = 240.0f,
                                                                     .fineSiliciclasticMeters = 160.0f,
                                                                     .lithificationFraction = 0.90f,
                                                                     .brittleDamage = 0.45f};
    const bool canyonPassed = verifyPlanetRegime(canyonConfiguration, "canyon", maximumDeltaMeters);
    const bool clayPassed = verifyPlanetRegime({.baseElevationMeters = 120.0,
                                                .eastSlopeGradient = 0.12,
                                                .soilThicknessMeters = 1.25f,
                                                .budykoAridityIndex = 1.50f,
                                                .runoffDischargeCubicMetersPerSecond = 4.0f},
                                               "clay", maximumDeltaMeters);
    const bool glacierPassed = verifyPlanetRegime({.baseElevationMeters = 120.0,
                                                   .eastSlopeGradient = 0.22,
                                                   .surfaceTemperatureKelvin = 248.0f,
                                                   .snowIceFraction = 0.90f,
                                                   .glacierFraction = 0.95f},
                                                  "glacier", maximumDeltaMeters);
    SyntheticVolumetricPlanetConfiguration rotatedStrikeConfiguration = canyonConfiguration;
    rotatedStrikeConfiguration.principalStrikeEast = 1.0f;
    rotatedStrikeConfiguration.principalStrikeNorth = 0.0f;
    const auto baseStrikePlanet = buildSyntheticVolumetricPlanet(firstExplorer, canyonConfiguration);
    const auto rotatedStrikePlanet = buildSyntheticVolumetricPlanet(firstExplorer, rotatedStrikeConfiguration);
    const auto flippedStrikePlanet = buildSyntheticVolumetricPlanet(firstExplorer, canyonConfiguration);
    flippedStrikePlanet->processFields.deformation.principalStrikeNorth.assign(
        flippedStrikePlanet->grid->totalCellCount, -1.0f);
    flippedStrikePlanet->processFields.deformation.scarpPolarityCrossStrike.assign(
        flippedStrikePlanet->grid->totalCellCount, -1.0f);
    std::uint32_t strikeHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const VolumetricTerrainColumnContext baseStrikeColumn = sampleVolumetricTerrainColumn(
        firstExplorer, *baseStrikePlanet, testEarthRadiusMeters, {12.5, -7.25}, strikeHint, 0.25, 1.0);
    const VolumetricTerrainColumnContext rotatedStrikeColumn = sampleVolumetricTerrainColumn(
        firstExplorer, *rotatedStrikePlanet, testEarthRadiusMeters, {12.5, -7.25}, strikeHint, 0.25, 1.0);
    const VolumetricTerrainColumnContext flippedStrikeColumn = sampleVolumetricTerrainColumn(
        firstExplorer, *flippedStrikePlanet, testEarthRadiusMeters, {12.5, -7.25}, strikeHint, 0.25, 1.0);
    const double strikeRotationDeltaMeters =
        std::abs(baseStrikeColumn.beddingDipOffsetMeters - rotatedStrikeColumn.beddingDipOffsetMeters);
    const double nematicFlipDeltaMeters =
        std::abs(baseStrikeColumn.beddingDipOffsetMeters - flippedStrikeColumn.beddingDipOffsetMeters);
    const double nematicFoldFlipDeltaMeters =
        std::abs(baseStrikeColumn.tectonicFoldWarpMeters - flippedStrikeColumn.tectonicFoldWarpMeters);
    const auto undeformedPlainPlanet =
        buildSyntheticVolumetricPlanet(firstExplorer, {.baseElevationMeters = 120.0, .eastSlopeGradient = 0.0});
    const VolumetricTerrainColumnContext undeformedPlainColumn = sampleVolumetricTerrainColumn(
        firstExplorer, *undeformedPlainPlanet, testEarthRadiusMeters, {12.5, -7.25}, strikeHint, 0.25, 1.0);
    const auto zeroPolarityPlanet = buildSyntheticVolumetricPlanet(firstExplorer, canyonConfiguration);
    zeroPolarityPlanet->processFields.deformation.scarpPolarityCrossStrike.assign(
        zeroPolarityPlanet->grid->totalCellCount, 0.0f);
    const VolumetricTerrainColumnContext zeroPolarityColumn = sampleVolumetricTerrainColumn(
        firstExplorer, *zeroPolarityPlanet, testEarthRadiusMeters, {12.5, -7.25}, strikeHint, 0.25, 1.0);
    const bool strikeDrivenPassed = strikeRotationDeltaMeters > 0.1 && nematicFlipDeltaMeters < 1.0e-12 &&
                                    nematicFoldFlipDeltaMeters < 1.0e-12 &&
                                    std::abs(undeformedPlainColumn.tectonicFoldWarpMeters) < 1.0e-6 &&
                                    std::abs(zeroPolarityColumn.beddingDipOffsetMeters) < 1.0e-12;
    const bool passed = canyonPassed && clayPassed && glacierPassed && strikeDrivenPassed;
    std::printf("[volumetric-terrain] chart-rebase-invariance (50 km + 37 deg) maxSignedDistanceDelta=%.3e m "
                "strikeRot90Delta=%.3f m flip180=%.2e m foldFlip180=%.2e m plainFold=%.2e m zeroPolDip=%.2e m "
                "pass=%d\n",
                maximumDeltaMeters, strikeRotationDeltaMeters, nematicFlipDeltaMeters, nematicFoldFlipDeltaMeters,
                std::abs(undeformedPlainColumn.tectonicFoldWarpMeters),
                std::abs(zeroPolarityColumn.beddingDipOffsetMeters), passed ? 1 : 0);
    return passed;
}

[[nodiscard]] inline bool checkThreeDimensionalMeshNyquistAttenuation() {
    using namespace derivean::engine::regionalLandscape;
    using namespace derivean::engine::surfaceExplorer;

    bool fullNearFieldMatched = true;
    for (const double fineSpacingMeters : {0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0}) {
        const double attenuation = computeRegionalFilterWidthAttenuation(
            computeThreeDimensionalMeshRegionalFilterWidthMeters(fineSpacingMeters));
        if (attenuation != 1.0) {
            fullNearFieldMatched = false;
        }
    }

    const double intermediateHorizonAttenuation =
        computeRegionalFilterWidthAttenuation(computeThreeDimensionalMeshRegionalFilterWidthMeters(1'024.0));
    const bool intermediateHorizonVisible =
        intermediateHorizonAttenuation > 0.05 && intermediateHorizonAttenuation < 0.35;

    bool zeroFarFieldMatched = true;
    for (const double farSpacingMeters : {2'048.0, 4'096.0, 8'192.0, 16'384.0}) {
        const double attenuation = computeRegionalFilterWidthAttenuation(
            computeThreeDimensionalMeshRegionalFilterWidthMeters(farSpacingMeters));
        if (attenuation != 0.0) {
            zeroFarFieldMatched = false;
        }
    }

    constexpr std::array<double, 7U> octaveSpacingsMeters{64.0, 128.0, 256.0, 512.0, 1'024.0, 2'048.0, 4'096.0};
    double previousAttenuation = computeRegionalFilterWidthAttenuation(
        computeThreeDimensionalMeshRegionalFilterWidthMeters(octaveSpacingsMeters[0U]));
    double maximumOctaveStep = 0.0;
    bool monotoneAndSealedBySkirt = true;
    constexpr double benchmarkReliefAmplitudeMeters = 400.0;
    for (std::size_t index = 1U; index < octaveSpacingsMeters.size(); ++index) {
        const double currentAttenuation = computeRegionalFilterWidthAttenuation(
            computeThreeDimensionalMeshRegionalFilterWidthMeters(octaveSpacingsMeters[index]));
        const double attenuationStep = previousAttenuation - currentAttenuation;
        if (attenuationStep < -1.0e-12) {
            monotoneAndSealedBySkirt = false;
        }
        maximumOctaveStep = std::max(maximumOctaveStep, attenuationStep);
        const double fineChunkEdgeMeters = 16.0 * octaveSpacingsMeters[index - 1U];
        const double skirtDepthMeters = std::clamp(0.10 * fineChunkEdgeMeters, 0.06, 160.0);
        if (attenuationStep * benchmarkReliefAmplitudeMeters > skirtDepthMeters) {
            monotoneAndSealedBySkirt = false;
        }
        previousAttenuation = currentAttenuation;
    }

    const bool passed = fullNearFieldMatched && intermediateHorizonVisible && zeroFarFieldMatched &&
                        monotoneAndSealedBySkirt && maximumOctaveStep <= 0.30;
    std::printf("[volumetric-terrain] nyquist-mesh-attenuation nearOne=%d intermediate1024=%.3f farZero=%d "
                "maxOctaveStep=%.3f sealed400m=%d pass=%d\n",
                fullNearFieldMatched ? 1 : 0, intermediateHorizonAttenuation, zeroFarFieldMatched ? 1 : 0,
                maximumOctaveStep, monotoneAndSealedBySkirt ? 1 : 0, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::engine::test::volumetricInvariance
