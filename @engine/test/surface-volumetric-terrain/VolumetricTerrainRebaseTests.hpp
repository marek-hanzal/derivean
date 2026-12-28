#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::engine::test::volumetricInvariance {

using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] inline bool checkChartRebaseInvariance() {
    const auto firstExplorer = makeMidLatitudeVolumetricExplorer();
    const glm::dvec3 shiftedUp = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
        firstExplorer, {40'000.0 / testEarthRadiusMeters, 1.0, 30'000.0 / testEarthRadiusMeters}));
    glm::dvec3 shiftedEast{};
    glm::dvec3 shiftedNorth{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(shiftedUp, shiftedEast, shiftedNorth);
    constexpr double twistRadians = 0.6457718232379019;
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
    const SyntheticVolumetricPlanetConfiguration steepConfiguration{.baseElevationMeters = 120.0,
                                                                    .eastSlopeGradient = 1.15,
                                                                    .coarseSiliciclasticMeters = 240.0f,
                                                                    .fineSiliciclasticMeters = 160.0f,
                                                                    .lithificationFraction = 0.90f,
                                                                    .brittleDamage = 0.45f};
    const bool steepPassed = verifyPlanetRegime(steepConfiguration, "steep-wall", maximumDeltaMeters);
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
    SyntheticVolumetricPlanetConfiguration rotatedStrikeConfiguration = steepConfiguration;
    rotatedStrikeConfiguration.principalStrikeEast = 1.0f;
    rotatedStrikeConfiguration.principalStrikeNorth = 0.0f;
    const auto baseStrikePlanet = buildSyntheticVolumetricPlanet(firstExplorer, steepConfiguration);
    const auto rotatedStrikePlanet = buildSyntheticVolumetricPlanet(firstExplorer, rotatedStrikeConfiguration);
    const auto flippedStrikePlanet = buildSyntheticVolumetricPlanet(firstExplorer, steepConfiguration);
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
    const auto zeroPolarityPlanet = buildSyntheticVolumetricPlanet(firstExplorer, steepConfiguration);
    zeroPolarityPlanet->processFields.deformation.scarpPolarityCrossStrike.assign(
        zeroPolarityPlanet->grid->totalCellCount, 0.0f);
    const VolumetricTerrainColumnContext zeroPolarityColumn = sampleVolumetricTerrainColumn(
        firstExplorer, *zeroPolarityPlanet, testEarthRadiusMeters, {12.5, -7.25}, strikeHint, 0.25, 1.0);
    const bool strikeDrivenPassed = strikeRotationDeltaMeters > 0.1 && nematicFlipDeltaMeters < 1.0e-12 &&
                                    nematicFoldFlipDeltaMeters < 1.0e-12 &&
                                    std::abs(undeformedPlainColumn.tectonicFoldWarpMeters) < 1.0e-6 &&
                                    std::abs(zeroPolarityColumn.beddingDipOffsetMeters) < 1.0e-12;
    const bool passed = steepPassed && clayPassed && glacierPassed && strikeDrivenPassed;
    std::printf("[volumetric-terrain] chart-rebase-invariance (50 km + 37 deg) maxSignedDistanceDelta=%.3e m "
                "strikeRot90Delta=%.3f m flip180=%.2e m foldFlip180=%.2e m plainFold=%.2e m zeroPolDip=%.2e m "
                "pass=%d\n",
                maximumDeltaMeters, strikeRotationDeltaMeters, nematicFlipDeltaMeters, nematicFoldFlipDeltaMeters,
                std::abs(undeformedPlainColumn.tectonicFoldWarpMeters),
                std::abs(zeroPolarityColumn.beddingDipOffsetMeters), passed ? 1 : 0);
    return passed;
}

} // namespace derivean::engine::test::volumetricInvariance
