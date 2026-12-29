// Cohesive submerged live-edit water preservation, shoal emerging-rim clearing, polar sea-ice punch-through & dent
// retention, and SWE coastal wave run-up parity regression suite (428 lines).
#pragma once

#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-collision-tile/fn/InternalSurfaceCollisionTileHelpers.hpp"
#include "surface-explorer/fn/EvaluateVolumetricSurfaceSupport.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/fn/RefreshVolumetricTerrainCollisionBody.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/ApplyLiveSurfaceEditLedgers.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>

namespace derivean::engine::test::submergedOverlayParity {

[[nodiscard]] inline std::shared_ptr<surfaceExplorer::PlanetarySurfaceRelief> buildSyntheticWaterBasinPlanet(
    const surfaceExplorer::SurfaceExplorer& explorer, double bedElevationMeters, float surfaceTemperatureKelvin,
    float seaIceFraction = 0.0f, float seaIceThicknessMeters = 0.0f) {
    auto planet = volumetricFixtures::buildSyntheticVolumetricPlanet(
        explorer, volumetricFixtures::SyntheticVolumetricPlanetConfiguration{
                      .baseElevationMeters = bedElevationMeters,
                      .eastSlopeGradient = 0.0,
                      .surfaceTemperatureKelvin = surfaceTemperatureKelvin,
                      .coarseSiliciclasticMeters = 120.0f,
                      .lithificationFraction = 0.85f,
                  });
    const std::size_t cellCount = planet->grid->totalCellCount;
    planet->hasAuthoritativeSurfaceWater = true;
    planet->hydrosphere.cellWaterDepthMeters.assign(cellCount, static_cast<float>(std::max(0.0, -bedElevationMeters)));
    planet->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    if (seaIceFraction > 0.0f && seaIceThicknessMeters > 0.0f) {
        planet->hasAuthoritativeSeaIce = true;
        planet->hydrosphere.cellSurfaceIceFraction.assign(cellCount, seaIceFraction);
        planet->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, seaIceThicknessMeters);
    }
    surfaceExplorer::refreshPlanetarySurfaceReliefBounds(*planet);
    return planet;
}

[[nodiscard]] inline std::shared_ptr<surfaceBolides::LiveBolideCraterLedger> buildSyntheticLiveCraterLedger(
    glm::dvec3 centerDirectionUnit, float rimRadiusMeters, float excavationDepthMeters, float rimHeightMeters,
    double peakShockFloorTemperatureKelvin = 1900.0, double ambientFloorTemperatureKelvin = 290.0,
    std::uint64_t ledgerRevision = 1U) {
    auto ledger = std::make_shared<surfaceBolides::LiveBolideCraterLedger>();
    ledger->ledgerRevision = ledgerRevision;
    surfaceBolides::PersistentBolideCraterEdit edit{};
    edit.crater.centerDirectionX = static_cast<float>(centerDirectionUnit.x);
    edit.crater.centerDirectionY = static_cast<float>(centerDirectionUnit.y);
    edit.crater.centerDirectionZ = static_cast<float>(centerDirectionUnit.z);
    edit.crater.rimRadiusMeters = rimRadiusMeters;
    edit.crater.excavationDepthMeters = excavationDepthMeters;
    edit.crater.rimHeightMeters = rimHeightMeters;
    edit.preparedGeometry = simulation::crustalImpacts::prepareObliqueCraterGeometry(edit.crater);
    edit.planetRadiusMeters = volumetricFixtures::testEarthRadiusMeters;
    edit.outerBoundingRadiusMeters = static_cast<double>(rimRadiusMeters) * 2.5;
    edit.minimumNormalDot = std::cos(edit.outerBoundingRadiusMeters / volumetricFixtures::testEarthRadiusMeters);
    edit.peakShockFloorTemperatureKelvin = peakShockFloorTemperatureKelvin;
    edit.ambientFloorTemperatureKelvin = ambientFloorTemperatureKelvin;
    if (!ledger->craters.append(edit).has_value()) {
        return {};
    }
    return ledger;
}

[[nodiscard]] inline std::shared_ptr<seismicMechanics::LiveSeismicLedger> buildSyntheticLiveFissureLedger(
    const surfaceExplorer::SurfaceExplorer& explorer, glm::dvec3 centerDirectionUnit, double maximumDepthMeters,
    std::uint64_t ledgerRevision = 1U) {
    auto ledger = std::make_shared<seismicMechanics::LiveSeismicLedger>();
    ledger->ledgerRevision = ledgerRevision;
    ledger->currentTimestamp = liveSurfaceTime::ExactLiveSurfaceTimestamp{1'005, 0.0};
    seismicMechanics::LocalCrustalElasticProperties elasticProperties{};
    seismicMechanics::AuthoritativeMeltAvailabilitySample dryMelt{.surfaceSkinTemperatureKelvin = 286.0};
    auto fissure = seismicMechanics::buildBrittleSeismicFissureEdit(
        409U, liveSurfaceTime::ExactLiveSurfaceTimestamp{1'000, 0.0}, centerDirectionUnit, explorer.east,
        volumetricFixtures::testEarthRadiusMeters, 6.2, elasticProperties, dryMelt);
    fissure.halfLengthMeters = 14.0;
    fissure.maximumHalfWidthMeters = 1.8;
    fissure.maximumDepthMeters = maximumDepthMeters;
    fissure.branchHalfLengthMeters = 0.0;
    if (!ledger->fissures.append(fissure).has_value()) {
        return {};
    }
    return ledger;
}

[[nodiscard]] inline bool checkSubmergedLiveOverlayAndSeaIceCollisionParity() {
    using namespace surfaceExplorer;
    using namespace volumetricFixtures;

    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));

    const auto directionAtChart = [&](glm::dvec2 chartMeters) noexcept -> glm::dvec3 {
        return glm::normalize(surfaceDirectionToWorld(
            explorer, {chartMeters.x / testEarthRadiusMeters, 1.0, chartMeters.y / testEarthRadiusMeters}));
    };

    // 1. Shallow -4 m basin: submerged 2.5D crater, fissure, and combined crater+fissure preserve open water,
    //    deepen effectiveWaterDepthMeters accurately, keep elevation at 0.0 m, and avoid double-darkening.
    const auto shallowPlanet = buildSyntheticWaterBasinPlanet(explorer, -4.0, 286.0f);
    const auto shallowCraterLedger = buildSyntheticLiveCraterLedger(explorer.up, 8.0f, 3.0f, 0.8f);
    const auto shallowFissureLedger = buildSyntheticLiveFissureLedger(explorer, explorer.up, 2.75);
    if (!shallowCraterLedger || !shallowFissureLedger) {
        return false;
    }
    const SurfaceRelief shallowBaseRelief{.planetaryCells = shallowPlanet, .baseRevision = 1U, .revision = 1U};
    const SurfaceRelief shallowCraterRelief{
        .planetaryCells = shallowPlanet, .liveBolideCraters = shallowCraterLedger, .baseRevision = 1U, .revision = 2U};
    const SurfaceRelief shallowFissureRelief{
        .planetaryCells = shallowPlanet, .liveSeismicEdits = shallowFissureLedger, .baseRevision = 1U, .revision = 3U};
    const SurfaceRelief shallowCombinedRelief{
        .planetaryCells = shallowPlanet,
        .liveBolideCraters = shallowCraterLedger,
        .liveSeismicEdits = shallowFissureLedger,
        .baseRevision = 1U,
        .revision = 4U,
    };

    std::uint32_t hint = invalidDelaunayTriangleHint;
    double baseElevationMeters = 0.0;
    const auto baseSample = sampleSurfaceReliefWithHint(shallowBaseRelief, explorer.up, hint, &baseElevationMeters);
    double craterElevationMeters = 0.0;
    const auto craterSample =
        sampleSurfaceReliefWithHint(shallowCraterRelief, explorer.up, hint, &craterElevationMeters);
    double fissureElevationMeters = 0.0;
    const auto fissureSample =
        sampleSurfaceReliefWithHint(shallowFissureRelief, explorer.up, hint, &fissureElevationMeters);
    double combinedElevationMeters = 0.0;
    const auto combinedSample =
        sampleSurfaceReliefWithHint(shallowCombinedRelief, explorer.up, hint, &combinedElevationMeters);

    const glm::vec3 expectedCraterWaterAlbedo = evaluatePopeFryWaterAlbedoRgb(
        craterSample.oceanSurfaceDecomposition.dryBedAlbedoRgb,
        craterSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters,
        static_cast<double>(craterSample.oceanSurfaceDecomposition.seabedWetnessFraction));
    const glm::vec3 expectedFissureWaterAlbedo = evaluatePopeFryWaterAlbedoRgb(
        fissureSample.oceanSurfaceDecomposition.dryBedAlbedoRgb,
        fissureSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters,
        static_cast<double>(fissureSample.oceanSurfaceDecomposition.seabedWetnessFraction));
    const bool shallowSubmergedValid =
        baseSample.oceanSurfaceDecomposition.hasWater && craterSample.oceanSurfaceDecomposition.hasWater &&
        std::abs(craterElevationMeters) < 1.0e-6 &&
        std::abs(craterSample.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters) < 1.0e-6 &&
        craterSample.oceanSurfaceDecomposition.solidBedElevationMeters <
            baseSample.oceanSurfaceDecomposition.solidBedElevationMeters - 1.5 &&
        std::abs(craterSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters -
                 (-craterSample.oceanSurfaceDecomposition.solidBedElevationMeters)) < 1.0e-6 &&
        glm::length(craterSample.matteAlbedoRgb - expectedCraterWaterAlbedo) < 1.0e-5f &&
        fissureSample.oceanSurfaceDecomposition.hasWater && std::abs(fissureElevationMeters) < 1.0e-6 &&
        fissureSample.oceanSurfaceDecomposition.solidBedElevationMeters <
            baseSample.oceanSurfaceDecomposition.solidBedElevationMeters - 1.0 &&
        std::abs(fissureSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters -
                 (-fissureSample.oceanSurfaceDecomposition.solidBedElevationMeters)) < 1.0e-6 &&
        glm::length(fissureSample.matteAlbedoRgb - expectedFissureWaterAlbedo) < 1.0e-5f &&
        combinedSample.oceanSurfaceDecomposition.hasWater && std::abs(combinedElevationMeters) < 1.0e-6 &&
        combinedSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters >
            craterSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters + 1.0;

    // 2. Shoal -0.6 m basin with raised rim (+2.4 m): bowl stays submerged at 0.0 m; rim emerges dry above sea level.
    const auto shoalPlanet = buildSyntheticWaterBasinPlanet(explorer, -0.6, 286.0f);
    const auto shoalCraterLedger = buildSyntheticLiveCraterLedger(explorer.up, 8.0f, 3.0f, 2.4f);
    if (!shoalCraterLedger) {
        return false;
    }
    const SurfaceRelief shoalCraterRelief{
        .planetaryCells = shoalPlanet, .liveBolideCraters = shoalCraterLedger, .baseRevision = 1U, .revision = 5U};
    double shoalBowlElevationMeters = 0.0;
    const auto shoalBowlSample =
        sampleSurfaceReliefWithHint(shoalCraterRelief, explorer.up, hint, &shoalBowlElevationMeters);
    double shoalRimElevationMeters = 0.0;
    const auto shoalRimSample =
        sampleSurfaceReliefWithHint(shoalCraterRelief, directionAtChart({8.0, 0.0}), hint, &shoalRimElevationMeters);
    const glm::vec3 wetCounterfactualRimAlbedo = evaluateLeknerDorfWetRockAlbedoRgb(shoalRimSample.matteAlbedoRgb, 1.0);
    const bool shoalEmergingRimValid =
        shoalBowlSample.oceanSurfaceDecomposition.hasWater && std::abs(shoalBowlElevationMeters) < 1.0e-6 &&
        shoalBowlSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters > 2.0 &&
        !shoalRimSample.oceanSurfaceDecomposition.hasWater &&
        shoalRimSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters == 0.0 && shoalRimElevationMeters > 0.5 &&
        glm::length(shoalRimSample.matteAlbedoRgb - wetCounterfactualRimAlbedo) > 0.01f;

    // 3. Continuous polar sea ice punched through by a live crater and a live fissure:
    //    yields open liquid water at 0.0 m (seaIceBlendWeight == 0.0f) across 2.5D relief, 2.5D collision tiles,
    //    volumetric support, and Jolt WALK fallback (no -3.7 m solid-bottom drop), while the raised rim retains
    //    floating sea ice and defers cleanly to 2.5D continuous support.
    const auto polarSeaIcePlanet = buildSyntheticWaterBasinPlanet(explorer, -80.0, 252.0f, 0.99f, 2.4f);
    const SurfaceRelief polarBaseRelief{.planetaryCells = polarSeaIcePlanet, .baseRevision = 2U, .revision = 1U};
    glm::dvec2 floeChartMeters{0.0, 0.0};
    double preEditIceElevationMeters = 0.0;
    SurfaceMaterialSample preEditIceSample{};
    bool foundConsolidatedFloe = false;
    for (int probeStep = 0; probeStep < 32; ++probeStep) {
        floeChartMeters = {static_cast<double>(probeStep) * 3.0, 0.0};
        preEditIceSample = sampleSurfaceReliefWithHint(polarBaseRelief, directionAtChart(floeChartMeters), hint,
                                                       &preEditIceElevationMeters);
        if (preEditIceSample.oceanSurfaceDecomposition.hasWater &&
            preEditIceSample.oceanSurfaceDecomposition.seaIceBlendWeight >= 0.50f && preEditIceElevationMeters > 0.05) {
            foundConsolidatedFloe = true;
            break;
        }
    }
    const glm::dvec3 floeCenterDirection = directionAtChart(floeChartMeters);
    const auto polarCraterLedger = buildSyntheticLiveCraterLedger(floeCenterDirection, 8.0f, 4.0f, 0.8f);
    const auto polarFissureLedger = buildSyntheticLiveFissureLedger(explorer, floeCenterDirection, 2.75);
    if (!foundConsolidatedFloe || !polarCraterLedger || !polarFissureLedger) {
        return false;
    }
    const SurfaceRelief polarCraterRelief{
        .planetaryCells = polarSeaIcePlanet,
        .liveBolideCraters = polarCraterLedger,
        .baseRevision = 2U,
        .revision = 2U,
    };
    const SurfaceRelief polarFissureRelief{
        .planetaryCells = polarSeaIcePlanet,
        .liveSeismicEdits = polarFissureLedger,
        .baseRevision = 2U,
        .revision = 3U,
    };

    double punchedCraterElevationMeters = 0.0;
    const auto punchedCraterSample =
        sampleSurfaceReliefWithHint(polarCraterRelief, floeCenterDirection, hint, &punchedCraterElevationMeters);
    double punchedFissureElevationMeters = 0.0;
    const auto punchedFissureSample =
        sampleSurfaceReliefWithHint(polarFissureRelief, floeCenterDirection, hint, &punchedFissureElevationMeters);
    const glm::dvec2 polarRimChartMeters{floeChartMeters.x + 8.0, floeChartMeters.y};
    double polarRimElevationMeters = 0.0;
    const auto polarRimSample = sampleSurfaceReliefWithHint(polarCraterRelief, directionAtChart(polarRimChartMeters),
                                                            hint, &polarRimElevationMeters);

    const glm::ivec2 centerCollisionCell{
        static_cast<int>(std::lround(floeChartMeters.x * static_cast<double>(surfaceCellsPerMeter))),
        static_cast<int>(std::lround(floeChartMeters.y * static_cast<double>(surfaceCellsPerMeter))),
    };
    std::uint32_t collisionHint = invalidDelaunayTriangleHint;
    const double tileCenterElevationMeters = detail::sampleSurfaceCollisionCornerElevationMeters(
        explorer, polarCraterRelief, *polarSeaIcePlanet, testEarthRadiusMeters, centerCollisionCell, true,
        collisionHint, nullptr, nullptr);
    const auto volumetricCraterSupport = detail::evaluateVolumetricColumnTopSurfaceElevationMeters(
        explorer, polarCraterRelief, testEarthRadiusMeters, floeChartMeters, hint);
    const auto volumetricRimSupport = detail::evaluateVolumetricColumnTopSurfaceElevationMeters(
        explorer, polarCraterRelief, testEarthRadiusMeters, polarRimChartMeters, hint);
    SurfaceExplorer rimSupportProbeExplorer = explorer;
    rimSupportProbeExplorer.chartMeters = polarRimChartMeters;
    const double resolvedRimGroundElevationMeters =
        readSurfaceExplorerGroundElevationMeters(rimSupportProbeExplorer, testEarthRadiusMeters, &polarCraterRelief);

    SurfaceExplorer polarWalker = explorer;
    polarWalker.flying = false;
    polarWalker.chartMeters = floeChartMeters;
    SurfacePlayerCollision collision{};
    glm::dvec3 walkFeet{floeChartMeters.x, 0.25, floeChartMeters.y};
    double walkVerticalSpeed = 0.0;
    SurfacePlayerCollisionResult lastWalkStep{};
    for (int stepIndex = 0; stepIndex < 20; ++stepIndex) {
        lastWalkStep = collision.move(polarWalker, &polarCraterRelief, testEarthRadiusMeters, walkFeet, {0.0, 0.0, 0.0},
                                      0.0, walkVerticalSpeed, false, 9.81, 0.05);
        walkFeet = lastWalkStep.feetMeters;
        walkVerticalSpeed = lastWalkStep.verticalMetersPerSecond;
    }

    const bool usesUnifiedVolumetricCollision =
        shouldUseVolumetricTerrainCollision(polarWalker, &polarCraterRelief, testEarthRadiusMeters, walkFeet);
    const float preEditPolarIceConcentration = preEditIceSample.oceanSurfaceDecomposition.seaIceConcentrationFraction;
    const bool polarSeaIcePunchThroughValid =
        usesUnifiedVolumetricCollision && punchedCraterSample.oceanSurfaceDecomposition.hasWater &&
        punchedCraterSample.oceanSurfaceDecomposition.seaIceBlendWeight == 0.0f &&
        punchedCraterSample.oceanSurfaceDecomposition.seaIceFreeboardDeltaMeters == 0.0 &&
        std::abs(punchedCraterSample.oceanSurfaceDecomposition.seaIceConcentrationFraction -
                 preEditPolarIceConcentration) < 1.0e-5f &&
        preEditPolarIceConcentration >= 0.90f &&
        punchedCraterSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters >= 79.0 &&
        std::abs(punchedCraterElevationMeters) < 1.0e-6 && punchedFissureSample.oceanSurfaceDecomposition.hasWater &&
        punchedFissureSample.oceanSurfaceDecomposition.seaIceBlendWeight == 0.0f &&
        std::abs(punchedFissureSample.oceanSurfaceDecomposition.seaIceConcentrationFraction -
                 preEditPolarIceConcentration) < 1.0e-5f &&
        std::abs(punchedFissureElevationMeters) < 1.0e-6 && std::abs(tileCenterElevationMeters) < 1.0e-4 &&
        volumetricCraterSupport.has_value() && std::abs(*volumetricCraterSupport) < 1.0e-4 &&
        polarRimSample.oceanSurfaceDecomposition.hasWater &&
        polarRimSample.oceanSurfaceDecomposition.seaIceBlendWeight >= 0.50f &&
        polarRimSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters >= 79.0 &&
        std::abs(polarRimSample.oceanSurfaceDecomposition.seaIceFreeboardDeltaMeters - polarRimElevationMeters) <
            1.0e-6 &&
        polarRimSample.opticalProperties.snowIceCover > 0.5f && polarRimElevationMeters > 0.5 &&
        !volumetricRimSupport.has_value() &&
        std::abs(resolvedRimGroundElevationMeters - polarRimElevationMeters) < 1.0e-4 &&
        collision.hasActiveVolumetricTerrainCollision() && lastWalkStep.onGround && std::abs(walkFeet.y) < 0.12;

    // 4. Shallow non-punching crater dent, shallow non-punching fissure, and outer ejecta apron on thick polar sea ice
    //    retain floating ocean+sea-ice state, updated freeboard, and snow/ice optics with exact collision parity.
    const auto shallowPolarDentLedger =
        buildSyntheticLiveCraterLedger(floeCenterDirection, 8.0f, 0.12f, 0.05f, 252.0, 252.0);
    const auto shallowPolarFissureLedger = buildSyntheticLiveFissureLedger(explorer, floeCenterDirection, 0.16);
    if (!shallowPolarDentLedger || !shallowPolarFissureLedger) {
        return false;
    }
    const SurfaceRelief shallowPolarDentRelief{
        .planetaryCells = polarSeaIcePlanet,
        .liveBolideCraters = shallowPolarDentLedger,
        .baseRevision = 2U,
        .revision = 4U,
    };
    const SurfaceRelief shallowPolarFissureRelief{
        .planetaryCells = polarSeaIcePlanet,
        .liveSeismicEdits = shallowPolarFissureLedger,
        .baseRevision = 2U,
        .revision = 5U,
    };
    double shallowDentElevationMeters = 0.0;
    const auto shallowDentSample =
        sampleSurfaceReliefWithHint(shallowPolarDentRelief, floeCenterDirection, hint, &shallowDentElevationMeters);
    const double shallowDentTileElevationMeters = detail::sampleSurfaceCollisionCornerElevationMeters(
        explorer, shallowPolarDentRelief, *polarSeaIcePlanet, testEarthRadiusMeters, centerCollisionCell, true,
        collisionHint, nullptr, nullptr);
    double shallowFissureDentElevationMeters = 0.0;
    const auto shallowFissureDentSample = sampleSurfaceReliefWithHint(shallowPolarFissureRelief, floeCenterDirection,
                                                                      hint, &shallowFissureDentElevationMeters);
    const glm::dvec2 polarApronChartMeters{floeChartMeters.x + 11.0, floeChartMeters.y};
    double polarApronElevationMeters = 0.0;
    const auto polarApronSample = sampleSurfaceReliefWithHint(
        polarCraterRelief, directionAtChart(polarApronChartMeters), hint, &polarApronElevationMeters);
    const bool shallowPolarIceRetentionValid =
        shallowDentSample.oceanSurfaceDecomposition.hasWater &&
        shallowDentSample.oceanSurfaceDecomposition.seaIceBlendWeight >= 0.50f && shallowDentElevationMeters > 0.02 &&
        shallowDentElevationMeters < preEditIceElevationMeters - 0.03 &&
        std::abs(shallowDentSample.oceanSurfaceDecomposition.seaIceFreeboardDeltaMeters - shallowDentElevationMeters) <
            1.0e-6 &&
        shallowDentSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters >= 79.0 &&
        shallowDentSample.oceanSurfaceDecomposition.seaIceThicknessMeters > 0.1f &&
        shallowDentSample.opticalProperties.snowIceCover > 0.5f &&
        std::abs(shallowDentTileElevationMeters - shallowDentElevationMeters) < 1.0e-4 &&
        shallowFissureDentSample.oceanSurfaceDecomposition.hasWater &&
        shallowFissureDentSample.oceanSurfaceDecomposition.seaIceBlendWeight >= 0.50f &&
        shallowFissureDentElevationMeters > 0.02 && shallowFissureDentSample.opticalProperties.snowIceCover > 0.5f &&
        polarApronSample.oceanSurfaceDecomposition.hasWater &&
        polarApronSample.oceanSurfaceDecomposition.seaIceBlendWeight >= 0.50f &&
        polarApronSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters >= 79.0 &&
        polarApronSample.opticalProperties.snowIceCover > 0.5f;

    // 5. SWE coastal wave run-up onto dry beach (solidBed=+0.20 m, waterRef=0.0 m, waveDisp=+0.50 m, depth=0.30 m):
    //    preEditTrueBedElevationMeters must compare against liquidWaterElevationMeters (+0.50 m), not waterRef (0.0 m),
    //    so bowl excavation preserves the exact +0.20 m bed and a +0.50 m rim emerges dry above the +0.50 m run-up.
    const auto runupCraterLedger = buildSyntheticLiveCraterLedger(explorer.up, 8.0f, 1.0f, 0.6f, 286.0, 286.0);
    if (!runupCraterLedger) {
        return false;
    }
    const SurfaceRelief runupCraterRelief{.liveBolideCraters = runupCraterLedger, .baseRevision = 3U, .revision = 1U};
    const auto makeRunupBeachSample = [&]() noexcept {
        SurfaceMaterialSample sample{};
        sample.surfaceTemperatureKelvin = 286.0f;
        sample.matteAlbedoRgb = {0.06f, 0.12f, 0.16f};
        sample.oceanSurfaceDecomposition = OceanAndSeaIceSurfaceDecomposition{
            .solidBedElevationMeters = 0.20,
            .effectiveWaterDepthMeters = 0.30,
            .planetaryWaterDepthMeters = 0.0,
            .waterSurfaceReferenceElevationMeters = 0.0,
            .liquidWaveDisplacementMeters = 0.50,
            .seabedWetnessFraction = 1.0f,
            .dryBedAlbedoRgb = {0.28f, 0.25f, 0.20f},
            .hasWater = true,
            .hasNearbyWaterSurface = true,
        };
        return sample;
    };
    SurfaceMaterialSample runupBowlSample = makeRunupBeachSample();
    double runupBowlElevationMeters = 0.50;
    const bool runupBowlApplied = applyLiveSurfaceEditLedgersToSample(runupCraterRelief, explorer.up, false,
                                                                      runupBowlSample, runupBowlElevationMeters);
    SurfaceMaterialSample runupRimSample = makeRunupBeachSample();
    double runupRimElevationMeters = 0.50;
    const bool runupRimApplied = applyLiveSurfaceEditLedgersToSample(runupCraterRelief, directionAtChart({8.0, 0.0}),
                                                                     false, runupRimSample, runupRimElevationMeters);
    const bool coastalRunupWaveValid =
        runupBowlApplied && runupBowlSample.oceanSurfaceDecomposition.hasWater &&
        std::abs(runupBowlElevationMeters - 0.50) < 1.0e-6 &&
        runupBowlSample.oceanSurfaceDecomposition.solidBedElevationMeters > -0.95 &&
        runupBowlSample.oceanSurfaceDecomposition.solidBedElevationMeters < -0.55 &&
        std::abs(runupBowlSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters -
                 (0.50 - runupBowlSample.oceanSurfaceDecomposition.solidBedElevationMeters)) < 1.0e-6 &&
        runupRimApplied && !runupRimSample.oceanSurfaceDecomposition.hasWater && runupRimElevationMeters > 0.55;

    if (!shallowSubmergedValid || !shoalEmergingRimValid || !polarSeaIcePunchThroughValid ||
        !shallowPolarIceRetentionValid || !coastalRunupWaveValid) {
        std::fprintf(stderr,
                     "[FAIL] SubmergedLiveOverlayParity: shallow=%d shoalRim=%d polarSeaIce=%d shallowDent=%d "
                     "runupWave=%d (craterWater=%d craterElev=%.3f craterDepth=%.2f fissureWater=%d rimWater=%d "
                     "rimElev=%.3f polarWater=%d polarIce=%.2f polarConc=%.2f polarElev=%.3f tileElev=%.3f "
                     "walkY=%.3f dentElev=%.3f dentIce=%.2f dentSnow=%.2f runupBowlBed=%.3f runupRimElev=%.3f)\n",
                     shallowSubmergedValid ? 1 : 0, shoalEmergingRimValid ? 1 : 0, polarSeaIcePunchThroughValid ? 1 : 0,
                     shallowPolarIceRetentionValid ? 1 : 0, coastalRunupWaveValid ? 1 : 0,
                     craterSample.oceanSurfaceDecomposition.hasWater ? 1 : 0, craterElevationMeters,
                     craterSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters,
                     fissureSample.oceanSurfaceDecomposition.hasWater ? 1 : 0,
                     shoalRimSample.oceanSurfaceDecomposition.hasWater ? 1 : 0, shoalRimElevationMeters,
                     punchedCraterSample.oceanSurfaceDecomposition.hasWater ? 1 : 0,
                     punchedCraterSample.oceanSurfaceDecomposition.seaIceBlendWeight,
                     punchedCraterSample.oceanSurfaceDecomposition.seaIceConcentrationFraction,
                     punchedCraterElevationMeters, tileCenterElevationMeters, walkFeet.y, shallowDentElevationMeters,
                     shallowDentSample.oceanSurfaceDecomposition.seaIceBlendWeight,
                     shallowDentSample.opticalProperties.snowIceCover,
                     runupBowlSample.oceanSurfaceDecomposition.solidBedElevationMeters, runupRimElevationMeters);
        return false;
    }
    std::printf("[submerged-overlay-parity] PASS shallowDepth=%.2f m shoalRim=%.2f m polarPunchElev=%.3f m "
                "polarConc=%.2f dentElev=%.3f m dentSnow=%.2f runupBed=%.3f m runupRim=%.3f m joltWalkY=%.3f m\n",
                craterSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters, shoalRimElevationMeters,
                punchedCraterElevationMeters, punchedCraterSample.oceanSurfaceDecomposition.seaIceConcentrationFraction,
                shallowDentElevationMeters, shallowDentSample.opticalProperties.snowIceCover,
                runupBowlSample.oceanSurfaceDecomposition.solidBedElevationMeters, runupRimElevationMeters, walkFeet.y);
    return true;
}

} // namespace derivean::engine::test::submergedOverlayParity
