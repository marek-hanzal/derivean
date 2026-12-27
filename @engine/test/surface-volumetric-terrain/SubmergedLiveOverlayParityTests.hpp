// Cohesive submerged live-edit water preservation, shoal emerging-rim clearing, and polar sea-ice 2.5D/Jolt collision
// punch-through parity regression suite (300 lines).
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

[[nodiscard]] inline bool checkSubmergedLiveOverlayAndSeaIceCollisionParity() {
    using namespace surfaceExplorer;
    using namespace volumetricFixtures;

    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));

    const auto makeWaterBasinPlanet = [&](double bedElevationMeters, float surfaceTemperatureKelvin,
                                          float seaIceFraction = 0.0f, float seaIceThicknessMeters = 0.0f) {
        auto planet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                   .baseElevationMeters = bedElevationMeters,
                                                                   .eastSlopeGradient = 0.0,
                                                                   .surfaceTemperatureKelvin = surfaceTemperatureKelvin,
                                                                   .coarseSiliciclasticMeters = 120.0f,
                                                                   .lithificationFraction = 0.85f,
                                                               });
        const std::size_t cellCount = planet->grid->totalCellCount;
        planet->hasAuthoritativeSurfaceWater = true;
        planet->hydrosphere.cellWaterDepthMeters.assign(cellCount, static_cast<float>(-bedElevationMeters));
        planet->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
        if (seaIceFraction > 0.0f && seaIceThicknessMeters > 0.0f) {
            planet->hasAuthoritativeSeaIce = true;
            planet->hydrosphere.cellSurfaceIceFraction.assign(cellCount, seaIceFraction);
            planet->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, seaIceThicknessMeters);
        }
        refreshPlanetarySurfaceReliefBounds(*planet);
        return planet;
    };

    const auto directionAtChart = [&](glm::dvec2 chartMeters) noexcept -> glm::dvec3 {
        return glm::normalize(surfaceDirectionToWorld(
            explorer, {chartMeters.x / testEarthRadiusMeters, 1.0, chartMeters.y / testEarthRadiusMeters}));
    };

    const auto makeCraterLedgerAt = [&](glm::dvec3 centerDirectionUnit, float rimRadiusMeters,
                                        float excavationDepthMeters, float rimHeightMeters) {
        auto ledger = std::make_shared<surfaceBolides::LiveBolideCraterLedger>();
        ledger->ledgerRevision = 1U;
        surfaceBolides::PersistentBolideCraterEdit edit{};
        edit.crater.centerDirectionX = static_cast<float>(centerDirectionUnit.x);
        edit.crater.centerDirectionY = static_cast<float>(centerDirectionUnit.y);
        edit.crater.centerDirectionZ = static_cast<float>(centerDirectionUnit.z);
        edit.crater.rimRadiusMeters = rimRadiusMeters;
        edit.crater.excavationDepthMeters = excavationDepthMeters;
        edit.crater.rimHeightMeters = rimHeightMeters;
        edit.preparedGeometry = simulation::crustalImpacts::prepareObliqueCraterGeometry(edit.crater);
        edit.planetRadiusMeters = testEarthRadiusMeters;
        edit.outerBoundingRadiusMeters = static_cast<double>(rimRadiusMeters) * 2.5;
        edit.minimumNormalDot = std::cos(edit.outerBoundingRadiusMeters / testEarthRadiusMeters);
        if (!ledger->craters.append(edit).has_value()) {
            return std::shared_ptr<surfaceBolides::LiveBolideCraterLedger>{};
        }
        return ledger;
    };

    const auto makeFissureLedgerAt = [&](glm::dvec3 centerDirectionUnit, double maximumDepthMeters) {
        auto ledger = std::make_shared<seismicMechanics::LiveSeismicLedger>();
        ledger->ledgerRevision = 1U;
        ledger->currentTimestamp = liveSurfaceTime::ExactLiveSurfaceTimestamp{1'005, 0.0};
        seismicMechanics::LocalCrustalElasticProperties elasticProperties{};
        seismicMechanics::AuthoritativeMeltAvailabilitySample dryMelt{.surfaceSkinTemperatureKelvin = 286.0};
        auto fissure = seismicMechanics::buildBrittleSeismicFissureEdit(
            409U, liveSurfaceTime::ExactLiveSurfaceTimestamp{1'000, 0.0}, centerDirectionUnit, explorer.east,
            testEarthRadiusMeters, 6.2, elasticProperties, dryMelt);
        fissure.halfLengthMeters = 14.0;
        fissure.maximumHalfWidthMeters = 1.8;
        fissure.maximumDepthMeters = maximumDepthMeters;
        fissure.branchHalfLengthMeters = 0.0;
        if (!ledger->fissures.append(fissure).has_value()) {
            return std::shared_ptr<seismicMechanics::LiveSeismicLedger>{};
        }
        return ledger;
    };

    // 1. Shallow -4 m basin: submerged 2.5D crater, fissure, and combined crater+fissure preserve open water,
    //    deepen effectiveWaterDepthMeters accurately, keep elevation at 0.0 m, and avoid double-darkening.
    const auto shallowPlanet = makeWaterBasinPlanet(-4.0, 286.0f);
    const auto shallowCraterLedger = makeCraterLedgerAt(explorer.up, 8.0f, 3.0f, 0.8f);
    const auto shallowFissureLedger = makeFissureLedgerAt(explorer.up, 2.75);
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
    const auto shoalPlanet = makeWaterBasinPlanet(-0.6, 286.0f);
    const auto shoalCraterLedger = makeCraterLedgerAt(explorer.up, 8.0f, 3.0f, 2.4f);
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
    //    volumetric support, and Jolt WALK fallback (no -3.7 m solid-bottom drop), while the raised rim emerges dry.
    const auto polarSeaIcePlanet = makeWaterBasinPlanet(-80.0, 252.0f, 0.99f, 2.4f);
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
    const auto polarCraterLedger = makeCraterLedgerAt(floeCenterDirection, 8.0f, 4.0f, 0.8f);
    const auto polarFissureLedger = makeFissureLedgerAt(floeCenterDirection, 2.75);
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

    const bool usesTwoDimensionalFallback =
        !shouldUseVolumetricTerrainCollision(polarWalker, &polarCraterRelief, testEarthRadiusMeters, walkFeet);
    const bool polarSeaIcePunchThroughValid =
        usesTwoDimensionalFallback && punchedCraterSample.oceanSurfaceDecomposition.hasWater &&
        punchedCraterSample.oceanSurfaceDecomposition.seaIceBlendWeight == 0.0f &&
        punchedCraterSample.oceanSurfaceDecomposition.seaIceConcentrationFraction == 0.0f &&
        punchedCraterSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters >= 79.0 &&
        std::abs(punchedCraterElevationMeters) < 1.0e-6 && punchedFissureSample.oceanSurfaceDecomposition.hasWater &&
        punchedFissureSample.oceanSurfaceDecomposition.seaIceBlendWeight == 0.0f &&
        std::abs(punchedFissureElevationMeters) < 1.0e-6 && std::abs(tileCenterElevationMeters) < 1.0e-4 &&
        volumetricCraterSupport.has_value() && std::abs(*volumetricCraterSupport) < 1.0e-4 &&
        !polarRimSample.oceanSurfaceDecomposition.hasWater && polarRimElevationMeters > 0.5 &&
        volumetricRimSupport.has_value() && std::abs(*volumetricRimSupport - polarRimElevationMeters) < 0.05 &&
        !collision.hasActiveVolumetricTerrainCollision() && lastWalkStep.onGround && std::abs(walkFeet.y) < 0.12;

    if (!shallowSubmergedValid || !shoalEmergingRimValid || !polarSeaIcePunchThroughValid) {
        std::fprintf(stderr,
                     "[FAIL] SubmergedLiveOverlayParity: shallow=%d shoalRim=%d polarSeaIce=%d "
                     "(craterWater=%d craterElev=%.3f craterDepth=%.2f fissureWater=%d rimWater=%d rimElev=%.3f "
                     "polarWater=%d polarIce=%.2f polarElev=%.3f tileElev=%.3f walkY=%.3f)\n",
                     shallowSubmergedValid ? 1 : 0, shoalEmergingRimValid ? 1 : 0, polarSeaIcePunchThroughValid ? 1 : 0,
                     craterSample.oceanSurfaceDecomposition.hasWater ? 1 : 0, craterElevationMeters,
                     craterSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters,
                     fissureSample.oceanSurfaceDecomposition.hasWater ? 1 : 0,
                     shoalRimSample.oceanSurfaceDecomposition.hasWater ? 1 : 0, shoalRimElevationMeters,
                     punchedCraterSample.oceanSurfaceDecomposition.hasWater ? 1 : 0,
                     punchedCraterSample.oceanSurfaceDecomposition.seaIceBlendWeight, punchedCraterElevationMeters,
                     tileCenterElevationMeters, walkFeet.y);
        return false;
    }
    std::printf("[submerged-overlay-parity] PASS shallowDepth=%.2f m shoalRim=%.2f m polarPunchElev=%.3f m "
                "tileElev=%.3f m joltWalkY=%.3f m\n",
                craterSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters, shoalRimElevationMeters,
                punchedCraterElevationMeters, tileCenterElevationMeters, walkFeet.y);
    return true;
}

} // namespace derivean::engine::test::submergedOverlayParity
