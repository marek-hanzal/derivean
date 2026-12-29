#include "stratified-continuum/StratifiedContinuumTests.hpp"

#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/EvaluateVolumetricSurfaceSupport.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceSupport.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

bool verifySubCellEdgeContinuityAndSteepCliffLinearity() {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    const auto makeSpan = [&](double bottom, double top) noexcept {
        return makeStratifiedColumnSpan(bottom, top, coarseSiliciclasticEndMemberSolidRowIndex, 0.20, 0.80, 0.0, 293.15,
                                        aqueousCarrierFluidRowIndex, 0.05, zeroSolutes, catalog);
    };
    std::vector<std::vector<StratifiedColumnSpan>> columns(16U);
    for (std::uint32_t northIndex = 0U; northIndex < 4U; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < 4U; ++eastIndex) {
            auto& column = columns[northIndex * 4U + eastIndex];
            if (eastIndex == 0U) {
                column.push_back(makeSpan(0.0, 2.0));
                column.push_back(makeSpan(6.0, 8.0));
            } else if (eastIndex == 1U) {
                column.push_back(makeSpan(0.0, 0.5));
            } else {
                column.push_back(makeSpan(0.0, 10.5));
            }
        }
    }
    const SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    const auto edgeTile = buildExplicitStratifiedMatterVolumeTile(
        StratifiedMatterVolumeTileKey{explicitStratifiedTileCubeFaceIndex, 91U, 91U}, explorer.up, explorer.east,
        -explorer.south, testEarthRadiusMeters, 0.0, catalog,
        buildStratifiedVolumeFromColumnSpans(4U, 4U, 1.0, -2.0, -2.0, 0.0, std::move(columns), catalog));

    for (const double elevationMeters : {1.0, 3.0, 5.0, 7.0, 9.0}) {
        const glm::dvec3 leftDirectionUnit =
            glm::normalize(explorer.up + ((-0.5 - 1.0e-7) / testEarthRadiusMeters) * explorer.east +
                           ((-1.05) / testEarthRadiusMeters) * (-explorer.south));
        const glm::dvec3 rightDirectionUnit =
            glm::normalize(explorer.up + ((-0.5 + 1.0e-7) / testEarthRadiusMeters) * explorer.east +
                           ((-1.05) / testEarthRadiusMeters) * (-explorer.south));
        const double distanceLeft =
            evaluateStratifiedTileSignedDistanceMeters(*edgeTile, leftDirectionUnit, elevationMeters);
        const double distanceRight =
            evaluateStratifiedTileSignedDistanceMeters(*edgeTile, rightDirectionUnit, elevationMeters);
        if (!(std::abs(distanceLeft - distanceRight) < 1.0e-5)) {
            std::printf("stratifiedContinuum FAIL: C0 discontinuity at edge z=%.1f (%.6f vs %.6f)\n", elevationMeters,
                        distanceLeft, distanceRight);
            return false;
        }
    }

    // [P2]-1: Steep 10 m/cell (84.3 deg) 3-cell single-span cliff must have zero 1.0 m grid stair-stepping.
    std::vector<std::vector<StratifiedColumnSpan>> cliffColumns(16U);
    for (std::uint32_t northIndex = 0U; northIndex < 4U; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < 4U; ++eastIndex) {
            cliffColumns[northIndex * 4U + eastIndex].push_back(makeSpan(-2.0, static_cast<double>(eastIndex) * 10.0));
        }
    }
    const auto cliffTile = buildExplicitStratifiedMatterVolumeTile(
        StratifiedMatterVolumeTileKey{explicitStratifiedTileCubeFaceIndex, 94U, 94U}, explorer.up, explorer.east,
        -explorer.south, testEarthRadiusMeters, 0.0, catalog,
        buildStratifiedVolumeFromColumnSpans(4U, 4U, 1.0, -2.0, -2.0, -2.0, std::move(cliffColumns), catalog));
    for (const double elevationMeters : {2.0, 5.0, 8.0, 12.0, 15.0, 18.0, 25.0}) {
        double lowEast = -1.5;
        double highEast = 1.5;
        for (int iteration = 0; iteration < 48; ++iteration) {
            const double middleEast = 0.5 * (lowEast + highEast);
            const glm::dvec3 probeDirection =
                glm::normalize(explorer.up + (middleEast / testEarthRadiusMeters) * explorer.east);
            if (evaluateStratifiedTileSignedDistanceMeters(*cliffTile, probeDirection, elevationMeters) > 0.0) {
                lowEast = middleEast;
            } else {
                highEast = middleEast;
            }
        }
        const double observedZeroEast = 0.5 * (lowEast + highEast);
        const double expectedZeroEast = -1.5 + elevationMeters / 10.0;
        if (!(std::abs(observedZeroEast - expectedZeroEast) < 1.0e-5)) {
            std::printf("stratifiedContinuum FAIL: steep cliff stair-stepping z=%.1f x=%.6f expected=%.6f\n",
                        elevationMeters, observedZeroEast, expectedZeroEast);
            return false;
        }
    }
    return true;
}

bool verifyMultiTierPillarFlyStopAndCavityReconcileContracts() {
    SurfaceExplorer baseExplorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(baseExplorer, testEarthRadiusMeters));
    const auto flatPlanetary = buildSyntheticVolumetricPlanet(
        baseExplorer, SyntheticVolumetricPlanetConfiguration{.baseElevationMeters = 114.0, .eastSlopeGradient = 0.0});
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    const auto makeSpan = [&](double bottom, double top) noexcept {
        return makeStratifiedColumnSpan(bottom, top, coarseSiliciclasticEndMemberSolidRowIndex, 0.18, 0.85, 0.0, 293.15,
                                        aqueousCarrierFluidRowIndex, 0.05, zeroSolutes, catalog);
    };
    constexpr std::uint32_t side = 24U;
    const auto buildArchRelief = [&](double deckTopMeters, bool includeThinShelf) {
        std::vector<std::vector<StratifiedColumnSpan>> columns(side * side);
        for (std::uint32_t northIndex = 0U; northIndex < side; ++northIndex) {
            for (std::uint32_t eastIndex = 0U; eastIndex < side; ++eastIndex) {
                auto& column = columns[northIndex * side + eastIndex];
                const bool insideArchBand = (northIndex >= 9U && northIndex <= 14U);
                const bool isMultiTierPillar = insideArchBand && (eastIndex >= 2U && eastIndex <= 5U);
                const bool isArchSpan = insideArchBand && (eastIndex >= 6U && eastIndex <= 17U);
                if (isMultiTierPillar) {
                    column.push_back(makeSpan(110.0, 122.0));
                    column.push_back(makeSpan(124.0, 126.0));
                } else {
                    column.push_back(makeSpan(110.0, 114.0));
                    if (includeThinShelf && isArchSpan) {
                        column.push_back(makeSpan(114.40, 115.20));
                    }
                    if (isArchSpan) {
                        column.push_back(makeSpan(121.0, deckTopMeters));
                    }
                }
            }
        }
        auto cache = std::make_shared<StratifiedMatterVolumeTileCache>();
        cache->registerMutableTile(buildExplicitStratifiedMatterVolumeTile(
            StratifiedMatterVolumeTileKey{explicitStratifiedTileCubeFaceIndex, 92U, 92U}, baseExplorer.up,
            baseExplorer.east, -baseExplorer.south, testEarthRadiusMeters, 2.0, catalog,
            buildStratifiedVolumeFromColumnSpans(side, side, 1.0, -12.0, -12.0, 110.0, std::move(columns), catalog)));
        return SurfaceRelief{.planetaryCells = flatPlanetary, .stratifiedContinuumCache = cache, .revision = 1U};
    };

    const SurfaceRelief relief = buildArchRelief(125.0, false);
    // [P2]-2 (multi-tier pillar): FLY sideways at 116.5 m into ([110,122] + [124,126]) must stop laterally.
    SurfacePlayerCollision collision{};
    SurfaceExplorer flyer = baseExplorer;
    flyer.flying = true;
    flyer.insideSurfaceGap = true;
    flyer.chartMeters = {-4.0, 0.0};
    flyer.yawRadians = -0.5 * std::numbers::pi - flyer.terrainChartYawOffsetRadians.value_or(0.0);
    flyer.pitchRadians = 0.0;
    flyer.altitudeMeters = 116.5 - 125.0;
    flyer.absoluteFlightElevationMeters = 116.5;
    flyer.synchronizedFlightAltitudeMeters = flyer.altitudeMeters;
    flyer.hasAbsoluteFlightElevation = true;
    const SurfaceMotion moveWest{.forward = 1.0, .cruiseMetersPerSecond = 8.0};
    for (int stepIndex = 0; stepIndex < 45; ++stepIndex) {
        advanceSurfaceExplorer(collision, flyer, moveWest, testEarthRadiusMeters, 9.81, maximumSurfaceAltitudeMeters,
                               1.0 / 30.0, &relief);
        if (flyer.absoluteFlightElevationMeters > 119.5) {
            std::printf("stratifiedContinuum FAIL: multi-tier pillar snapped flyer up to %.2f m\n",
                        flyer.absoluteFlightElevationMeters);
            return false;
        }
    }

    // [P3]-2: Grounded walker resting at exact floor contact (114.0 m) stays under arch across reconcileSurfaceSupport.
    SurfaceExplorer underWalker = baseExplorer;
    underWalker.flying = false;
    underWalker.grounded = true;
    underWalker.insideSurfaceGap = true;
    underWalker.chartMeters = {0.0, 0.0};
    underWalker.altitudeMeters = 114.0 - 125.0;
    reconcileSurfaceSupport(underWalker, testEarthRadiusMeters, relief, relief);
    if (!underWalker.insideSurfaceGap || (125.0 + underWalker.altitudeMeters) > 114.1) {
        std::printf("stratifiedContinuum FAIL: grounded under-arch walker snapped to %.2f m on reconcile\n",
                    125.0 + underWalker.altitudeMeters);
        return false;
    }

    // [P2]-2 (top surface +0.05 m uplift): grounded top-deck walker lifts to 125.05 m with insideSurfaceGap == false.
    const SurfaceRelief upliftedRelief = buildArchRelief(125.05, false);
    SurfaceExplorer topDeckWalker = baseExplorer;
    topDeckWalker.flying = false;
    topDeckWalker.grounded = true;
    topDeckWalker.insideSurfaceGap = false;
    topDeckWalker.chartMeters = {0.0, 0.0};
    topDeckWalker.altitudeMeters = 0.0;
    reconcileSurfaceSupport(topDeckWalker, testEarthRadiusMeters, relief, upliftedRelief);
    if (topDeckWalker.insideSurfaceGap || std::abs((125.05 + topDeckWalker.altitudeMeters) - 125.05) > 0.02) {
        std::printf("stratifiedContinuum FAIL: top-deck +0.05m uplift falsely set gap=%d feet=%.3f\n",
                    static_cast<int>(topDeckWalker.insideSurfaceGap), 125.05 + topDeckWalker.altitudeMeters);
        return false;
    }

    // [P2]-2 (thin 0.80 m mid-body shelf): [114.40, 115.20] above 114.00 m floor must reject open cavity.
    const SurfaceRelief shelfRelief = buildArchRelief(125.0, true);
    if (surfaceExplorer::detail::hasOpenVolumetricCavityAtFeet(baseExplorer, shelfRelief, testEarthRadiusMeters,
                                                               {0.0, 0.0}, 114.0, 125.0)) {
        std::printf("stratifiedContinuum FAIL: 0.80 m mid-body rock shelf falsely reported open cavity\n");
        return false;
    }
    return true;
}

} // namespace

bool checkStratifiedContinuumContinuityAndClearance() {
    return verifySubCellEdgeContinuityAndSteepCliffLinearity() &&
           verifyMultiTierPillarFlyStopAndCavityReconcileContracts();
}

} // namespace derivean::engine::test
